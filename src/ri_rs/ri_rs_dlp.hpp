/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#ifndef RI_RS_DLP_HPP
#define RI_RS_DLP_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define DLP_HOST_DEVICE __host__ __device__
#else
#define DLP_HOST_DEVICE
#endif

namespace ri_rs {

// The derivative path keeps coefficients, basis tables and row maps read-only
// across all workers. C descriptors mirror ri_rs_dlp_gpu.F.
struct DerivativeConfig {
  int workers = 0, nl = 0, ng = 0, nimages = 0;
  size_t budget = 0, na = 0, nb = 0;
  double factor = 0, threshold = 0;
  const double *ao = nullptr, *grad = nullptr, *ri = nullptr;
};

// Nonzero Cartesian monomials of an AO, or a primitive row of the RI
// transformation. table indexes a Gaussian (AO) or the radial moments (RI).
struct Term {
  int power[3] = {}, table = 0;
  double alpha = 0, weight = 0;
};

struct Basis {
  int nao = 0, np = 0, nraw = 0, nterms = 0, nodes = 0, stride = 0;
  size_t nmoments = 0;
  double cutoff = 0, bound = 0, decay = 0, omega = 0;
  int *first = nullptr;
  Term *ao = nullptr, *ri = nullptr;
  double *nodes_x = nullptr, *moments = nullptr, *transform = nullptr;
};

// One column of offsets per image. A negative offset denotes an absent row.
struct ImageSet {
  int count = 0, first = 0;
  const double *centers = nullptr;
  const int *offsets = nullptr;
};

struct Image {
  double center[3] = {};
  int force = 0;
  const int *rows = nullptr;
};

struct Cube {
  int npoints = 0;
  double center[3] = {}, radius = 0;
  const double *points = nullptr;
};

// Each atom has one basis, a contiguous list of AO images and another of
// RI images. Device image indices are compact even for sparse lattice rows.
struct Atom {
  Basis basis;
  int first_ao = 0, first_ri = 0, end = 0;
  std::vector<int> first, rows;
  std::vector<Term> ao, ri;
  std::vector<double> exponents;
};

enum class Stage { field, potential, adjoint };

// A column of A holds ng values followed by 3*ng gradients. The leading
// dimension of the value-only view in the adjoint contraction is still 4*ng.
struct View {
  int nl = 0, ng = 0, count = 0, first = 0;
  double factor = 0, threshold = 0;
  const double *ao = nullptr, *grad_ao = nullptr, *ri = nullptr;
  const Image *images = nullptr;
  const Basis *basis = nullptr;
  Cube cube;
  int *selected = nullptr;
  const double *points = nullptr;
  double *a = nullptr, *b = nullptr, *products = nullptr;
  double *f = nullptr, *grad = nullptr, *u = nullptr, *terms = nullptr;
  double *forces = nullptr, *grid = nullptr, *row_max = nullptr;
  double *peak = nullptr, *scale = nullptr;

  template <class Gemm>
  void contract_ao(Stage stage, int k, bool add, Gemm gemm) const {
    if (stage == Stage::field) {
      gemm('N', 'T', 4 * ng, nl, k, a, 4 * ng, b, nl, products, 4 * ng, add);
    } else {
      // Y = K phi(l), then overwrite the gathered rows by X = K^T phi(g).
      gemm('N', 'N', ng, k, nl, u, ng, b, nl, products, ng, false);
      gemm('T', 'N', nl, k, ng, u, ng, a, 4 * ng, b, nl, false);
    }
  }
};

DLP_HOST_DEVICE inline double
relative_position(const double *point, const double *center, double *r) {
  double r2 = 0;
  for (int d = 0; d < 3; ++d) {
    r[d] = point[d] - center[d];
    r2 += r[d] * r[d];
  }
  return r2;
}

DLP_HOST_DEVICE inline double power(double x, int n) {
  double value = 1;
  for (int i = 0; i < n; ++i)
    value *= x;
  return value;
}

DLP_HOST_DEVICE inline double monomial(const Term &t, const double *r,
                                       int deriv = -1) {
  double p = 1;
  for (int d = 0; d < 3; ++d)
    p *= power(r[d], t.power[d] - (d == deriv));
  return p;
}

// All backends use the same Cartesian contraction and cutoff.
DLP_HOST_DEVICE inline void evaluate_ao(const View &v, const Basis &basis,
                                        int j, int mu, int g,
                                        const double *gaussians = nullptr) {
  const int id = v.selected[j];
  double r[3], value = 0, grad[3] = {};
  const double r2 =
      g < v.cube.npoints
          ? relative_position(v.points + 3 * g, v.images[id].center, r)
          : 0;
  if (g < v.cube.npoints && r2 <= basis.cutoff) {
    for (int k = basis.first[mu]; k < basis.first[mu + 1]; ++k) {
      const Term &t = basis.ao[k];
      const double p = monomial(t, r);
      const double e = gaussians ? gaussians[size_t(t.table) * v.ng + g]
                                 : exp(-t.alpha * r2);
      value += t.weight * p * e;
      for (int d = 0; d < 3; ++d) {
        const double dp = t.power[d] ? t.power[d] * monomial(t, r, d) : 0;
        grad[d] += t.weight * e * (dp - 2 * t.alpha * r[d] * p);
      }
    }
  }
  double *column = v.a + 4 * size_t(v.ng) * (j * basis.nao + mu);
  column[g] = value;
  for (int d = 0; d < 3; ++d)
    column[v.ng + 3 * g + d] = grad[d];
}

// Positive series for the Boys function in the small-x region. Needed
// only when the rank's radial table budget does not cover this region.
DLP_HOST_DEVICE inline double boys(int l, double x) {
  double term = 1.0 / (2 * l + 1), sum = term;
  for (int i = 2 * l + 3; term > 1.e-16 * sum; i += 2) {
    term *= 2 * x / i;
    sum += term;
  }
  return exp(-x) * sum;
}

// Same nearest-node, sixth-order moment expansion as
// evaluate_short_radial_table. Beyond the table the upward recurrence is stable
// for x >= 2*l+8.
DLP_HOST_DEVICE inline double radial(const Basis &b, const Term &t, double r2) {
  const double x = t.alpha * r2;
  const int l = t.power[0] + t.power[1] + t.power[2];
  int lo = 0, hi = b.nodes - 1;
  if (b.nodes && x <= b.nodes_x[hi]) {
    while (hi - lo > 1) {
      const int mid = (lo + hi) / 2;
      if (x < b.nodes_x[mid])
        hi = mid;
      else
        lo = mid;
    }
    const int ix = b.nodes_x[hi] - x < x - b.nodes_x[lo] ? hi : lo;
    const double dx = b.nodes_x[ix] - x;
    const double *table = b.moments + t.table + size_t(b.stride) * ix + l;
    double value = table[6];
    for (int k = 5; k >= 0; --k)
      value = table[k] + dx * value * (1.0 / (k + 1));
    return value;
  }
  constexpr double pi = 3.14159265358979323846;
  const double ratio = b.omega * b.omega / (t.alpha + b.omega * b.omega);
  const double scale = 2 * pi / t.alpha;
  double p = sqrt(ratio);
  if (x < 2 * l + 8)
    return scale * (boys(l, x) - p * power(ratio, l) * boys(l, ratio * x));
  const double root = sqrt(x);
  double value = scale * sqrt(pi) / (2 * root) * (erfc(p * root) - erfc(root));
  const double upper = exp(-x), lower = exp(-ratio * x);
  for (int k = 1; k <= l; ++k) {
    value = ((2 * k - 1) * value + scale * (p * lower - upper)) / (2 * x);
    p *= ratio;
  }
  return value;
}

DLP_HOST_DEVICE inline double screen_ri(const View &v, const Basis &b, int id,
                                        double peak) {
  double r[3];
  const double r2 = relative_position(v.cube.center, v.images[id].center, r);
  const double d = fmax(0.0, sqrt(r2) - v.cube.radius);
  const double scale = b.bound * exp(-b.decay * d * d);
  v.scale[id] = scale;
  return peak * scale > v.threshold ? peak * b.bound : 0;
}

DLP_HOST_DEVICE inline bool ri_point(const View &v, const Basis &b, int id,
                                     int g, double *r, double &r2) {
  if (g >= v.cube.npoints)
    return false;
  r2 = relative_position(v.points + 3 * g, v.images[id].center, r);
  return v.peak[id] * exp(-b.decay * r2) > v.threshold;
}

DLP_HOST_DEVICE inline double evaluate_ri(const Term &t, const double *r,
                                          double moment) {
  return moment * monomial(t, r);
}

template <bool ao>
DLP_HOST_DEVICE inline void gather_row(const View &v, int j, int k, int i) {
  const int id = v.selected[j];
  const int l = i % v.nl, offset = v.images[id].rows[l];
  const bool active = ao || v.row_max[l] * v.scale[id] > v.threshold;
  v.b[size_t(j) * k * v.nl + i] =
      offset >= 0 && active ? (ao ? v.ao : v.ri)[size_t(offset) + i / v.nl] : 0;
}

DLP_HOST_DEVICE inline double weight_gradient(const View &v, int l, int g) {
  const double *column = v.products + 4 * size_t(l) * v.ng;
  const size_t i = size_t(l) * v.ng + g;
  v.f[i] = v.factor * column[g];
  v.u[i] = 0;
  for (int d = 0; d < 3; ++d)
    v.grad[3 * i + d] = v.f[i] * column[v.ng + 3 * g + d];
  return column[g] * column[g];
}

DLP_HOST_DEVICE inline void grid_terms(const View &v, int j, int k, int l,
                                       int row) {
  const int id = v.selected[j];
  const int offset = v.images[id].rows[row];
  double term[3] = {};
  if (offset >= 0) {
    for (int mu = 0; mu < k; ++mu) {
      const double x = v.b[size_t(j * k + mu) * v.nl + l];
      for (int d = 0; d < 3; ++d)
        term[d] += x * v.grad_ao[3 * size_t(offset + mu) + d];
    }
  }
  for (int d = 0; d < 3; ++d) {
    v.grid[3 * row + d] += term[d];
    v.terms[3 * (size_t(j) * v.nl + l) + d] = term[d];
  }
}

// The image centre receives both the opposite grid term and -grad(phi).Y.
DLP_HOST_DEVICE inline double centre_terms(const View &v, int j, int n, int d,
                                           int start, int step) {
  double sum = 0;
  for (int i = start; i < n; i += step) {
    const int g = i % v.ng;
    const size_t q = size_t(j) * n + i;
    sum += v.products[q] * v.a[4 * (q - g) + v.ng + 3 * g + d];
  }
  for (int l = start; l < v.nl; l += step)
    sum += v.terms[3 * (size_t(j) * v.nl + l) + d];

  return sum;
}
#undef DLP_HOST_DEVICE

struct Coefficients;

// OpenMP distributes entire cubes. Workers differ only in their panel
// operations, device transfers and the number of images processed at once.
struct Worker {
  explicit Worker(const Coefficients &coeff);
  virtual ~Worker() = default;
  const Coefficients &coeff;
  View v;
  std::vector<int> selected;
  std::vector<double> peak;
  bool visit(Stage stage);
  virtual void contract(Stage stage, const Atom &atom, bool add) = 0;
  virtual void start(const Cube &cube) = 0;
  virtual void screen() = 0;
  virtual void weight() = 0;
  virtual void finish(double *terms) = 0;
};

struct Device {
  virtual ~Device() = default;
  virtual Worker *worker(const Coefficients &coeff) const = 0;
};

struct Coefficients {
  DerivativeConfig config;
  std::vector<Atom> atoms;
  std::vector<Image> images;
  int nao = 0, np = 0, nraw = 0;
  std::unique_ptr<Device> device;
};

Device *upload(const Coefficients &coeff);

} // namespace ri_rs
#endif
