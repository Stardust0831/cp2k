/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#include "ri_rs_dlp.hpp"

extern "C" void dgemm_(const char *, const char *, const int *, const int *,
                       const int *, const double *, const double *, const int *,
                       const double *, const int *, const double *, double *,
                       const int *);

namespace ri_rs {

Worker::Worker(const Coefficients &coeff)
    : coeff(coeff), peak(coeff.images.size()) {
  const auto &c = coeff.config;
  v.nl = c.nl;
  v.ng = c.ng;
  v.factor = c.factor;
  v.threshold = c.threshold;
}

// Only active centres enter the dense products, in their original order.
bool Worker::visit(Stage stage) {
  bool any = false;
  const bool ri = stage == Stage::potential;
  for (const auto &atom : coeff.atoms) {
    const int begin = ri ? atom.first_ri : atom.first_ao;
    const int end = ri ? atom.end : atom.first_ri;
    v.count = 0;
    for (int i = begin; i < end; ++i) {
      if (ri) {
        if (!peak[i])
          continue;
      } else {
        double r[3];
        const double r2 =
            relative_position(coeff.images[i].center, v.cube.center, r);
        if (sqrt(r2) > sqrt(atom.basis.cutoff) + v.cube.radius)
          continue;
      }
      selected[v.count++] = i;
      if (size_t(v.count) == selected.size()) {
        contract(stage, atom, any);
        v.count = 0;
        any = true;
      }
    }
    if (v.count) {
      contract(stage, atom, any);
      any = true;
    }
  }
  return any;
}

static void gemm(char ta, char tb, int m, int n, int k, const double *a,
                 int lda, const double *b, int ldb, double *c, int ldc,
                 bool add = false) {
  const double one = 1, beta = add ? 1 : 0;
  dgemm_(&ta, &tb, &m, &n, &k, &one, a, &lda, b, &ldb, &beta, c, &ldc);
}

// One image at a time keeps the CPU working set small. Compact the RI
// points and rows before both products, then scatter into the full cube.
struct HostWorker final : Worker {
  std::vector<std::vector<double>> buffers;
  std::vector<int> points, rows;
  std::vector<double> gaussians;

  explicit HostWorker(const Coefficients &coeff) : Worker(coeff) {
    const size_t ng = v.ng, nl = v.nl, size = ng * nl;
    auto buffer = [this](size_t n) { return buffers.emplace_back(n).data(); };
    selected.resize(1);
    points.resize(ng);
    rows.resize(nl);
    v.images = coeff.images.data();
    v.selected = selected.data();
    v.ao = coeff.config.ao;
    v.grad_ao = coeff.config.grad;
    v.ri = coeff.config.ri;
    v.a = buffer(ng * std::max(4 * size_t(coeff.nao), size_t(coeff.np)));
    v.b = buffer(nl * std::max(coeff.nao, coeff.np));
    v.products =
        buffer(std::max({4 * size, ng * coeff.nraw, ng * coeff.nao + size}));
    v.f = buffer(4 * size);
    v.grad = v.f + size;
    v.u = buffer(size);
    v.row_max = buffer(nl);
    v.peak = peak.data();
    v.scale = buffer(peak.size());
    v.terms = buffer(3 * nl);
    v.forces = buffer(3 * (nl + coeff.config.nimages));
    v.grid = v.forces + 3 * size_t(coeff.config.nimages);
  }

  void start(const Cube &cube) override {
    v.points = cube.points;
    v.ng = cube.npoints;
  }

  void screen() override {
    for (int l = 0; l < v.nl; ++l) {
      double p = 0;
      for (int g = 0; g < v.ng; ++g)
        p = std::max(p, weight_gradient(v, l, g));
      v.row_max[l] = p;
    }
    for (const auto &atom : coeff.atoms) {
      for (int id = atom.first_ri; id < atom.end; ++id) {
        double p = 0;
        for (int l = 0; l < v.nl; ++l)
          if (v.images[id].rows[l] >= 0)
            p = std::max(p, v.row_max[l]);
        peak[id] = screen_ri(v, atom.basis, id, p);
      }
    }
  }

  void potential(const Basis &basis, int id) {
    const auto &image = v.images[id];
    int m = 0, n = 0;
    for (int g = 0; g < v.ng; ++g) {
      double r[3], r2;
      if (!ri_point(v, basis, id, g, r, r2))
        continue;
      points[m] = g;
      // All Cartesian terms of a primitive shell share a radial moment.
      double moment = 0;
      int last = -1;
      for (int i = 0; i < basis.nraw; ++i) {
        const Term &t = basis.ri[i];
        const int key = t.table + t.power[0] + t.power[1] + t.power[2];
        if (key != last || !basis.nodes) {
          moment = radial(basis, t, r2);
          last = key;
        }
        v.products[size_t(m) * basis.nraw + i] = evaluate_ri(t, r, moment);
      }
      ++m;
    }
    if (!m)
      return;
    const int k = basis.np;
    for (int l = 0; l < v.nl; ++l) {
      if (image.rows[l] < 0 || v.row_max[l] * v.scale[id] <= v.threshold)
        continue;
      rows[n] = l;
      std::copy_n(v.ri + image.rows[l], k, v.b + size_t(n) * k);
      ++n;
    }
    gemm('T', 'N', m, k, basis.nraw, v.products, basis.nraw, basis.transform,
         basis.nraw, v.a, m);
    gemm('N', 'N', m, n, k, v.a, m, v.b, k, v.products, m);
    double term[3] = {};
    for (int l = 0; l < n; ++l) {
      for (int g = 0; g < m; ++g) {
        const size_t i = points[g] + size_t(v.ng) * rows[l];
        const double x = v.products[g + size_t(m) * l];
        v.u[i] += x;
        for (int d = 0; d < 3; ++d)
          term[d] += v.grad[3 * i + d] * x;
      }
    }
    for (int d = 0; d < 3; ++d)
      v.forces[3 * image.force + d] += term[d];
  }

  void contract(Stage stage, const Atom &atom, bool add) override {
    const auto &basis = atom.basis;
    const int id = selected[0], k = basis.nao;
    if (stage == Stage::potential)
      return potential(basis, id);
    const auto &image = v.images[id];
    // Contracted orbitals on the same centre share their primitive Gaussians.
    gaussians.resize(atom.exponents.size() * v.ng);
    for (int g = 0; g < v.ng; ++g) {
      double r[3];
      const double r2 = relative_position(v.points + 3 * g, image.center, r);
      if (r2 <= basis.cutoff)
        for (size_t i = 0; i < atom.exponents.size(); ++i)
          gaussians[i * v.ng + g] = std::exp(-atom.exponents[i] * r2);
    }
    for (int mu = 0; mu < k; ++mu)
      for (int g = 0; g < v.ng; ++g)
        evaluate_ao(v, basis, 0, mu, g, gaussians.data());
    View panel = v;
    panel.nl = 0;
    for (int l = 0; l < v.nl; ++l)
      if (image.rows[l] >= 0)
        rows[panel.nl++] = l;
    for (int mu = 0; mu < k; ++mu)
      for (int l = 0; l < panel.nl; ++l)
        v.b[mu * panel.nl + l] = v.ao[image.rows[rows[l]] + mu];

    // Use the still empty f/grad buffer for sparse field panels. In the
    // reverse pass the packed rows of K can follow Y in the product buffer.
    const size_t ng = v.ng;
    const bool sparse = panel.nl < v.nl;
    if (sparse && stage == Stage::field) {
      panel.products = v.f;
      if (!add)
        std::fill_n(v.products, 4 * ng * v.nl, 0.0);
    } else if (sparse) {
      panel.u = v.products + ng * k;
      for (int l = 0; l < panel.nl; ++l)
        std::copy_n(v.u + ng * rows[l], ng, panel.u + ng * l);
    }
    panel.contract_ao(stage, k, add && !sparse, gemm);
    if (stage == Stage::adjoint) {
      for (int l = 0; l < panel.nl; ++l)
        grid_terms(panel, 0, k, l, rows[l]);
      for (int d = 0; d < 3; ++d)
        v.forces[3 * image.force + d] -=
            centre_terms(panel, 0, v.ng * k, d, 0, 1);
    } else if (sparse) {
      for (int l = 0; l < panel.nl; ++l)
        for (size_t i = 0; i < 4 * ng; ++i)
          v.products[4 * ng * rows[l] + i] += panel.products[4 * ng * l + i];
    }
  }

  void weight() override {
    for (size_t i = 0; i < size_t(v.ng) * v.nl; ++i)
      v.u[i] *= v.f[i];
  }

  void finish(double *output) override {
    std::copy_n(v.forces, 3 * size_t(v.nl + coeff.config.nimages), output);
  }
};

extern "C" Coefficients *
ri_rs_dlp_coefficients(const DerivativeConfig *config) {
  auto *s = new Coefficients;
  s->config = *config;
  return s;
}

// The packed coefficients and radial tables outlive the OpenMP region.
// Copy only the descriptors and row maps built temporarily for this atom.
extern "C" void ri_rs_dlp_basis(Coefficients *s, const Basis *host,
                                const ImageSet *ao, const ImageSet *ri) {
  s->atoms.emplace_back();
  auto &atom = s->atoms.back();
  Basis &b = atom.basis;
  b = *host;
  atom.first.assign(b.first, b.first + b.nao + 1);
  atom.ao.assign(b.ao, b.ao + b.nterms);
  auto &exponents = atom.exponents;
  for (auto &t : atom.ao) {
    const auto it = std::find(exponents.begin(), exponents.end(), t.alpha);
    t.table = it - exponents.begin();
    if (it == exponents.end())
      exponents.push_back(t.alpha);
  }
  atom.ri.assign(b.ri, b.ri + b.nraw);
  b.first = atom.first.data();
  b.ao = atom.ao.data();
  b.ri = atom.ri.data();
  const size_t nl = s->config.nl;
  atom.rows.reserve(nl * (ao->count + ri->count));
  auto append = [&](const ImageSet &set) {
    for (int i = 0; i < set.count; ++i) {
      const int *rows = set.offsets + nl * i;
      if (std::none_of(rows, rows + nl, [](int row) { return row >= 0; }))
        continue;
      Image image;
      std::copy_n(set.centers + 3 * i, 3, image.center);
      image.force = set.first + i;
      atom.rows.insert(atom.rows.end(), rows, rows + nl);
      image.rows = atom.rows.data() + atom.rows.size() - nl;
      s->images.push_back(image);
    }
  };
  atom.first_ao = s->images.size();
  append(*ao);
  atom.first_ri = s->images.size();
  append(*ri);
  atom.end = s->images.size();
  s->nao = std::max(s->nao, b.nao);
  s->np = std::max(s->np, b.np);
  s->nraw = std::max(s->nraw, b.nraw);
}

extern "C" void ri_rs_dlp_ready(Coefficients *s) {
#if defined(__OFFLOAD_GEMM) &&                                                 \
    (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
  if (s->config.budget && !s->images.empty())
    s->device.reset(upload(*s));
#else
  (void)s;
#endif
}

extern "C" Worker *ri_rs_dlp_derivative(const Coefficients *s, bool *gpu) {
  Worker *w = s->device ? s->device->worker(*s) : nullptr;
  *gpu = w != nullptr;
  return w ? w : new HostWorker(*s);
}

extern "C" bool ri_rs_dlp_cube(Worker *w, const Cube *cube) {
  w->v.cube = *cube;
  w->v.cube.points = nullptr;
  w->start(*cube);
  if (!w->visit(Stage::field))
    return false;
  w->screen();
  if (w->visit(Stage::potential)) {
    w->weight();
    w->visit(Stage::adjoint);
  }
  return true;
}

extern "C" void ri_rs_dlp_derivative_finish(Worker *w, double *terms) {
  w->finish(terms);
  delete w;
}

extern "C" void ri_rs_dlp_free_coefficients(Coefficients *s) { delete s; }
} // namespace ri_rs
