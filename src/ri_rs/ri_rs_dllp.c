/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#if defined(__OFFLOAD_CUDA) && defined(__SPLA) && defined(__OFFLOAD_GEMM)
#include "../offload/offload_library.h"
#include "../offload/offload_runtime.h"
#include <cublas_v2.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  cublasHandle_t handle;
  double *storage, *a, *b, *c;
  int m, k, count;
} dllp_context;

/** Identify physical cards even when CUDA_VISIBLE_DEVICES remaps ordinals. */
void ri_rs_dllp_uuid(int uuid[4]) {
  int id = offload_get_chosen_device();
  struct cudaDeviceProp prop;
  _Static_assert(sizeof(prop.uuid.bytes) == 4 * sizeof(int), "UUID size");
  if (id >= 0 && cudaGetDeviceProperties(&prop, id) == cudaSuccess)
    memcpy(uuid, prop.uuid.bytes, sizeof(prop.uuid.bytes));
  else
    memset(uuid, 0, sizeof(prop.uuid.bytes));
}

/** One ordered stream and explicit cuBLAS workspace per rank, never per thread.
 */
void *ri_rs_dllp_create(int m, int n, int k, int images, int count, int peers) {
  const size_t mib = 1024 * 1024;
  const size_t workspace = 4 * mib;
  const size_t library = 64 * mib;
  const size_t reserve = 256 * mib;
  size_t limit = 1024 * mib;
  const char *env = getenv("CP2K_RI_RS_DLLP_MIB");
  if (env) {
    char *end;
    long value = strtol(env, &end, 10);
    if (*end || value < 1 || value > 1024)
      return NULL;
    limit = value * mib;
  }
  if (peers < 1 || m <= 0 || n <= 0 || k <= 0 || images <= 0 || count <= 0 ||
      offload_get_chosen_device() < 0)
    return NULL;
  offload_activate_chosen_device();
  size_t available, total;
  offload_mem_info(&available, &total);
  if (available <= reserve)
    return NULL;
  if (limit > available - reserve)
    limit = available - reserve;
  limit /= peers;
  if (limit <= library + workspace)
    return NULL;

  // Check the budget before forming either three-dimensional product.
  size_t remaining = (limit - library - workspace) / sizeof(double);
  if (remaining / m / k < (size_t)images)
    return NULL;
  size_t a_size = (size_t)m * k * images;
  remaining -= a_size;
  if (remaining / n < (size_t)k)
    return NULL;
  size_t b_size = (size_t)n * k;
  remaining -= b_size;
  if (remaining / m / n < (size_t)count)
    return NULL;
  size_t c_size = (size_t)m * n * count;
  size_t bytes = workspace + (a_size + b_size + c_size) * sizeof(double);

  dllp_context *ctx = calloc(1, sizeof(*ctx));
  if (!ctx)
    return NULL;
  // offloadMalloc aborts on exhaustion. Fall back only before the first
  // contraction, with all partial resources released.
  cudaError_t allocation = cudaMalloc((void **)&ctx->storage, bytes);
  if (allocation == cudaErrorMemoryAllocation) {
    (void)offloadGetLastError();
    free(ctx);
    return NULL;
  }
  OFFLOAD_CHECK(allocation);
  if (cublasCreate(&ctx->handle) != CUBLAS_STATUS_SUCCESS ||
      cublasSetWorkspace(ctx->handle, ctx->storage, workspace) !=
          CUBLAS_STATUS_SUCCESS) {
    if (ctx->handle)
      cublasDestroy(ctx->handle);
    offloadFree(ctx->storage);
    free(ctx);
    return NULL;
  }
  ctx->a = ctx->storage + workspace / sizeof(double);
  ctx->b = ctx->a + a_size;
  ctx->c = ctx->b + b_size;
  ctx->m = m;
  ctx->k = k;
  ctx->count = count;
  return ctx;
}

void ri_rs_dllp_upload(dllp_context *ctx, int i, const double *a) {
  size_t stride = (size_t)ctx->m * ctx->k;
  offloadMemcpyHtoD(ctx->a + (i - 1) * stride, a, stride * sizeof(double));
}

void ri_rs_dllp_panel(dllp_context *ctx, int j, int n, const double *b) {
  if (j == 1)
    offloadMemset(ctx->c, 0, (size_t)ctx->m * n * ctx->count * sizeof(double));
  offloadMemcpyHtoD(ctx->b, b, (size_t)n * ctx->k * sizeof(double));
}

void ri_rs_dllp_add(dllp_context *ctx, int i, int n, int block) {
  const int m = ctx->m, k = ctx->k;
  const double one = 1.0;
  const double *a = ctx->a + (size_t)(i - 1) * m * k;
  double *c = ctx->c + (size_t)(block - 1) * m * n;
  cublasStatus_t status = cublasDgemm(ctx->handle, CUBLAS_OP_N, CUBLAS_OP_T, m,
                                      n, k, &one, a, m, ctx->b, n, &one, c, m);
  cp_assert(status == CUBLAS_STATUS_SUCCESS);
}

void ri_rs_dllp_download(dllp_context *ctx, int n, double *c) {
  offloadMemcpyDtoH(c, ctx->c,
                    (size_t)ctx->m * n * ctx->count * sizeof(double));
}

void ri_rs_dllp_destroy(dllp_context *ctx) {
  cublasStatus_t status = cublasDestroy(ctx->handle);
  cp_assert(status == CUBLAS_STATUS_SUCCESS);
  offloadFree(ctx->storage);
  free(ctx);
}
#endif
