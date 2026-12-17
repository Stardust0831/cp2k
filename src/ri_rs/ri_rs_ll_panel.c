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

// One stream per concurrent k point. Each stream owns its cuBLAS workspace.
typedef struct {
  offloadStream_t stream;
  cublasHandle_t handle;
  void *workspace;
  cuDoubleComplex *y, *out, *u, *w;
} ll_worker;

// The PCI address is stable under per-rank CUDA_VISIBLE_DEVICES remapping.
int cp2k_ll_device(void) {
  const int id = offload_get_chosen_device();
  int domain, bus, slot;
  if (id < 0 ||
      cudaDeviceGetAttribute(&domain, cudaDevAttrPciDomainId, id) !=
          cudaSuccess ||
      cudaDeviceGetAttribute(&bus, cudaDevAttrPciBusId, id) != cudaSuccess ||
      cudaDeviceGetAttribute(&slot, cudaDevAttrPciDeviceId, id) != cudaSuccess)
    return -1;
  return (domain << 13) | (bus << 5) | slot;
}

void cp2k_ll_destroy(ll_worker *workers, int count) {
  if (!workers)
    return;
  for (int i = 0; i < count; ++i) {
    if (workers[i].handle)
      cp_assert(cublasDestroy(workers[i].handle) == CUBLAS_STATUS_SUCCESS);
    if (workers[i].stream)
      offloadStreamDestroy(workers[i].stream);
  }
  if (workers[0].workspace)
    offloadFree(workers[0].workspace);
  free(workers);
}

// Cap all workers together. Reduce width, then parallelism, before falling
// back to host BLAS. The caller already checked grid*n and n*n against INT_MAX.
ll_worker *cp2k_ll_create(int grid, int n, int sharing, int *count,
                          int *width) {
  const size_t mib = 1024 * 1024;
  const size_t workspace = 4 * mib;
  const size_t handle_reserve = 8 * mib;
  size_t budget = 64 * mib;
  const char *limit = getenv("CP2K_RI_RS_PANEL_MIB");
  if (limit) {
    char *end;
    long value = strtol(limit, &end, 10);
    if (*end || value <= 0)
      return NULL;
    if (value < 64)
      budget = value * mib;
  }
  if (offload_get_chosen_device() < 0 || sharing < 1)
    return NULL;
  offload_activate_chosen_device();
  size_t available, total;
  offload_mem_info(&available, &total);
  // Leave 256 MiB for the runtime and concurrent users of this device.
  if (available <= 256 * mib)
    return NULL;
  available -= 256 * mib;
  budget = (available < budget ? available : budget) / sharing;
  const size_t row = ((size_t)grid + n) * sizeof(cuDoubleComplex);
  const size_t fixed = workspace + handle_reserve + row * n;
  if (budget < fixed + row)
    return NULL;
  if (budget / (fixed + row) < (size_t)*count)
    *count = (int)(budget / (fixed + row));
  const size_t columns = (budget / *count - fixed) / row;
  if (columns < (size_t)*width)
    *width = (int)columns;

  ll_worker *workers = calloc(*count, sizeof(*workers));
  if (!workers)
    return NULL;
  const size_t stride = ((size_t)n + *width) * (grid + (size_t)n);
  const size_t bytes = *count * (workspace + stride * sizeof(cuDoubleComplex));
  void *data;
  cudaError_t status = cudaMalloc(&data, bytes);
  if (status == cudaErrorMemoryAllocation) {
    offloadGetLastError();
    free(workers);
    return NULL;
  }
  OFFLOAD_CHECK(status);
  for (int i = 0; i < *count; ++i) {
    ll_worker *worker = workers + i;
    worker->workspace = (char *)data + i * workspace;
    worker->y =
        (cuDoubleComplex *)((char *)data + workspace * *count) + i * stride;
    worker->out = worker->y + grid * n;
    worker->u = worker->out + n * n;
    worker->w = worker->u + grid * *width;
    // Unlike offloadStreamCreate, setup must be able to unwind on OOM.
    offloadStream_t stream;
    cublasHandle_t handle;
    if (cudaStreamCreate(&stream) != cudaSuccess) {
      (void)offloadGetLastError();
      goto failed;
    }
    worker->stream = stream;
    if (cublasCreate(&handle) != CUBLAS_STATUS_SUCCESS)
      goto failed;
    worker->handle = handle;
    if (cublasSetStream(worker->handle, worker->stream) !=
            CUBLAS_STATUS_SUCCESS ||
        cublasSetWorkspace(worker->handle, worker->workspace, workspace) !=
            CUBLAS_STATUS_SUCCESS)
      goto failed;
  }
  return workers;
failed:
  cp2k_ll_destroy(workers, *count);
  return NULL;
}

void cp2k_ll_apply(ll_worker *workers, int index, int grid, int n, int offset,
                   int cols, int first, int last, const cuDoubleComplex *y,
                   cuDoubleComplex *out, const cuDoubleComplex *panel) {
  ll_worker *worker = workers + index;
  const int rows = offset + cols;
  const cuDoubleComplex one = {1, 0}, zero = {0, 0};
  if (first) {
    offload_activate_chosen_device();
    offloadMemcpyAsyncHtoD(worker->y, y, sizeof(*y) * grid * n, worker->stream);
    offloadMemcpyAsyncHtoD(worker->out, out, sizeof(*out) * n * n,
                           worker->stream);
  }
  offloadMemcpyAsyncHtoD(worker->u, panel, sizeof(*panel) * rows * cols,
                         worker->stream);
  // The caller reuses the host panel while the two products execute.
  offloadStreamSynchronize(worker->stream);
  cp_assert(cublasZgemm(worker->handle, CUBLAS_OP_C, CUBLAS_OP_N, cols, n, rows,
                        &one, worker->u, rows, worker->y, grid, &zero,
                        worker->w, cols) == CUBLAS_STATUS_SUCCESS);
  cp_assert(cublasZgemm(worker->handle, CUBLAS_OP_C, CUBLAS_OP_N, n, n, cols,
                        &one, worker->y + offset, grid, worker->w, cols, &one,
                        worker->out, n) == CUBLAS_STATUS_SUCCESS);
  if (last) {
    offloadMemcpyAsyncDtoH(out, worker->out, sizeof(*out) * n * n,
                           worker->stream);
    offloadStreamSynchronize(worker->stream);
  }
}
#endif
