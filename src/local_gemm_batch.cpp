/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#if defined(__SPLA) && defined(__OFFLOAD_GEMM) &&                              \
    (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))

#include "offload/offload_runtime.h"
#include <cstdint>

#if defined(__OFFLOAD_CUDA)
#include <cublas_v2.h>
using Complex = cuDoubleComplex;
using Handle = cublasHandle_t;
constexpr auto create = cublasCreate;
constexpr auto destroy = cublasDestroy;
constexpr auto gemm = cublasZgemmStridedBatched;
constexpr auto normal = CUBLAS_OP_N;
constexpr offloadError_t (*allocate)(void **, size_t) = cudaMalloc;
constexpr auto out_of_memory = cudaErrorMemoryAllocation;
constexpr auto alloc_failed = CUBLAS_STATUS_ALLOC_FAILED;
#else
#include <hipblas/hipblas.h>
#if HIP_VERSION_MAJOR >= 7
using Complex = hipDoubleComplex;
#else
using Complex = hipblasDoubleComplex;
#endif
using Handle = hipblasHandle_t;
constexpr auto create = hipblasCreate;
constexpr auto destroy = hipblasDestroy;
constexpr auto gemm = hipblasZgemmStridedBatched;
constexpr auto normal = HIPBLAS_OP_N;
constexpr offloadError_t (*allocate)(void **, size_t) = hipMalloc;
constexpr auto out_of_memory = hipErrorOutOfMemory;
constexpr auto alloc_failed = HIPBLAS_STATUS_ALLOC_FAILED;
#endif

// Keep B*A on the device and reuse B's storage for C. No other call shares
// the handle, its stream settings or the workspace.
extern "C" bool offload_zgemm_aba_batch(int n, int count, double scale,
                                        const Complex *a, const Complex *b,
                                        Complex *c) {
  const long long stride = static_cast<long long>(n) * n;
  if (static_cast<size_t>(stride) > SIZE_MAX / sizeof(Complex) / 3 / count)
    return false;
  const size_t elements = static_cast<size_t>(stride) * count;
  const size_t bytes = elements * sizeof(Complex);
  void *storage = nullptr;
  const auto status = allocate(&storage, 3 * bytes);
  if (status == out_of_memory) {
    const auto last_error = offloadGetLastError();
    if (last_error != out_of_memory)
      OFFLOAD_CHECK(last_error);
    return false;
  }
  OFFLOAD_CHECK(status);
  Complex *da = static_cast<Complex *>(storage);
  Complex *db = da + elements;
  Complex *work = db + elements;
  const Complex one{1.0, 0.0}, zero{0.0, 0.0}, alpha{scale, 0.0};
  Handle handle;
  const auto result = create(&handle);
  if (result == alloc_failed) {
    offloadFree(storage);
    return false;
  }
  cp_assert(result == 0);
  offloadMemcpyHtoD(da, a, bytes);
  offloadMemcpyHtoD(db, b, bytes);
  cp_assert(gemm(handle, normal, normal, n, n, n, &one, db, n, stride, da, n,
                 stride, &zero, work, n, stride, count) == 0);
  offloadMemcpyHtoD(db, c, bytes);
  cp_assert(gemm(handle, normal, normal, n, n, n, &alpha, da, n, stride, work,
                 n, stride, &one, db, n, stride, count) == 0);
  offloadMemcpyDtoH(c, db, bytes);
  cp_assert(destroy(handle) == 0);
  offloadFree(storage);
  return true;
}
#endif
