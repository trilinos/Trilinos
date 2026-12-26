// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#ifndef KOKKOSBLAS_CUDA_TPL_HPP_
#define KOKKOSBLAS_CUDA_TPL_HPP_

#if defined(KOKKOSKERNELS_ENABLE_TPL_CUBLAS)
#include <KokkosBlas_tpl_spec.hpp>
#include <atomic>

namespace KokkosBlas {
namespace Impl {

CudaBlasSingleton::CudaBlasSingleton(int device) {
  cudaSetDevice(device);
  cublasStatus_t stat = cublasCreate(&handle);
  if (stat != CUBLAS_STATUS_SUCCESS) Kokkos::abort("CUBLAS initialization failed\n");
}

CudaBlasSingleton::~CudaBlasSingleton() { cublasDestroy(handle); }

namespace {
// Trivially destructible state, so that it stays valid for finalize hooks that run from atexit
// after static destructors. Handles are freed in a Kokkos finalize hook.
constexpr int max_cublas_devices = 64;
std::atomic<CudaBlasSingleton*> cublas_handles[max_cublas_devices];
std::atomic<bool> cublas_hook_registered{false};

void destroy_cublas_handles() {
  for (auto& h : cublas_handles) delete h.exchange(nullptr);
}
}  // namespace

CudaBlasSingleton& CudaBlasSingleton::singleton(int device) {
  if (device < 0 || device >= max_cublas_devices) Kokkos::abort("CUBLAS: device id out of range\n");
  // cuBLAS calls must be issued with the handle's device being current.
  cudaSetDevice(device);
  CudaBlasSingleton* p = cublas_handles[device].load();
  if (p == nullptr) {
    auto* created = new CudaBlasSingleton(device);
    if (cublas_handles[device].compare_exchange_strong(p, created)) {
      p = created;
      if (!cublas_hook_registered.exchange(true)) Kokkos::push_finalize_hook(destroy_cublas_handles);
    } else {
      delete created;  // another thread won the race; p now holds its handle
    }
  }
  return *p;
}

CudaBlasSingleton& CudaBlasSingleton::singleton() {
  int device = 0;
  cudaGetDevice(&device);
  return singleton(device);
}

bool CudaBlasSingleton::is_initialized() {
  for (auto& h : cublas_handles)
    if (h.load() != nullptr) return true;
  return false;
}

}  // namespace Impl
}  // namespace KokkosBlas
#endif  // defined (KOKKOSKERNELS_ENABLE_TPL_CUBLAS)

#endif  // KOKKOSBLAS_CUDA_TPL_HPP_
