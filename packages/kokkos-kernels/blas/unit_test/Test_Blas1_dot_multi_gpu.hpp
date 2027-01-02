// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project
#include <gtest/gtest.h>
#include <Kokkos_Core.hpp>
#include <KokkosBlas1_dot.hpp>
#include <KokkosKernels_TestUtils.hpp>
#include <KokkosBlas_tpl_spec.hpp>

// Runs KokkosBlas::dot (cuBLAS TPL when enabled) on an execution space
// instance bound to each available CUDA device, while a different device is
// current, and checks that the right per-device handle is used.
namespace Test {

TEST_F(TestCategory, blas1_dot_multi_gpu) {
  int num_devices = 0;
  ASSERT_EQ(cudaGetDeviceCount(&num_devices), cudaSuccess);
  if (num_devices < 2) GTEST_SKIP() << "Requires at least 2 CUDA devices";

  std::vector<cudaStream_t> streams(num_devices);
  std::vector<Kokkos::Cuda> execs(num_devices);

  for (int d = 0; d < num_devices; ++d) {
    ASSERT_EQ(cudaSetDevice(d), cudaSuccess);
    ASSERT_EQ(cudaStreamCreate(&streams[d]), cudaSuccess);
    execs[d] = Kokkos::Cuda(streams[d]);
  }

  constexpr int N = 1000;
  for (int d = 0; d < num_devices; ++d) {
    // Make a *different* device current to verify that the library selects the
    // device of the execution space instance, not the active one.
    ASSERT_EQ(cudaSetDevice((d + 1) % num_devices), cudaSuccess);

    ASSERT_EQ(execs[d].cuda_device(), d);
    ASSERT_EQ(cudaSetDevice((d + 1) % num_devices), cudaSuccess);

    using view_t = Kokkos::View<double*, Kokkos::CudaSpace>;
    using res_t  = Kokkos::View<double, Kokkos::CudaSpace>;
    view_t x(Kokkos::view_alloc(execs[d], "x"), N), y(Kokkos::view_alloc(execs[d], "y"), N);
    res_t r(Kokkos::view_alloc(execs[d], "r"));
    Kokkos::deep_copy(execs[d], x, 2.0);
    Kokkos::deep_copy(execs[d], y, 3.0);

    KokkosBlas::dot(execs[d], r, x, y);
    execs[d].fence();

    double result = 0;
    Kokkos::deep_copy(execs[d], result, r);
    execs[d].fence();
    EXPECT_DOUBLE_EQ(result, 6.0 * N) << "device " << d;

#if defined(KOKKOSKERNELS_ENABLE_TPL_CUBLAS)
    int current = -1;
    ASSERT_EQ(cudaGetDevice(&current), cudaSuccess);
    EXPECT_EQ(current, d) << "cuBLAS singleton must make the stream's device current";

    // Distinct devices must use distinct handles; same device the same one.
    auto& h0 = KokkosBlas::Impl::CudaBlasSingleton::singleton(d);
    EXPECT_EQ(&h0, &KokkosBlas::Impl::CudaBlasSingleton::singleton(d));
    if (d > 0) EXPECT_NE(&h0, &KokkosBlas::Impl::CudaBlasSingleton::singleton(0));
#endif
  }
  execs.clear();
  for (int d = 0; d < num_devices; ++d) {
    ASSERT_EQ(cudaSetDevice(d), cudaSuccess);
    ASSERT_EQ(cudaStreamDestroy(streams[d]), cudaSuccess);
  }
}

}  // namespace Test
