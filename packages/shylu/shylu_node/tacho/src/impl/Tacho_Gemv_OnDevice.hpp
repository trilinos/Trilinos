// clang-format off
// @HEADER
// *****************************************************************************
//                            Tacho package
//
// Copyright 2022 NTESS and the Tacho contributors.
// SPDX-License-Identifier: BSD-2-Clause
// *****************************************************************************
// @HEADER
// clang-format on
#ifndef __TACHO_GEMV_ON_DEVICE_HPP__
#define __TACHO_GEMV_ON_DEVICE_HPP__

/// \file  Tacho_Gemv_OnDevice.hpp
/// \brief BLAS general matrix matrix multiplication
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_Blas_External.hpp"

namespace Tacho {

template <typename ArgTrans> struct Gemv<ArgTrans, Algo::OnDevice> {
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int blas_invoke(const ScalarType alpha, const ViewTypeA &A, const ViewTypeB &B, const ScalarType beta,
                                const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = C.extent(0), n = C.extent(1);

    if (m > 0 && n > 0) {
      if (n == 1) {
        const int mm = A.extent(0), nn = A.extent(1);
        Blas<value_type>::gemv(ArgTrans::param, mm, nn, value_type(alpha), A.data(), A.stride(1), B.data(),
                               B.stride(0), value_type(beta), C.data(), C.stride(0));
      } else {
        const int mm = C.extent(0), nn = C.extent(1), kk = B.extent(0);
        Blas<value_type>::gemm(ArgTrans::param, Trans::NoTranspose::param, mm, nn, kk, value_type(alpha), A.data(),
                               A.stride(1), B.data(), B.stride(1), value_type(beta), C.data(), C.stride(1));
      }
    }
    return 0;
  }
#if defined(KOKKOS_ENABLE_CUDA)
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int cublas_invoke(cublasHandle_t &handle, const ScalarType alpha, const ViewTypeA &A,
                                  const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;

    const ordinal_type m = C.extent(0), n = C.extent(1);

    int r_val(0);
    if (m > 0 && n > 0) {
      if (n == 1) {
        const int mm = A.extent(0), nn = A.extent(1);
        r_val = Blas<value_type>::gemv(handle, ArgTrans::cublas_param, mm, nn, alpha, A.data(), A.stride(1), B.data(),
                                       B.stride(0), beta, C.data(), C.stride(0));
      } else {
        const int mm = C.extent(0), nn = C.extent(1), kk = B.extent(0);
        r_val =
            Blas<value_type>::gemm(handle, ArgTrans::cublas_param, Trans::NoTranspose::cublas_param, mm, nn, kk, alpha,
                                   A.data(), A.stride(1), B.data(), B.stride(1), beta, C.data(), C.stride(1));
      }
    }
    return r_val;
  }
#endif

#if defined(KOKKOS_ENABLE_HIP)
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int rocblas_invoke(rocblas_handle &handle, const ScalarType alpha, const ViewTypeA &A,
                                   const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;

    const ordinal_type m = C.extent(0), n = C.extent(1);

    int r_val(0);
    if (m > 0 && n > 0) {
      if (n == 1) {
        const int mm = A.extent(0), nn = A.extent(1);
        r_val = Blas<value_type>::gemv(handle, ArgTrans::rocblas_param, mm, nn, alpha, A.data(), A.stride(1), B.data(),
                                       B.stride(0), beta, C.data(), C.stride(0));
      } else {
        const int mm = C.extent(0), nn = C.extent(1), kk = B.extent(0);
        r_val =
            Blas<value_type>::gemm(handle, ArgTrans::rocblas_param, Trans::NoTranspose::rocblas_param, mm, nn, kk,
                                   alpha, A.data(), A.stride(1), B.data(), B.stride(1), beta, C.data(), C.stride(1));
      }
    }
    return r_val;
  }
#endif

#if defined(KOKKOS_ENABLE_SYCL)
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int oneapi_invoke(sycl::queue &handle, const ScalarType alpha, const ViewTypeA &A,
                                  const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;

    const ordinal_type m = C.extent(0), n = C.extent(1);

    int r_val(0);
    if (m > 0 && n > 0) {
      sycl::event ev;
      try {
        if (n == 1) {
          const int mm = A.extent(0), nn = A.extent(1);
          ev = oneapi::mkl::blas::column_major::gemv(handle, ArgTrans::oneapi_param, mm, nn, alpha, A.data(), A.stride(1), B.data(),
                                                     B.stride(0), beta, C.data(), C.stride(0));
        } else {
          const int mm = C.extent(0), nn = C.extent(1), kk = B.extent(0);
          ev = oneapi::mkl::blas::column_major::gemm(handle, ArgTrans::oneapi_param, Trans::NoTranspose::oneapi_param, mm, nn, kk,
                                                     alpha, A.data(), A.stride(1), B.data(), B.stride(1), beta, C.data(), C.stride(1));
        }
        ev.wait_and_throw();
      } catch (const oneapi::mkl::lapack::exception& e) {
        std::cout << " oneAPI Gemm threw: " << e.what() << std::endl;
        r_val = e.info();
      } catch (const std::exception& e) {
        std::cout << " Gemm threw: " << e.what() << std::endl;
        r_val = -1;
      }
    }
    return r_val;
  }
#endif

#if defined(TACHO_HAVE_KOKKOS_KERNELS)
  template <typename MemberType, typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int KokkosKernels_invoke(MemberType &member, const ScalarType alpha, const ViewTypeA &A, const ViewTypeB &B,
                                         const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::execution_space exec_space;

    int r_val(0);
    try {
      exec_space exec_instance;
      ExecSpaceFactory<exec_space>::createInstance(member, exec_instance);
      KokkosBlas::gemm(exec_instance, &ArgTrans::param, "N", alpha, A, B, beta, C);
    } catch (const std::exception& e) {
      std::cout << " KokkosBlas::gemm threw for GEMV_OnDevice: " << e.what() << std::endl;
      r_val = -1;
    }
    return r_val;
  }
#endif

  template <typename MemberType, typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int invoke(MemberType &member, const ScalarType alpha, const ViewTypeA &A, const ViewTypeB &B,
                           const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeB::non_const_value_type value_type_b;
    typedef typename ViewTypeC::non_const_value_type value_type_c;

    typedef typename ViewTypeA::memory_space memory_space;
    typedef typename ViewTypeB::memory_space memory_space_b;
    typedef typename ViewTypeC::memory_space memory_space_c;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeB::rank == 2, "B is not rank 2 view.");
    static_assert(ViewTypeC::rank == 2, "C is not rank 2 view.");

    static_assert(std::is_same<value_type, value_type_b>::value && std::is_same<value_type_b, value_type_c>::value,
                  "A, B and C do not have the same value type.");

    static_assert(std::is_same<memory_space, memory_space_b>::value &&
                      std::is_same<memory_space_b, memory_space_c>::value,
                  "A, B and C do not have the same memory space.");
    int r_val(-1);
    if (std::is_same<memory_space, Kokkos::HostSpace>::value) {
      r_val = blas_invoke(alpha, A, B, beta, C);
      return r_val;
    }
#if defined(KOKKOS_ENABLE_CUDA)
    if (std::is_same<memory_space, Kokkos::CudaSpace>::value || std::is_same<memory_space, Kokkos::CudaUVMSpace>::value) {
      r_val = cublas_invoke(member, alpha, A, B, beta, C);
      return r_val;
    }
#elif defined(KOKKOS_ENABLE_HIP)
    if (std::is_same<memory_space, Kokkos::HIPSpace>::value) {
      r_val = rocblas_invoke(member, alpha, A, B, beta, C);
      return r_val;
    }
#elif defined(KOKKOS_ENABLE_SYCL)
    if (std::is_same<memory_space, Kokkos::SYCLDeviceUSMSpace>::value) {
      r_val = oneapi_invoke(member, alpha, A, B, beta, C);
      return r_val;
    }
#endif
#if defined(TACHO_HAVE_KOKKOS_KERNELS)
    // Default (in case all the above did not return)
    r_val = KokkosKernels_invoke(member, alpha, A, B, beta, C);
#endif
    return r_val;
  }
};

} // namespace Tacho
#endif
