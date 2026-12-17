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
#ifndef __TACHO_GEMM_TRIANGULAR_ON_DEVICE_HPP__
#define __TACHO_GEMM_TRIANGULAR_ON_DEVICE_HPP__

/// \file  Tacho_GemmTriangulr_OnDevice.hpp
/// \brief BLAS general matrix matrix multiplication
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_Blas_External.hpp"

namespace Tacho {

template <>
struct GemmTriangular<Trans::Transpose, Trans::NoTranspose, Uplo::Upper, Algo::OnDevice> {
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int blas_invoke(const ScalarType alpha, const ViewTypeA &A, const ViewTypeB &B, const ScalarType beta,
                                const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeB::non_const_value_type value_type_b;
    typedef typename ViewTypeC::non_const_value_type value_type_c;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeB::rank == 2, "B is not rank 2 view.");
    static_assert(ViewTypeC::rank == 2, "C is not rank 2 view.");

    static_assert(std::is_same<value_type, value_type_b>::value && std::is_same<value_type_b, value_type_c>::value,
                  "A, B and C do not have the same value type.");

    const ordinal_type m = C.extent(0), n = C.extent(1), k = B.extent(0);

    if (m > 0 && n > 0 && k > 0) {
      if (m == n) {
        const ordinal_type b = 32;
        value_type *aptr = A.data(), *bptr = B.data(), *cptr = C.data();
        const int as1 = A.stride(1), bs1 = B.stride(1), cs1 = C.stride(1);
        for (ordinal_type i = 0; i < m; i += b) {
          const ordinal_type m2 = i + b, mm = (m2 > m ? m : m2), nn = mm - i;
          value_type *aaptr = aptr, *bbptr = bptr + i * bs1, *ccptr = cptr + i * cs1;
          Blas<value_type>::gemm(Trans::Transpose::param, Trans::NoTranspose::param, mm, nn, k, value_type(alpha),
                                 aaptr, as1, bbptr, bs1, value_type(beta), ccptr, cs1);
        }
      } else {
        TACHO_TEST_FOR_ABORT(true, "C is not a square matrix");
      }
    }
    return 0;
  }

#if defined(KOKKOS_ENABLE_CUDA)
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int cublas_invoke(cublasHandle_t &handle, const ScalarType alpha, const ViewTypeA &A,
                                  const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeB::non_const_value_type value_type_b;
    typedef typename ViewTypeC::non_const_value_type value_type_c;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeB::rank == 2, "B is not rank 2 view.");
    static_assert(ViewTypeC::rank == 2, "C is not rank 2 view.");

    static_assert(std::is_same<value_type, value_type_b>::value && std::is_same<value_type_b, value_type_c>::value,
                  "A, B and C do not have the same value type.");

    const ordinal_type m = C.extent(0), n = C.extent(1), k = B.extent(0);

    if (m > 0 && n > 0 && k > 0) {
      if (m == n) {
        char *b_env = getenv("TACHO_BLOCK_SIZE");
        const ordinal_type b = (b_env == NULL ? 256 : atoi(b_env));
        value_type *aptr = A.data(), *bptr = B.data(), *cptr = C.data();
        const int as1 = A.stride(1), bs1 = B.stride(1), cs1 = C.stride(1);
        if (m < 2 * b) {
          Blas<value_type>::gemm(handle, Trans::Transpose::cublas_param, Trans::NoTranspose::cublas_param, m, n, k,
                                 value_type(alpha), aptr, as1, bptr, bs1, value_type(beta), cptr, cs1);
        } else {
          for (ordinal_type i = 0; i < m; i += b) {
            const ordinal_type m2 = i + b, mm = (m2 > m ? m : m2), nn = mm - i;
            value_type *aaptr = aptr, *bbptr = bptr + i * bs1, *ccptr = cptr + i * cs1;
            Blas<value_type>::gemm(handle, Trans::Transpose::cublas_param, Trans::NoTranspose::cublas_param, mm, nn, k,
                                   value_type(alpha), aaptr, as1, bbptr, bs1, value_type(beta), ccptr, cs1);
          }
        }
      } else {
        TACHO_TEST_FOR_ABORT(true, "C is not a square matrix");
      }
    }
    return 0;
  }
#endif

#if defined(KOKKOS_ENABLE_HIP)
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int rocblas_invoke(rocblas_handle &handle, const ScalarType alpha, const ViewTypeA &A,
                                   const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeB::non_const_value_type value_type_b;
    typedef typename ViewTypeC::non_const_value_type value_type_c;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeB::rank == 2, "B is not rank 2 view.");
    static_assert(ViewTypeC::rank == 2, "C is not rank 2 view.");

    static_assert(std::is_same<value_type, value_type_b>::value && std::is_same<value_type_b, value_type_c>::value,
                  "A, B and C do not have the same value type.");

    const ordinal_type m = C.extent(0), n = C.extent(1), k = B.extent(0);

    if (m > 0 && n > 0 && k > 0) {
      if (m == n) {
        char *nb_env = getenv("TACHO_BLOCK_SIZE");
        const ordinal_type b = (nb_env == NULL ? 256 : atoi(nb_env));
        value_type *aptr = A.data(), *bptr = B.data(), *cptr = C.data();
        const int as1 = A.stride(1), bs1 = B.stride(1), cs1 = C.stride(1);
        if (m < 2 * b) {
          Blas<value_type>::gemm(handle, Trans::Transpose::rocblas_param, Trans::NoTranspose::rocblas_param, m, n, k,
                                 value_type(alpha), aptr, as1, bptr, bs1, value_type(beta), cptr, cs1);
        } else {
          for (ordinal_type i = 0; i < m; i += b) {
            const ordinal_type m2 = i + b, mm = (m2 > m ? m : m2), nn = mm - i;
            value_type *aaptr = aptr, *bbptr = bptr + i * bs1, *ccptr = cptr + i * cs1;
            Blas<value_type>::gemm(handle, Trans::Transpose::rocblas_param, Trans::NoTranspose::rocblas_param, mm, nn,
                                   k, value_type(alpha), aaptr, as1, bbptr, bs1, value_type(beta), ccptr, cs1);
          }
        }
      } else {
        TACHO_TEST_FOR_ABORT(true, "C is not a square matrix");
      }
    }
    return 0;
  }
#endif

#if defined(KOKKOS_ENABLE_SYCL)
  template <typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int oneapi_invoke(sycl::queue &handle, const ScalarType alpha, const ViewTypeA &A,
                                  const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeB::non_const_value_type value_type_b;
    typedef typename ViewTypeC::non_const_value_type value_type_c;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeB::rank == 2, "B is not rank 2 view.");
    static_assert(ViewTypeC::rank == 2, "C is not rank 2 view.");

    static_assert(std::is_same<value_type, value_type_b>::value && std::is_same<value_type_b, value_type_c>::value,
                  "A, B and C do not have the same value type.");

    const ordinal_type m = C.extent(0), n = C.extent(1), k = B.extent(0);

    int r_val = 0;
    if (m > 0 && n > 0 && k > 0) {
      if (m == n) {
        char *nb_env = getenv("TACHO_BLOCK_SIZE");
        const ordinal_type b = (nb_env == NULL ? 256 : atoi(nb_env));
        value_type *aptr = A.data(), *bptr = B.data(), *cptr = C.data();
        const int as1 = A.stride(1), bs1 = B.stride(1), cs1 = C.stride(1);
        sycl::event ev;
        try {
          if (m < 2 * b) {
            ev = oneapi::mkl::blas::column_major::gemm(handle, Trans::Transpose::oneapi_param, Trans::NoTranspose::oneapi_param, m, n, k,
                                                       value_type(alpha), aptr, as1, bptr, bs1, value_type(beta), cptr, cs1);
            ev.wait_and_throw();
          } else {
            for (ordinal_type i = 0; i < m; i += b) {
              const ordinal_type m2 = i + b, mm = (m2 > m ? m : m2), nn = mm - i;
              value_type *aaptr = aptr, *bbptr = bptr + i * bs1, *ccptr = cptr + i * cs1;
              ev = oneapi::mkl::blas::column_major::gemm(handle, Trans::Transpose::oneapi_param, Trans::NoTranspose::oneapi_param, mm, nn,
                                                         k, value_type(alpha), aaptr, as1, bbptr, bs1, value_type(beta), ccptr, cs1);
              ev.wait_and_throw();
            }
          }
        } catch (const oneapi::mkl::lapack::exception& e) {
          std::cout << " oneAPI threw for GemmTriangle: " << e.what() << std::endl;
          r_val = e.info();
        } catch (const std::exception& e) {
          std::cout << " GemmTriangle threw: " << e.what() << std::endl;
          r_val = -1;
        }
      } else {
        TACHO_TEST_FOR_ABORT(true, "C is not a square matrix");
      }
    }
    return r_val;
  }
#endif

#if defined(TACHO_HAVE_KOKKOS_KERNELS)
  template <typename MemberType, typename ScalarType, typename ViewTypeA, typename ViewTypeB, typename ViewTypeC>
  inline static int KokkosKernels_invoke(MemberType &member, const ScalarType alpha, const ViewTypeA &A,
                                         const ViewTypeB &B, const ScalarType beta, const ViewTypeC &C) {
    typedef typename ViewTypeA::execution_space exec_space;
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeB::non_const_value_type value_type_b;
    typedef typename ViewTypeC::non_const_value_type value_type_c;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeB::rank == 2, "B is not rank 2 view.");
    static_assert(ViewTypeC::rank == 2, "C is not rank 2 view.");

    static_assert(std::is_same<value_type, value_type_b>::value && std::is_same<value_type_b, value_type_c>::value,
                  "A, B and C do not have the same value type.");

    using range_type = Kokkos::pair<ordinal_type, ordinal_type>;
    const ordinal_type m = C.extent(0), n = C.extent(1), k = B.extent(0);

    int r_val = 0;
    if (m > 0 && n > 0 && k > 0) {
      if (m == n) {
        try {
          exec_space exec_instance;
          ExecSpaceFactory<exec_space>::createInstance(member, exec_instance);

          char *nb_env = getenv("TACHO_BLOCK_SIZE");
          const ordinal_type nb = (nb_env == NULL ? 256 : atoi(nb_env));
          if (m < 2 * nb) {
            KokkosBlas::gemm(exec_instance, "T", "N", alpha, A, B, beta, C);
          } else {
            for (ordinal_type i = 0; i < m && r_val == 0; i += nb) {
              const ordinal_type m2 = i + nb;
              const ordinal_type mm = (m2 > m ? m : m2);
              const ordinal_type nn = mm - i;

              const auto a = Kokkos::subview(A, Kokkos::ALL(),     range_type(0, mm));
              const auto b = Kokkos::subview(B, Kokkos::ALL(),     range_type(i, i+nn));
              const auto c = Kokkos::subview(C, range_type(0, mm), range_type(i, i+nn));
              KokkosBlas::gemm(exec_instance, "T", "N", alpha, a, b, beta, c);
            }
          }
        } catch (const std::exception& e) {
          std::cout << " KokkosBlas::gemm threw for gemmTriangle: " << e.what() << std::endl;
          r_val = -1;
        }
      } else {
        TACHO_TEST_FOR_ABORT(true, "C is not a square matrix");
      }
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
