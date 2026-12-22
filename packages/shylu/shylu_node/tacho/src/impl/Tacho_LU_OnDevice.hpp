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
#ifndef __TACHO_LU_ON_DEVICE_HPP__
#define __TACHO_LU_ON_DEVICE_HPP__

/// \file  Tacho_LU_OnDevice.hpp
/// \brief LU device solver
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_LU_External.hpp"

namespace Tacho {

template <> struct LU<Algo::OnDevice> {
  template <typename ViewTypeA, typename ViewTypeP>
  inline static int lapack_invoke(const ViewTypeA &A, const ViewTypeP &P) {
    return LU<Algo::External>::invoke(A, P);
  }

#if defined(KOKKOS_ENABLE_CUDA)
  template <typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  inline static int cusolver_invoke(cusolverDnHandle_t &handle, const ViewTypeA &A, const ViewTypeP &P,
                                    const ViewTypeW &W, int *devInfo) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0), n = A.extent(1);

    int r_val(0);
    if (m > 0 && n > 0) {
      value_type *workspace = W.data() + 1;
      // int lwork = (W.span()-1);
      r_val = Lapack<value_type>::getrf(handle, m, n, A.data(), A.stride(1), workspace, P.data(), devInfo);
    }
    return r_val;
  }

  template <typename ViewTypeA>
  inline static int cusolver_buffer_size(cusolverDnHandle_t &handle, const ViewTypeA &A, int *lwork) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0), n = A.extent(1);

    int r_val(0);
    if (m > 0)
      r_val = Lapack<value_type>::getrf_buffersize(handle, m, n, A.data(), A.stride(1), lwork);
    return r_val;
  }
#endif

#if defined(KOKKOS_ENABLE_HIP)
  template <typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  inline static int rocsolver_invoke(rocblas_handle &handle, const ViewTypeA &A, const ViewTypeP &P,
                                     const ViewTypeW &W, int *devInfo) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0), n = A.extent(1);

    int r_val(0);
    if (m > 0 && n > 0) {
      r_val = Lapack<value_type>::getrf(handle, m, n, A.data(), A.stride(1), P.data(), devInfo);
    }
    return r_val;
  }
#endif

#if defined(KOKKOS_ENABLE_SYCL)
  // Direct call to oneAPI (instead of Lapack_External) to avoid conflicts with MKL (which is included through oneAPI)
  template <typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  inline static int oneapi_invoke(sycl::queue &handle, const ViewTypeA &A, const ViewTypeP &P,
                                  const ViewTypeW &W) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeW::non_const_value_type work_value_type;
    typedef typename ViewTypeP::non_const_value_type pivot_ordinal_type;
    const ordinal_type m = A.extent(0), n = A.extent(1);

    int r_val(0);
    if (m > 0 && n > 0) {
      try {
        value_type *workspace = W.data();
        int lwork = W.span();
	if constexpr (std::is_same_v<pivot_ordinal_type, std::int64_t>) {
          sycl::event ev = oneapi::mkl::lapack::getrf(handle, m, n, A.data(), A.stride(1), P.data(), workspace, lwork);
          ev.wait_and_throw();
	} else {
          typedef typename ViewTypeP::device_type device_type;
          std::int64_t mn = std::min(m, n);
	  Kokkos::View<std::int64_t *, device_type> oneapiP("oneapiP", mn);
          sycl::event ev = oneapi::mkl::lapack::getrf(handle, m, n, A.data(), A.stride(1), oneapiP.data(), workspace, lwork);
          ev.wait_and_throw();

	  auto exec_instance = Kokkos::SYCL(handle);
          Kokkos::RangePolicy<Kokkos::SYCL> range_policy(exec_instance, 0, mn);
          Kokkos::parallel_for(
              range_policy, KOKKOS_LAMBDA(const ordinal_type i) {
                P(i) = oneapiP(i);
          });
	}
      } catch (const oneapi::mkl::lapack::exception& e) {
        std::cout << " oneAPI GETRF threw: " << e.what() << std::endl;
        r_val = e.info();
      } catch (const std::exception& e) {
        std::cout << " GETRF threw: " << e.what() << std::endl;
        r_val = -1;
      }
    }
    return r_val;
  }

  template <typename ViewTypeA>
  inline static int oneapi_buffer_size(sycl::queue &handle, const ViewTypeA &A, int *lwork) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0), n = A.extent(1);

    int r_val(0);
    if (m > 0 && n > 0)
      r_val = oneapi::mkl::lapack::getrf_scratchpad_size<value_type>(handle, m, n, A.stride(1));
    *lwork = r_val;
    return r_val;
  }
#endif

  /// Workspace query (W empty) and factorization. The returned value is the library status (the
  /// host call throws on failure), or the workspace size for a query. On CUDA/HIP the info goes to
  /// the first entry of W, which stays reserved for it because the 4-argument overload and the sizing
  /// of W use it.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  inline static int invoke(MemberType &member, const ViewTypeA &A, const ViewTypeP &P, const ViewTypeW &W) {
    return invoke_impl(member, A, P, W, static_cast<int *>(nullptr));
  }

  /// Factorization with the result (info: 0 ok, nonzero failure) written to *info, a slot in the
  /// memory space of A, so concurrent calls can use separate slots and the host can read them later.
  /// The returned value is the library status only; a failed factorization is not an error here.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  inline static int invoke(MemberType &member, const ViewTypeA &A, const ViewTypeP &P, const ViewTypeW &W,
                           int *info) {
    return invoke_impl(member, A, P, W, info);
  }

private:
  template <typename MemberType, typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  inline static int invoke_impl(MemberType &member, const ViewTypeA &A, const ViewTypeP &P, const ViewTypeW &W,
                                int *info) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeW::non_const_value_type value_type_w;

    typedef typename ViewTypeA::memory_space memory_space;
    typedef typename ViewTypeW::memory_space memory_space_w;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeP::rank == 1, "P is not rank 1 view.");
    static_assert(ViewTypeW::rank == 1, "W is not rank 1 view.");

    static_assert(std::is_same<value_type, value_type_w>::value, "A and W do not have the same value type.");

    static_assert(std::is_same<memory_space, memory_space_w>::value, "A and W do not have the same memory space.");
    int r_val(-1);
    if (std::is_same<memory_space, Kokkos::HostSpace>::value) {
      TACHO_TEST_FOR_EXCEPTION(A.data() == NULL, std::logic_error, "Error: A has null data pointer");
      TACHO_TEST_FOR_EXCEPTION(P.data() == NULL, std::logic_error, "Error: P has null data pointer");
      if (info == nullptr) {
        r_val = lapack_invoke(A, P);
      } else {
        // report the failure through the slot instead of throwing
        TACHO_TEST_FOR_EXCEPTION(P.extent(0) < 4 * A.extent(0), std::runtime_error, "P should be 4*A.extent(0) .");
        int getrf_info(0);
        const ordinal_type m = A.extent(0), n = A.extent(1);
        if (m > 0 && n > 0)
          Lapack<value_type>::getrf(m, n, A.data(), A.stride(1), P.data(), &getrf_info);
        r_val = PivotTolerance::report_info<memory_space>(getrf_info, info);
      }
    }

#if defined(KOKKOS_ENABLE_CUDA)
    if (std::is_same<memory_space, Kokkos::CudaSpace>::value ||
        std::is_same<memory_space, Kokkos::CudaUVMSpace>::value) {
      if (W.span() == 0) {
        int lwork;
        r_val = cusolver_buffer_size(member, A, &lwork);
        r_val = lwork + 1;
      } else
        r_val = cusolver_invoke(member, A, P, W, info != nullptr ? info : (int *)W.data());
    }
#endif
#if defined(KOKKOS_ENABLE_HIP)
    if (std::is_same<memory_space, Kokkos::HIPSpace>::value) {
      if (W.span() == 0) {
        r_val = 2;
      } else
        r_val = rocsolver_invoke(member, A, P, W, info != nullptr ? info : (int *)W.data());
    }
#endif
#if defined(KOKKOS_ENABLE_SYCL)
    if (std::is_same<memory_space, Kokkos::SYCLDeviceUSMSpace>::value) {
      if (W.span() == 0) {
        int lwork;
        r_val = oneapi_buffer_size(member, A, &lwork);
      } else {
        r_val = oneapi_invoke(member, A, P, W);
        r_val = PivotTolerance::report_info<memory_space>(r_val, info);
      }
    }
#endif
    return r_val;
  }

public:
  template <typename ViewTypeP> inline static int lapack_modify(const ordinal_type m, const ViewTypeP &P) {
    return LU<Algo::External>::modify(m, P);
  }

#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP) || defined(KOKKOS_ENABLE_SYCL)
  template <typename ExecSpaceType, typename ViewTypeP>
  inline static int device_modify(ExecSpaceType &exec_instance, const ordinal_type m, const ViewTypeP &P) {
    using exec_space = ExecSpaceType;

    int r_val(0);
    if (m > 0) {
      ordinal_type *KOKKOS_RESTRICT ipiv = P.data(), *KOKKOS_RESTRICT fpiv = ipiv + m, *KOKKOS_RESTRICT perm = fpiv + m,
                                 *KOKKOS_RESTRICT peri = perm + m;

      Kokkos::RangePolicy<exec_space> range_policy(exec_instance, 0, m);
      Kokkos::RangePolicy<exec_space> single_policy(exec_instance, 0, 1);
      Kokkos::parallel_for(
          range_policy, KOKKOS_LAMBDA(const ordinal_type i) {
            perm[i] = i;
            fpiv[i] = ipiv[i] - i - 1;
          });
      exec_instance.fence();
      Kokkos::parallel_for(
          single_policy, KOKKOS_LAMBDA(const ordinal_type j) {
            for (ordinal_type i = 0; i < m; ++i) {
              if (fpiv[i]) {
                const ordinal_type pidx = i + fpiv[i];
                swap_i(perm, i, pidx);
              }
            }
          });
      exec_instance.fence();
      Kokkos::parallel_for(
          "PermutationInverse", range_policy, KOKKOS_LAMBDA(const ordinal_type i) { peri[perm[i]] = i; });
    }
    return r_val;
  }
#endif

  template <typename MemberType, typename ViewTypeP>
  inline static int modify(MemberType &member, const ordinal_type m, const ViewTypeP &P) {
    typedef typename ViewTypeP::memory_space memory_space;

    static_assert(ViewTypeP::rank == 1, "P is not rank 1 view.");

    int r_val(-1);
    if (std::is_same<memory_space, Kokkos::HostSpace>::value) {
      r_val = lapack_modify(m, P);
      return r_val;
    }

#if defined(KOKKOS_ENABLE_CUDA)
    if (std::is_same<memory_space, Kokkos::CudaSpace>::value ||
        std::is_same<memory_space, Kokkos::CudaUVMSpace>::value) {
      r_val = device_modify(member, m, P);
      return r_val;
    }
#endif
#if defined(KOKKOS_ENABLE_HIP)
    if (std::is_same<memory_space, Kokkos::HIPSpace>::value) {
      r_val = device_modify(member, m, P);
      return r_val;
    }
#endif
#if defined(KOKKOS_ENABLE_SYCL)
    if (std::is_same<memory_space, Kokkos::SYCLDeviceUSMSpace>::value) {
      r_val = device_modify(member, m, P);
      return r_val;
    }
#endif
    return r_val;
  }
};
} // namespace Tacho
#endif
