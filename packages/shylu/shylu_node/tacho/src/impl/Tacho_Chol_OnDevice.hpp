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
#ifndef __TACHO_CHOL_ON_DEVICE_HPP__
#define __TACHO_CHOL_ON_DEVICE_HPP__

/// \file  Tacho_Chol_OnDevice.hpp
/// \brief BLAS general matrix matrix multiplication
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_PivotTolerance.hpp"

namespace Tacho {

template <typename ArgUplo> struct Chol<ArgUplo, Algo::OnDevice> {
  template <typename ViewTypeA> inline static int lapack_invoke(const ViewTypeA &A) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0) {
      Lapack<value_type>::potrf(ArgUplo::param, m, A.data(), A.stride(1), &r_val);
    }
    return r_val;
  }

#if defined(KOKKOS_ENABLE_CUDA)
  template <typename ViewTypeA, typename ViewTypeW>
  inline static int cusolver_invoke(cusolverDnHandle_t &handle, const ViewTypeA &A, const ViewTypeW &W, int *devInfo) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeW::non_const_value_type work_value_type;
    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0) {
      value_type *workspace = W.data() + 1;
      int lwork = W.span() - 1;
      r_val = Lapack<value_type>::potrf(handle, ArgUplo::cublas_param, m, A.data(), A.stride(1), workspace, lwork,
                                        devInfo);
    }
    return r_val;
  }

  template <typename ViewTypeA>
  inline static int cusolver_buffer_size(cusolverDnHandle_t &handle, const ViewTypeA &A, int *lwork) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0)
      r_val = Lapack<value_type>::potrf_buffersize(handle, ArgUplo::cublas_param, m, A.data(), A.stride(1), lwork);
    return r_val;
  }
#endif

#if defined(KOKKOS_ENABLE_HIP)
  template <typename ViewTypeA, typename ViewTypeW>
  inline static int rocsolver_invoke(rocblas_handle &handle, const ViewTypeA &A, const ViewTypeW &W, int *devInfo) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0) {
      r_val = Lapack<value_type>::potrf(handle, ArgUplo::rocblas_param, m, A.data(), A.stride(1), devInfo);
    }
    return r_val;
  }
#endif

#if defined(TACHO_HAVE_KOKKOS_KERNELS)
  template <typename MemberType, typename ViewTypeA>
  inline static int KokkosKernels_invoke(MemberType &member, const ViewTypeA &A) {
    typedef typename ViewTypeA::execution_space exec_space;

    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0) {
      try {
        exec_space exec_instance;
        ExecSpaceFactory<exec_space>::createInstance(member, exec_instance);

        KokkosLapack::potrf(exec_instance, &ArgUplo::param, A);
      } catch (const std::exception& e) {
        std::cout << " KokkosLapack::potrf threw: " << e.what() << std::endl;
        r_val = -1;
      }
    }
    return r_val;
  }
#endif

#if defined(KOKKOS_ENABLE_SYCL)
  // Direct call to oneAPI (instead of Lapack_External) to avoid conflicts with MKL (which is included through oneAPI)
  template <typename ViewTypeA, typename ViewTypeW>
  inline static int oneapi_invoke(sycl::queue &handle, const ViewTypeA &A, const ViewTypeW &W) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeW::non_const_value_type work_value_type;
    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0) {
      try {
        value_type *workspace = W.data();
        int lwork = W.span();
        sycl::event ev = oneapi::mkl::lapack::potrf(handle, ArgUplo::oneapi_param, m, A.data(), A.stride(1), workspace, lwork);
        ev.wait_and_throw();
      } catch (const oneapi::mkl::lapack::exception& e) {
        std::cout << " oneAPI POTRF threw: " << e.what() << std::endl;
        r_val = e.info();
      } catch (const std::exception& e) {
        std::cout << " POTRF threw: " << e.what() << std::endl;
        r_val = -1;
      }
    }
    return r_val;
  }

  template <typename ViewTypeA>
  inline static int oneapi_buffer_size(sycl::queue &handle, const ViewTypeA &A, int *lwork) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    const ordinal_type m = A.extent(0);

    int r_val(0);
    if (m > 0)
      r_val = oneapi::mkl::lapack::potrf_scratchpad_size<value_type>(handle, ArgUplo::oneapi_param, m, A.stride(1));
    *lwork = r_val;
    return r_val;
  }
#endif

  /// Workspace query (W empty) and factorization. The returned value is the library status, or the
  /// workspace size for a query. The factorization result (info) goes to the first entry of W
  /// on CUDA/HIP, and is returned on the other backends. W[0] stays reserved for it, because this
  /// overload (and the sizing of W) is also used by NoPivotLDL (and Cholesky) workspace sizing and by callers without an info slot.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeW>
  inline static int invoke(MemberType &member, const ViewTypeA &A, const ViewTypeW &W) {
    return invoke_impl(member, A, W, static_cast<int *>(nullptr));
  }

  /// Factorization with the result (info: 0 ok, nonzero failure) written to *info, a slot in the
  /// memory space of A, so concurrent calls can use separate slots and the host can read them later.
  /// The returned value is the library status only; a failed factorization is not an error here.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeW>
  inline static int invoke(MemberType &member, const ViewTypeA &A, const ViewTypeW &W, int *info) {
    return invoke_impl(member, A, W, info);
  }

private:
  template <typename MemberType, typename ViewTypeA, typename ViewTypeW>
  inline static int invoke_impl(MemberType &member, const ViewTypeA &A, const ViewTypeW &W, int *info) {
    typedef typename ViewTypeA::non_const_value_type value_type;
    typedef typename ViewTypeW::non_const_value_type value_type_w;

    typedef typename ViewTypeA::memory_space memory_space;
    typedef typename ViewTypeW::memory_space memory_space_w;

    static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
    static_assert(ViewTypeW::rank == 1, "W is not rank 1 view.");

    static_assert(std::is_same<value_type, value_type_w>::value, "A and W do not have the same value type.");

    static_assert(std::is_same<memory_space, memory_space_w>::value, "A and W do not have the same memory space.");
    int r_val(-1);
    if (std::is_same<memory_space, Kokkos::HostSpace>::value) {
      r_val = lapack_invoke(A);
      return PivotTolerance::report_info<memory_space>(r_val, info);
    }

#if defined(KOKKOS_ENABLE_CUDA)
    if (std::is_same<memory_space, Kokkos::CudaSpace>::value ||
        std::is_same<memory_space, Kokkos::CudaUVMSpace>::value) {
      if (W.span() == 0) {
        int lwork;
        r_val = cusolver_buffer_size(member, A, &lwork);
        r_val = lwork + 1;
      } else {
        r_val = cusolver_invoke(member, A, W, info != nullptr ? info : (int *)W.data());
      }
      return r_val;
    }
#elif defined(KOKKOS_ENABLE_HIP)
    if (std::is_same<memory_space, Kokkos::HIPSpace>::value) {
      if (W.span() == 0) {
        r_val = 2;
      } else {
        r_val = rocsolver_invoke(member, A, W, info != nullptr ? info : (int *)W.data());
      }
      return r_val;
    }
#elif defined(KOKKOS_ENABLE_SYCL)
    if (std::is_same<memory_space, Kokkos::SYCLDeviceUSMSpace>::value) {
      if (W.span() == 0) {
        int lwork;
        r_val = oneapi_buffer_size(member, A, &lwork);
        return r_val;
      } else {
        r_val = oneapi_invoke(member, A, W);
        return PivotTolerance::report_info<memory_space>(r_val, info);
      }
    }
#endif
#if defined(TACHO_HAVE_KOKKOS_KERNELS)
    // Default (in case all the above did not return)
    if (W.span() == 0) {
      // Kokkos-Kernels will allocate workspace on the fly
      return 1;
    } else {
      r_val = KokkosKernels_invoke(member, A);
      return PivotTolerance::report_info<memory_space>(r_val, info);
    }
#endif

    return r_val;
  }
};

} // namespace Tacho
#endif
