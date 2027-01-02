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
#ifndef __TACHO_CHOL_EXTERNAL_HPP__
#define __TACHO_CHOL_EXTERNAL_HPP__

/// \file  Tacho_Chol_Upper_ExternalLapack.hpp
/// \brief LAPACK upper Cholesky factorization
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_Lapack_External.hpp"
#include "Tacho_PivotTolerance.hpp"

namespace Tacho {

/// LAPACK Chol
/// ===========
template <typename ArgUplo> struct Chol<ArgUplo, Algo::External> {
  template <typename ViewTypeA> inline static int invoke(const ViewTypeA &A) {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeA::execution_space>;

    if constexpr(runOnHost) {
      typedef typename ViewTypeA::non_const_value_type value_type;
      static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");

      int r_val = 0;
      const ordinal_type m = A.extent(0);
      if (m > 0) {
        Lapack<value_type>::potrf(ArgUplo::param, m, A.data(), A.stride(1), &r_val);
        TACHO_TEST_FOR_EXCEPTION(r_val, std::runtime_error, "LAPACK (potrf) returns non-zero error code.");
      }
      return r_val;
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
      return -1;
    }
  }

  template <typename MemberType, typename ViewTypeA>
  KOKKOS_INLINE_FUNCTION static int invoke(MemberType &member, const ViewTypeA &A) {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeA::execution_space>;

    if constexpr(runOnHost) {
      int r_val = 0;
      r_val = invoke(A);
      KOKKOS_IF_ON_HOST((TACHO_TEST_FOR_EXCEPTION(r_val, std::runtime_error, "LAPACK (potrf) returns non-zero error code.");))
      return r_val;
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
      return 0;
    }
  }

  /// tol > 0 without a workspace: the team kernel, which replaces pivots with |a| < tol by tol
  /// (same as Algo::Internal on device), runs directly.
  template <typename MemberType, typename ViewTypeA>
  KOKKOS_INLINE_FUNCTION static int invoke(MemberType &member, const double tol, const ViewTypeA &A) {
    return invoke_with_workspace(member, tol, A, static_cast<typename ViewTypeA::non_const_value_type *>(nullptr), 0);
  }

  /// tol > 0 with a caller-provided workspace W (rank-1, at least m*m entries): LAPACK potrf runs
  /// first, and the team kernel reruns only if LAPACK fails or a pivot is below tol.
  /// The workspace is used by one thread, so the host team size must be 1.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeW>
  KOKKOS_INLINE_FUNCTION static int invoke(MemberType &member, const double tol, const ViewTypeA &A, const ViewTypeW &W) {
    static_assert(ViewTypeW::rank == 1, "W is not rank 1 view.");
    return invoke_with_workspace(member, tol, A, W.data(), W.extent(0));
  }

private:
  template <typename MemberType, typename ViewTypeA, typename ValueType>
  KOKKOS_INLINE_FUNCTION static int invoke_with_workspace(MemberType &member, const double tol, const ViewTypeA &A,
                                                          ValueType *W, const size_t nW) {
    static_assert(ArgUplo::param == 'U', "the team kernel only supports upper Cholesky");
    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeA::execution_space>;

    if constexpr(runOnHost) {
      typedef typename ViewTypeA::non_const_value_type value_type;
      static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");

      if (!(tol > 0.0))
        return invoke(member, A);

      int r_val = 0;
      const ordinal_type m = A.extent(0);
      if (m > 0) {
        r_val = PivotTolerance::potrf_upper_with_retry<value_type>(member, tol, m, A.data(), A.stride(1), W, nW, [&](int *info) {
          Lapack<value_type>::potrf(ArgUplo::param, m, A.data(), A.stride(1), info);
        });
      }
      KOKKOS_IF_ON_HOST((TACHO_TEST_FOR_EXCEPTION(r_val, std::runtime_error, "LAPACK (potrf) returns non-zero error code.");))
      return r_val;
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
      return 0;
    }
  }
};
} // namespace Tacho

#endif
