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
#ifndef __TACHO_LU_EXTERNAL_HPP__
#define __TACHO_LU_EXTERNAL_HPP__

/// \file  Tacho_LU_External.hpp
/// \brief LAPACK LU factorization
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_Lapack_External.hpp"
#include "Tacho_PivotTolerance.hpp"

namespace Tacho {

/// LAPACK LU
/// ==========
template <> struct LU<Algo::External> {
  template <typename ViewTypeA, typename ViewTypeP> inline static int invoke(const ViewTypeA &A, const ViewTypeP &P) {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeA::execution_space>;

    int r_val = 0;
    if constexpr(runOnHost) {
      typedef typename ViewTypeA::non_const_value_type value_type;

      static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
      static_assert(ViewTypeP::rank == 1, "P is not rank 1 view.");

      TACHO_TEST_FOR_EXCEPTION(P.extent(0) < 4 * A.extent(0), std::runtime_error, "P should be 4*A.extent(0) .");

      const ordinal_type m = A.extent(0), n = A.extent(1);
      if (m > 0 && n > 0) {
        /// factorize LU
        Lapack<value_type>::getrf(m, n, A.data(), A.stride(1), P.data(), &r_val);
        TACHO_TEST_FOR_EXCEPTION(r_val, std::runtime_error, "LAPACK (getrf) returns non-zero error code.");
      }
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
    }
    return r_val;
  }

  template <typename MemberType, typename ViewTypeA, typename ViewTypeP>
  KOKKOS_INLINE_FUNCTION static int invoke(MemberType &member, const ViewTypeA &A, const ViewTypeP &P) {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeA::execution_space>;

    int r_val = 0;
    if constexpr(runOnHost) {
      r_val = invoke(A, P);
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
    }
    return r_val;
  }

  /// tol > 0 without a workspace: the team kernel, which replaces pivots with |a| < tol by
  /// sign(a)*tol, runs directly.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeP>
  KOKKOS_INLINE_FUNCTION static int invoke(MemberType &member, const double tol, const ViewTypeA &A, const ViewTypeP &P) {
    return invoke_with_workspace(member, tol, A, P, static_cast<typename ViewTypeA::non_const_value_type *>(nullptr), 0);
  }

  /// tol > 0 with a caller-provided workspace W (rank-1, at least m*n entries): LAPACK getrf runs
  /// first, and the team kernel reruns only if LAPACK fails or a pivot is below tol.
  /// The workspace is used by one thread, so the host team size must be 1.
  template <typename MemberType, typename ViewTypeA, typename ViewTypeP, typename ViewTypeW>
  KOKKOS_INLINE_FUNCTION static int invoke(MemberType &member, const double tol, const ViewTypeA &A, const ViewTypeP &P,
                                           const ViewTypeW &W) {
    static_assert(ViewTypeW::rank == 1, "W is not rank 1 view.");
    return invoke_with_workspace(member, tol, A, P, W.data(), W.extent(0));
  }

private:
  template <typename MemberType, typename ViewTypeA, typename ViewTypeP, typename ValueType>
  KOKKOS_INLINE_FUNCTION static int invoke_with_workspace(MemberType &member, const double tol, const ViewTypeA &A,
                                                        const ViewTypeP &P, ValueType *W, const size_t nW) {
    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeA::execution_space>;

    int r_val = 0;
    if constexpr(runOnHost) {
      typedef typename ViewTypeA::non_const_value_type value_type;

      static_assert(ViewTypeA::rank == 2, "A is not rank 2 view.");
      static_assert(ViewTypeP::rank == 1, "P is not rank 1 view.");

      if (!(tol > 0.0))
        return invoke(member, A, P);

      KOKKOS_IF_ON_HOST((TACHO_TEST_FOR_EXCEPTION(P.extent(0) < 4 * A.extent(0), std::runtime_error, "P should be 4*A.extent(0) .");))

      const ordinal_type m = A.extent(0), n = A.extent(1);
      if (m > 0 && n > 0) {
        r_val = PivotTolerance::getrf_with_retry<value_type>(member, tol, m, n, A.data(), A.stride(1), P.data(), W, nW, [&](int *info) {
          Lapack<value_type>::getrf(m, n, A.data(), A.stride(1), P.data(), info);
        });
        KOKKOS_IF_ON_HOST((TACHO_TEST_FOR_EXCEPTION(r_val, std::runtime_error, "LAPACK (getrf) returns non-zero error code.");))
      }
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
    }
    return r_val;
  }

public:
  template <typename ViewTypeP> inline static int modify(const ordinal_type m, const ViewTypeP &P) {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeP::execution_space>;

    int r_val = 0;
    if constexpr(runOnHost) {
      static_assert(ViewTypeP::rank == 1, "P is not rank 1 view.");

      TACHO_TEST_FOR_EXCEPTION(int(P.extent(0)) < 4 * m, std::runtime_error, "P should be 4*m.");

      if (m > 0) {
        ordinal_type *KOKKOS_RESTRICT ipiv = P.data();
        ordinal_type *KOKKOS_RESTRICT fpiv = ipiv + m;
        ordinal_type *KOKKOS_RESTRICT perm = fpiv + m;
        ordinal_type *KOKKOS_RESTRICT peri = perm + m;

        for (ordinal_type i = 0; i < m; ++i)
          perm[i] = i;
        for (ordinal_type i = 0; i < m; ++i) {
          const ordinal_type pidx = ipiv[i] - 1;
          const ordinal_type fla_pivot = pidx - i;
          fpiv[i] = fla_pivot;

          /// apply pivots to perm vector
          if (i != pidx) {
            swap_i(perm, i, pidx);
          }
        }
        for (ordinal_type i = 0; i < m; ++i)
          peri[perm[i]] = i;
      }
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
    }
    return r_val;
  }

  template <typename MemberType, typename ViewTypeP>
  KOKKOS_INLINE_FUNCTION static int modify(MemberType &member, ordinal_type m, const ViewTypeP &P) {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename ViewTypeP::execution_space>;

    int r_val = 0;
    if constexpr(runOnHost) {
      r_val = modify(m, P);
    } else {
      TACHO_TEST_FOR_ABORT(true, ">> This function is only allowed in host space.");
    }
    return r_val;
  }
};

} // namespace Tacho

#endif
