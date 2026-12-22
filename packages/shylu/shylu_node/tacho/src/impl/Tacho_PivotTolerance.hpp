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
#ifndef __TACHO_PIVOT_TOLERANCE_HPP__
#define __TACHO_PIVOT_TOLERANCE_HPP__

/// \file  Tacho_PivotTolerance.hpp
/// \brief Pivot tolerance support for LAPACK-based Cholesky and LU: host retry and device-path kernels.

#include <type_traits>

#include "Kokkos_Core.hpp"
#include "Tacho_Lapack_Team.hpp"

namespace Tacho {

/// Host LAPACK factorization with a pivot tolerance: run LAPACK first and rerun the team kernel
/// (which perturbs tiny pivots) only if LAPACK fails or produces a pivot below the tolerance.
/// The caller owns the backup workspace W (at least the block size). Without a large enough W
/// the team kernel is run directly, which is always correct. LAPACK is called by one thread,
/// so the team must have size 1.
namespace PivotTolerance {

/// Upper Cholesky. vendor_potrf(info) factors A in place with plain LAPACK. Accepted iff
/// info == 0 and every pivot U_pp^2 (the pre-sqrt pivot after elimination) >= tol; otherwise
/// the upper triangle is restored and LapackTeam::potrf(tol) is run. W holds m*m entries.
template <typename T, typename MemberType, typename VendorPotrf>
inline int potrf_upper_with_retry(const MemberType &member, const double tol, const int m, T *A, const int lda,
                                  T *W, const size_t nW, VendorPotrf &&vendor_potrf) {
  int info = 0;
  if (m <= 0)
    return info;
  if (W == nullptr || nW < size_t(m) * m) {
    LapackTeam<T>::potrf(member, tol, 'U', m, A, lda, &info);
    return info;
  }
  TACHO_TEST_FOR_ABORT(member.team_size() != 1, "host pivot retry requires a team size of 1");

  for (int j = 0; j < m; ++j)
    for (int i = 0; i <= j; ++i)
      W[i + size_t(j) * m] = A[i + size_t(j) * lda];

  vendor_potrf(&info);
  bool accept = (info == 0);
  for (int p = 0; accept && p < m; ++p) {
    const auto u = ArithTraits<T>::real(A[p + size_t(p) * lda]);
    accept = (u > 0 && u * u >= tol); // false for NaN, and for a_kk <= 0 whose info was lost
  }
  if (accept)
    return info;

  for (int j = 0; j < m; ++j)
    for (int i = 0; i <= j; ++i)
      A[i + size_t(j) * lda] = W[i + size_t(j) * m];
  LapackTeam<T>::potrf(member, tol, 'U', m, A, lda, &info);
  return info;
}

/// LU with partial pivoting. vendor_getrf(info) factors A in place and fills ipiv with plain
/// LAPACK. Accepted iff info == 0 and every |U_pp| >= tol; otherwise A is restored and
/// LapackTeam::getrf(tol) is run (it rewrites ipiv, so the pivots are not saved). W holds m*n entries.
template <typename T, typename MemberType, typename VendorGetrf>
inline int getrf_with_retry(const MemberType &member, const double tol, const int m, const int n, T *A, const int lda,
                            int *ipiv, T *W, const size_t nW, VendorGetrf &&vendor_getrf) {
  int info = 0;
  if (m <= 0 || n <= 0)
    return info;
  if (W == nullptr || nW < size_t(m) * n) {
    LapackTeam<T>::getrf(member, tol, m, n, A, lda, ipiv, &info);
    return info;
  }
  TACHO_TEST_FOR_ABORT(member.team_size() != 1, "host pivot retry requires a team size of 1");

  for (int j = 0; j < n; ++j)
    for (int i = 0; i < m; ++i)
      W[i + size_t(j) * m] = A[i + size_t(j) * lda];

  vendor_getrf(&info);
  const int k = m < n ? m : n;
  bool accept = (info == 0);
  for (int p = 0; accept && p < k; ++p)
    accept = (ArithTraits<T>::abs(A[p + size_t(p) * lda]) >= tol); // false for NaN
  if (accept)
    return info;

  for (int j = 0; j < n; ++j)
    for (int i = 0; i < m; ++i)
      A[i + size_t(j) * lda] = W[i + size_t(j) * m];
  LapackTeam<T>::getrf(member, tol, m, n, A, lda, ipiv, &info);
  return info;
}

/// Device-path support for the pivot tolerance. The vendor factorization of each device-path
/// diagonal block writes its info to a per-supernode slot; these kernels turn the slot into a
/// retry flag and run the team kernel on flagged blocks.

/// Writes a factorization status into a slot in memory_space (a plain store on host).
template <typename MemorySpace> inline void store_status(int *slot, const int status) {
  if constexpr (std::is_same<MemorySpace, Kokkos::HostSpace>::value) {
    *slot = status;
  } else {
    Kokkos::View<int, MemorySpace, Kokkos::MemoryUnmanaged> v(slot);
    Kokkos::deep_copy(v, status);
  }
}

/// For backends that return the factorization result: with an info slot, pass a failure on through it
/// (slots start at zero) and return 0; without one, return the result.
template <typename MemorySpace> inline int report_info(const int r_val, int *info) {
  if (info == nullptr)
    return r_val;
  if (r_val != 0)
    store_status<MemorySpace>(info, r_val);
  return 0;
}

/// slot != 0 iff the vendor info was nonzero or a Cholesky pivot U_pp^2 < tol (same rule as
/// potrf_upper_with_retry). Launch over p = 0..m-1 after the vendor call, on its stream.
template <typename T> struct CholPivotCheck {
  const T *a;
  int lda;
  double tol;
  int *slot;
  KOKKOS_INLINE_FUNCTION void operator()(const int p) const {
    const auto u = ArithTraits<T>::real(a[p + size_t(p) * lda]);
    if (!(u > 0 && u * u >= tol)) // true for NaN
      Kokkos::atomic_max(slot, 1);
  }
};

/// Same for LU: |U_pp| < tol. Launch over p = 0..min(m,n)-1.
template <typename T> struct LuPivotCheck {
  const T *a;
  int lda;
  double tol;
  int *slot;
  KOKKOS_INLINE_FUNCTION void operator()(const int p) const {
    if (!(ArithTraits<T>::abs(a[p + size_t(p) * lda]) >= tol))
      Kokkos::atomic_max(slot, 1);
  }
};

/// Team kernel retry of one (restored) block; the thread that holds the failing info adds one to *rval.
template <typename T> struct PotrfTolTeam {
  T *a;
  int m;
  int lda;
  double tol;
  int *rval;
  template <typename MemberType> KOKKOS_INLINE_FUNCTION void operator()(const MemberType &member) const {
    int info = 0;
    LapackTeam<T>::potrf(member, tol, 'U', m, a, lda, &info);
    if (info != 0)
      Kokkos::atomic_add(rval, 1);
  }
};

template <typename T> struct GetrfTolTeam {
  T *a;
  int m;
  int n;
  int lda;
  int *ipiv;
  double tol;
  int *rval;
  template <typename MemberType> KOKKOS_INLINE_FUNCTION void operator()(const MemberType &member) const {
    int info = 0;
    LapackTeam<T>::getrf(member, tol, m, n, a, lda, ipiv, &info);
    if (info != 0)
      Kokkos::atomic_add(rval, 1);
  }
};

/// Counts nonzero slots (a reduction over all device-path info slots).
template <typename ViewType> struct NonzeroCount {
  ViewType slots;
  KOKKOS_INLINE_FUNCTION void operator()(const int i, int &count) const { count += (slots(i) != 0); }
};

} // namespace PivotTolerance

} // namespace Tacho

#endif
