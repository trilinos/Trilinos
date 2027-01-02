// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project
#ifndef KOKKOSBLAS3_GEMV_HPP_
#define KOKKOSBLAS3_GEMV_HPP_

/// \file KokkosBlas3_gemm.hpp

#include <KokkosBlas3_gemm_spec.hpp>
#include <KokkosBlas2_gemv.hpp>
#include <KokkosBlas1_scal.hpp>
#include <KokkosKernels_helpers.hpp>
#include <KokkosKernels_Error.hpp>
#include <sstream>
#include <type_traits>

namespace KokkosBlas {

namespace Impl {
// Special codepath for when B/C have 1 column: use GEMV (matrix-vector)
// instead. GEMV performs better than tiled GEMM in this case.
//
// Returns true if the criteria are met and GEMV was run, false otherwise.
//
// This case must be intercepted here rather than impl in order to call TPL
// GEMV instead of TPL GEMM. This codepath was measured to be profitable with
// cuBLAS.
template <class execution_space, class AViewType, class BViewType, class CViewType>
bool gemv_based_gemm(
    const execution_space& space, const char transA[], const char transB[], typename AViewType::const_value_type& alpha,
    const AViewType& A, const BViewType& B, typename CViewType::const_value_type& beta, const CViewType& C,
    typename std::enable_if<!std::is_same_v<typename BViewType::array_layout, Kokkos::LayoutStride> &&
                            !std::is_same_v<typename CViewType::array_layout, Kokkos::LayoutStride>>::type* = nullptr) {
  // B and C must also be contiguous (stride(0) == 1). This is always true for
  // LayoutLeft, but a LayoutRight view with one column may be padded so that
  // consecutive rows are more than 1 element apart (issue #3442). In that case,
  // fall through to regular GEMM, which handles arbitrary strides.
  if (toupper(transA[0]) == 'N' && toupper(transB[0]) == 'N' && B.extent(1) == size_t(1) && B.stride(0) == size_t(1) &&
      C.stride(0) == size_t(1)) {
    // since B/C both have a single column, are not LayoutStride and are
    // contiguous, can create a raw contiguous rank-1 vector from them rather
    // than using subview.
    Kokkos::View<typename BViewType::value_type*, typename BViewType::array_layout, execution_space,
                 Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        Bvec(B.data(), B.extent(0));
    Kokkos::View<typename CViewType::value_type*, typename CViewType::array_layout, execution_space,
                 Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        Cvec(C.data(), C.extent(0));
    KokkosBlas::gemv(space, "N", alpha, A, Bvec, beta, Cvec);
    return true;
  }
  return false;
}

// Don't attempt to call GEMV with LayoutStride vectors.
// GEMV is not ETI'd for this case, so there would be undefined symbol errors in
// tests.
template <class AViewType, class BViewType, class CViewType>
bool gemv_based_gemm(
    const typename CViewType::execution_space& /*space*/, const char /*transA*/[], const char /*transB*/[],
    typename AViewType::const_value_type& /*alpha*/, const AViewType& /*A*/, const BViewType& /*B*/,
    typename CViewType::const_value_type& /*beta*/, const CViewType& /*C*/,
    typename std::enable_if<std::is_same_v<typename BViewType::array_layout, Kokkos::LayoutStride> ||
                            std::is_same_v<typename CViewType::array_layout, Kokkos::LayoutStride>>::type* = nullptr) {
  return false;
}
}  // namespace Impl

/// \brief Dense matrix-matrix multiply: C = beta*C + alpha*op(A)*op(B).
///
/// \tparam AViewType Input matrix, as a 2-D Kokkos::View
/// \tparam BViewType Input matrix, as a 2-D Kokkos::View
/// \tparam CViewType Output matrix, as a nonconst 2-D Kokkos::View
///
/// \param space [in] an execution space instance
/// \param transA [in] "N" for non-transpose, "T" for transpose, "C"
///   for conjugate transpose.  All characters after the first are
///   ignored.  This works just like the BLAS routines.
/// \param transB [in] "N" for non-transpose, "T" for transpose, "C"
///   for conjugate transpose.  All characters after the first are
///   ignored.  This works just like the BLAS routines.
/// \param alpha [in] Input coefficient of A*x
/// \param A [in] Input matrix, as a 2-D Kokkos::View
/// \param B [in] Input matrix, as a 2-D Kokkos::View
/// \param beta [in] Input coefficient of C
/// \param C [in/out] Output vector, as a nonconst 2-D Kokkos::View
template <class execution_space, class AViewType, class BViewType, class CViewType>
void gemm(const execution_space& space, const char transA[], const char transB[],
          typename AViewType::const_value_type& alpha, const AViewType& A, const BViewType& B,
          typename CViewType::const_value_type& beta, const CViewType& C) {
  static_assert(Kokkos::is_execution_space_v<execution_space>,
                "KokkosBlas::gemm: execution_space must be a valid Kokkos "
                "execution space");
  static_assert(Kokkos::is_view_v<AViewType>, "KokkosBlas::gemm: AViewType must be a Kokkos::View.");
  static_assert(Kokkos::is_view_v<BViewType>, "KokkosBlas::gemm: BViewType must be a Kokkos::View.");
  static_assert(Kokkos::is_view_v<CViewType>, "KokkosBlas::gemm: CViewType must be a Kokkos::View.");
  static_assert(static_cast<int>(AViewType::rank()) == 2, "KokkosBlas::gemm: AViewType must have rank 2.");
  static_assert(static_cast<int>(BViewType::rank()) == 2, "KokkosBlas::gemm: BViewType must have rank 2.");
  static_assert(static_cast<int>(CViewType::rank()) == 2, "KokkosBlas::gemm: CViewType must have rank 2.");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename AViewType::memory_space>::accessible,
                "KokkosBlas::gemm: AViewType must be accessible from execution_space");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename BViewType::memory_space>::accessible,
                "KokkosBlas::gemm: BViewType must be accessible from execution_space");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename CViewType::memory_space>::accessible,
                "KokkosBlas::gemm: CViewType must be accessible from execution_space");

#ifndef NDEBUG
  // Check validity of transpose argument
  bool valid_transA = (transA[0] == 'N') || (transA[0] == 'n') || (transA[0] == 'T') || (transA[0] == 't') ||
                      (transA[0] == 'C') || (transA[0] == 'c');
  bool valid_transB = (transB[0] == 'N') || (transB[0] == 'n') || (transB[0] == 'T') || (transB[0] == 't') ||
                      (transB[0] == 'C') || (transB[0] == 'c');
  if (!(valid_transA && valid_transB)) {
    std::ostringstream os;
    os << "KokkosBlas::gemm: transA[0] = '" << transA[0] << " transB[0] = '" << transB[0] << "'. "
       << "Valid values include 'N' or 'n' (No transpose), 'T' or 't' "
          "(Transpose), "
          "and 'C' or 'c' (Conjugate transpose).";
    KokkosKernels::Impl::throw_runtime_exception(os.str());
  }

  // Check compatibility of dimensions at run time.
  bool A_t   = !(transA[0] == 'N' || transA[0] == 'n');
  bool B_t   = !(transB[0] == 'N' || transB[0] == 'n');
  int64_t A0 = A.extent(0);
  int64_t A1 = A.extent(1);
  // B0 is a `#define`'d constant in
  // certain MacOSX SDKs in termios.h:291
  int64_t B_0 = B.extent(0);
  int64_t B1  = B.extent(1);
  int64_t C0  = C.extent(0);
  int64_t C1  = C.extent(1);

  if (((A_t ? A1 : A0) != C0) || ((B_t ? B_0 : B1) != C1) || ((A_t ? A0 : A1) != (B_t ? B1 : B_0))) {
    std::ostringstream os;
    os << "KokkosBlas::gemm: Dimensions of A, B, and C do not match: "
       << "transA: " << transA[0] << " transB: " << transB[0] << " A: " << A.extent(0) << " x " << A.extent(1)
       << " B: " << B.extent(0) << " x " << B.extent(1) << " C: " << C.extent(0) << " x " << C.extent(1);
    KokkosKernels::Impl::throw_runtime_exception(os.str());
  }
#endif  // NDEBUG

  // Return if C matrix is degenerated
  if ((C.extent(0) == 0) || (C.extent(1) == 0)) {
    return;
  }

  // Simply scale C if A matrix is degenerated or alpha == 0
  if (A.extent(1) == 0 || alpha == KokkosKernels::ArithTraits<typename AViewType::non_const_value_type>::zero()) {
    scal(space, C, beta, C);
    return;
  }

  // Check if gemv code path is allowed and profitable, and if so run it.
  if (Impl::gemv_based_gemm(space, transA, transB, alpha, A, B, beta, C)) return;

  // Minimize the number of Impl::GEMM instantiations, by
  // standardizing on particular View specializations for its template
  // parameters.
  using AVT = Kokkos::View<typename AViewType::const_value_type**, typename AViewType::array_layout, execution_space,
                           Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  using BVT = Kokkos::View<typename BViewType::const_value_type**, typename BViewType::array_layout, execution_space,
                           Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  using CVT = Kokkos::View<typename CViewType::non_const_value_type**, typename CViewType::array_layout,
                           execution_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  using impl_type = Impl::GEMM<execution_space, AVT, BVT, CVT>;
  AVT A_internal  = KokkosKernels::Impl::unificationCast<AVT>(A);
  BVT B_internal  = KokkosKernels::Impl::unificationCast<BVT>(B);
  CVT C_internal  = KokkosKernels::Impl::unificationCast<CVT>(C);
  impl_type::gemm(space, transA, transB, alpha, A_internal, B_internal, beta, C_internal);
}

/// \brief Dense matrix-matrix multiply: C = beta*C + alpha*op(A)*op(B).
///
/// \tparam AViewType Input matrix, as a 2-D Kokkos::View
/// \tparam BViewType Input matrix, as a 2-D Kokkos::View
/// \tparam CViewType Output matrix, as a nonconst 2-D Kokkos::View
///
/// \param transA [in] "N" for non-transpose, "T" for transpose, "C"
///   for conjugate transpose.  All characters after the first are
///   ignored.  This works just like the BLAS routines.
/// \param transB [in] "N" for non-transpose, "T" for transpose, "C"
///   for conjugate transpose.  All characters after the first are
///   ignored.  This works just like the BLAS routines.
/// \param alpha [in] Input coefficient of A*x
/// \param A [in] Input matrix, as a 2-D Kokkos::View
/// \param B [in] Input matrix, as a 2-D Kokkos::View
/// \param beta [in] Input coefficient of C
/// \param C [in/out] Output vector, as a nonconst 2-D Kokkos::View
template <class AViewType, class BViewType, class CViewType>
void gemm(const char transA[], const char transB[], typename AViewType::const_value_type& alpha, const AViewType& A,
          const BViewType& B, typename CViewType::const_value_type& beta, const CViewType& C) {
  gemm(typename CViewType::execution_space{}, transA, transB, alpha, A, B, beta, C);
}

}  // namespace KokkosBlas

#endif  // KOKKOS_BLAS3_MV_HPP_
