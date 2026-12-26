// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#ifndef KOKKOSBLAS1_NRM2W_SQUARED_HPP_
#define KOKKOSBLAS1_NRM2W_SQUARED_HPP_

#include <KokkosBlas1_nrm2w_spec.hpp>
#include <KokkosKernels_helpers.hpp>
#include <KokkosKernels_Error.hpp>

namespace KokkosBlas {

/// \brief Return the nrm2w of the vector x.
///
/// \tparam execution_space a Kokkos execution space where the computation
///         will be launched
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param space [in] an execution space instance that may specify
/// \param x [in] Input 1-D View.
/// \param w [in] Input weights (1-D View).
///
/// \return The nrm2w product result; a single value.
template <class execution_space, class XView>
  requires Kokkos::is_execution_space_v<execution_space>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrm2w_squared(
    const execution_space& space, const XView& x, const XView& w) {
  static_assert(Kokkos::is_execution_space_v<execution_space>,
                "KokkosBlas::nrm2w_squared: execution_space must be a valid Kokkos execution space.");
  static_assert(Kokkos::is_view_v<XView>, "KokkosBlas::nrm2w_squared: XView must be a Kokkos::View.");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename XView::memory_space>::accessible,
                "KokkosBlas::nrm2w_squared: XView must be accessible from execution_space.");
  static_assert(XView::rank == 1, "KokkosBlas::nrm2w_squared: Both Vector inputs must have rank 1.");

  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;

  using XView_Internal = Kokkos::View<typename XView::const_value_type*,
                                      typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout,
                                      execution_space, Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  using layout_t = typename XView_Internal::array_layout;

  using RVector_Internal =
      Kokkos::View<mag_type, layout_t, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  mag_type result;
  RVector_Internal R = RVector_Internal(&result, layout_t());
  XView_Internal X   = x;
  XView_Internal W   = w;

  Impl::Nrm2w<execution_space, RVector_Internal, XView_Internal>::nrm2w(space, R, X, W, false);
  space.fence();
  return result;
}

/// \brief Return the nrm2w of the vector x.
///
/// The kernel is executed in the default stream/queue associated
/// with the execution space of XView.
///
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param x [in] Input 1-D View.
/// \param w [in] Input weights (1-D View).
///
/// \return The nrm2w product result; a single value.
template <class XView>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrm2w_squared(
    const XView& x, const XView& w) {
  return nrm2w_squared(typename XView::execution_space(), x, w);
}

/// \brief R(i,j) = nrm2w(X(i,j))
///
/// Replace each entry in R with the nrm2wolute value (magnitude) of the
/// corresponding entry in X.
/// This function is non-blocking and thread-safe.
///
/// \tparam execution_space a Kokkos execution space where the kernel will run.
/// \tparam RMV 1-D or 2-D Kokkos::View specialization.
/// \tparam XView 1-D or 2-D Kokkos::View specialization.  It must have
///   the same rank as RMV, and its entries must be assignable to
///   those of RMV.
///
/// \param space [in] the execution space instance, possibly containing a
/// stream/queue where the kernel will be executed.
/// \param R [out] Output View containing results (rank 0 or 1).
/// \param X [in] Input View (rank 1 or 2).
/// \param W [in] Input View (rank 1 or 2).
template <class execution_space, class RV, class XView>
void nrm2w_squared(const execution_space& space, const RV& R, const XView& X, const XView& W) {
  static_assert(Kokkos::is_execution_space_v<execution_space>,
                "KokkosBlas::nrm2w_squared: execution_space must be a valid Kokkos execution space.");
  static_assert(Kokkos::is_view_v<RV>, "KokkosBlas::nrm2w_squared: R is not a Kokkos::View.");
  static_assert(Kokkos::is_view_v<XView>, "KokkosBlas::nrm2w_squared: X is not a Kokkos::View.");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename XView::memory_space>::accessible,
                "KokkosBlas::nrm2w_squared: XView must be accessible from execution_space.");
  static_assert(!std::is_const_v<typename RV::value_type>,
                "KokkosBlas::nrm2w_squared: R is const.  "
                "It must be nonconst, because it is an output argument "
                "(we have to be able to write to its entries).");
  static_assert(((RV::rank == 0) && (XView::rank == 1)) || ((RV::rank == 1) && (XView::rank == 2)),
                "KokkosBlas::nrm2w_squared: RV and XView must either have rank 0 and 1 or rank 1 and 2.");
  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;
  static_assert(std::is_same<typename RV::value_type, mag_type>::value,
                "KokkosBlas::nrm2w: R must have the magnitude type of"
                "the xvectors value_type it is an output argument "
                "(we have to be able to write to its entries).");

  // Check compatibility of dimensions at run time.
  if constexpr ((RV::rank == 1) && (XView::rank == 2)) {
    if (X.extent(1) != R.extent(0)) {
      std::ostringstream os;
      os << "KokkosBlas::nrm2w (MV): Dimensions of R and X do not match: "
         << "R: " << R.extent(0) << ", X: " << X.extent(0) << " x " << X.extent(1);
      KokkosKernels::Impl::throw_runtime_exception(os.str());
    }
  }

  using UnifiedXLayout  = typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout;
  using UnifiedRVLayout = typename KokkosKernels::Impl::GetUnifiedLayoutPreferring<RV, UnifiedXLayout>::array_layout;
  using UnifiedRVDevice =
      std::conditional_t<Kokkos::SpaceAccessibility<Kokkos::HostSpace, typename RV::memory_space>::assignable,
                         Kokkos::HostSpace, execution_space>;

  // Create unmanaged versions of the input Views.  RV and XView may be
  // rank 1 or rank 2.
  using RV_Internal    = Kokkos::View<typename RV::non_const_data_type, UnifiedRVLayout, UnifiedRVDevice,
                                   Kokkos::MemoryTraits<Kokkos::Unmanaged> >;
  using XView_Internal = Kokkos::View<typename XView::const_data_type, UnifiedXLayout, execution_space,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  RV_Internal R_internal    = KokkosKernels::Impl::unificationCast<RV_Internal>(R);
  XView_Internal X_internal = KokkosKernels::Impl::unificationCast<XView_Internal>(X);
  XView_Internal W_internal = KokkosKernels::Impl::unificationCast<XView_Internal>(W);

  Impl::Nrm2w<execution_space, RV_Internal, XView_Internal>::nrm2w(space, R_internal, X_internal, W_internal, false);
}

/// \brief R(i,j) = nrm2w(X(i,j))
///
/// Replace each entry in R with the nrm2wolute value (magnitude) of the
/// corresponding entry in X.
/// This function is non-blocking and thread-safe.
/// The kernel is executed in the default stream/queue associated
/// with the execution space of XView.
///
/// \tparam RMV 1-D or 2-D Kokkos::View specialization.
/// \tparam XView 1-D or 2-D Kokkos::View specialization.  It must have
///   the same rank as RMV, and its entries must be assignable to
///   those of RMV.
///
/// \param R [out] Output View containing results (rank 0 or 1).
/// \param X [in] Input View (rank 1 or 2).
/// \param W [in] Input View (rank 1 or 2).
template <class RV, class XView>
  requires Kokkos::is_view_v<RV>
void nrm2w_squared(const RV& R, const XView& X, const XView& W) {
  nrm2w_squared(typename XView::execution_space{}, R, X, W);
}
}  // namespace KokkosBlas

#endif  // KOKKOSBLAS1_NRM2W_HPP_
