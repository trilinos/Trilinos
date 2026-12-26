// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#ifndef KOKKOSBLAS1_NRM2_SQUARED_HPP_
#define KOKKOSBLAS1_NRM2_SQUARED_HPP_

#include <KokkosBlas1_nrm2_spec.hpp>
#include <KokkosKernels_helpers.hpp>
#include <KokkosKernels_Error.hpp>

namespace KokkosBlas {

/// \brief Return the nrm2 of the vector x.
///
/// \tparam execution_space a Kokkos execution space where the kernel will run.
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param space [in] the execution space instance, possibly containing a
/// stream/queue where the kernel will be executed.
/// \param x [in] Input 1-D View.
///
/// \return The nrm2 product result; a single value.
template <class execution_space, class XView>
  requires Kokkos::is_execution_space_v<execution_space>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrm2_squared(
    const execution_space& space, const XView& x) {
  static_assert(Kokkos::is_execution_space_v<execution_space>,
                "KokkosBlas::nrm2_squared: execution_space must be a valid Kokkos execution space");
  static_assert(Kokkos::is_view_v<XView>, "KokkosBlas::nrm2_squared: XView must be a Kokkos::View.");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename XView::memory_space>::accessible,
                "KokkosBlas::nrm2_squared: XView must be accessible from execution_space");
  static_assert(XView::rank == 1, "KokkosBlas::nrm2_squared: Both Vector inputs must have rank 1.");

  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;

  using XView_Internal = Kokkos::View<typename XView::const_value_type*,
                                      typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout,
                                      execution_space, Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  using RView_Internal = Kokkos::View<mag_type, KokkosKernels::default_layout, Kokkos::HostSpace,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  mag_type result;
  RView_Internal R = RView_Internal(&result);
  XView_Internal X = x;

  Impl::Nrm2<execution_space, RView_Internal, XView_Internal>::nrm2(space, R, X, false);
  space.fence();
  return result;
}

/// \brief Return the nrm2 of the vector x.
///
/// The kernel is executed in thedefault stream/queue associated
/// with the execution space of XView.
///
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param x [in] Input 1-D View.
///
/// \return The nrm2 product result; a single value.
template <class XView>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrm2_squared(
    const XView& x) {
  return nrm2_squared(typename XView::execution_space{}, x);
}

/// \brief R(i,j) = nrm2(X(i,j))
///
/// Replace each entry in R with the nrm2olute value (magnitude) of the
/// corresponding entry in X.
/// This function is non-blocking and thread-safe
///
/// \tparam execution_space a Kokkos execution space where the kernel will run.
/// \tparam RMV 1-D or 2-D Kokkos::View specialization.
/// \tparam XView 1-D or 2-D Kokkos::View specialization.  It must have
///   the same rank as RMV, and its entries must be assignable to
///   those of RMV.
///
/// \param space [in] the execution space instance, possibly containing a
/// stream/queue where the kernel will be executed.
/// \param R [in] Output View (rank 0 or 1) that holds the result.
/// \param X [in] Input View (rank 1 or 2).
template <class execution_space, class RView, class XView>
void nrm2_squared(const execution_space& space, const RView& R, const XView& X) {
  static_assert(Kokkos::is_execution_space_v<execution_space>,
                "KokkosBlas::nrm2_squared: execution_space must be a valid Kokkos execution space");
  static_assert(Kokkos::is_view_v<RView>, "KokkosBlas::nrm2_squared: R is not a Kokkos::View.");
  static_assert(Kokkos::is_view_v<XView>, "KokkosBlas::nrm2_squared: X is not a Kokkos::View.");
  static_assert(Kokkos::SpaceAccessibility<execution_space, typename XView::memory_space>::accessible,
                "KokkosBlas::nrm2_squared: XView must be accessible from execution_space");
  static_assert(!std::is_const_v<typename RView::value_type>,
                "KokkosBlas::nrm2_squared: R is const.  "
                "It must be nonconst, because it is an output argument "
                "(we have to be able to write to its entries).");
  static_assert(((RView::rank == 0) && (XView::rank == 1)) || ((RView::rank == 1) && (XView::rank == 2)),
                "KokkosBlas::nrm2_squared: RView and XView must either have rank 0 and 1 or rank 1 and 2.");
  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;
  static_assert(std::is_same<typename RView::value_type, mag_type>::value,
                "KokkosBlas::nrm2: R must have the magnitude type of"
                "the xvectors value_type it is an output argument "
                "(we have to be able to write to its entries).");

  // Check compatibility of dimensions at run time.
  if constexpr ((RView::rank == 1) && (XView::rank == 2)) {
    if (X.extent(1) != R.extent(0)) {
      std::ostringstream os;
      os << "KokkosBlas::nrm2 (MV): Dimensions of R and X do not match: "
         << "R: " << R.extent(0) << ", X: " << X.extent(0) << " x " << X.extent(1);
      KokkosKernels::Impl::throw_runtime_exception(os.str());
    }
  }

  using UnifiedXLayout = typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout;
  using UnifiedRViewLayout =
      typename KokkosKernels::Impl::GetUnifiedLayoutPreferring<RView, UnifiedXLayout>::array_layout;
  using UnifiedRViewDevice =
      std::conditional_t<Kokkos::SpaceAccessibility<Kokkos::HostSpace, typename RView::memory_space>::assignable,
                         Kokkos::HostSpace, execution_space>;

  // Create unmanaged versions of the input Views.  RView and XView may be
  // rank 1 or rank 2.
  using RView_Internal = Kokkos::View<typename RView::non_const_data_type, UnifiedRViewLayout, UnifiedRViewDevice,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;
  using XView_Internal = Kokkos::View<typename XView::const_data_type, UnifiedXLayout, execution_space,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  RView_Internal R_internal = KokkosKernels::Impl::unificationCast<RView_Internal>(R);
  XView_Internal X_internal = KokkosKernels::Impl::unificationCast<XView_Internal>(X);

  Impl::Nrm2<execution_space, RView_Internal, XView_Internal>::nrm2(space, R_internal, X_internal, false);
}

/// \brief R(i,j) = nrm2(X(i,j))
///
/// Replace each entry in R with the nrm2olute value (magnitude) of the
/// corresponding entry in X.
/// This function is non-blocking and thread-safe.
/// The kernel is executed in the default stream/queue associated
/// with the execution space of XVM.
///
/// \tparam RMV 1-D or 2-D Kokkos::View specialization.
/// \tparam XView 1-D or 2-D Kokkos::View specialization.  It must have
///   the same rank as RMV, and its entries must be assignable to
///   those of RMV.
template <class RView, class XView>
  requires Kokkos::is_view_v<RView>
void nrm2_squared(const RView& R, const XView& X) {
  nrm2_squared(typename XView::execution_space{}, R, X);
}
}  // namespace KokkosBlas

#endif  // KOKKOSBLAS1_NRM2_HPP_
