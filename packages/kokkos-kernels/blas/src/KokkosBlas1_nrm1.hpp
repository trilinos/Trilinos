// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#ifndef KOKKOSBLAS1_NRM1_HPP_
#define KOKKOSBLAS1_NRM1_HPP_

#include <KokkosBlas1_nrm1_spec.hpp>
#include <KokkosKernels_helpers.hpp>
#include <KokkosKernels_Error.hpp>

namespace KokkosBlas {

/// \brief Return the nrm1 of the vector x.
///
/// \tparam ExecSpace a Kokkos execution space where the kernel will run.
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param space [in] the execution space instance, possibly containing a
/// stream/queue where the kernel will be executed.
/// \param x [in] Input 1-D View.
///
/// \return The nrm1 product result; a single value.
template <class ExecSpace, class XView>
  requires Kokkos::is_execution_space_v<ExecSpace>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrm1(
    const ExecSpace& space, const XView& x) {
  static_assert(Kokkos::is_execution_space_v<ExecSpace>,
                "KokkosBlas::nrm1: ExecSpace must be a Kokkos::execution_space.");
  static_assert(Kokkos::is_view_v<XView>, "KokkosBlas::nrm1: XView must be a Kokkos::View.");
  static_assert(Kokkos::SpaceAccessibility<ExecSpace, typename XView::memory_space>::accessible,
                "KokkosBlas::nrm1: XView must be accessible from ExecSpace");
  static_assert(XView::rank == 1,
                "KokkosBlas::nrm1: "
                "Both Vector inputs must have rank 1.");
  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;

  using XView_Internal = Kokkos::View<typename XView::const_value_type*,
                                      typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout, ExecSpace,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  using RView_Internal = Kokkos::View<mag_type, KokkosKernels::default_layout, Kokkos::HostSpace,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  mag_type result;
  RView_Internal R = RView_Internal(&result);
  XView_Internal X = KokkosKernels::Impl::unificationCast<XView_Internal>(x);

  Impl::Nrm1<ExecSpace, RView_Internal, XView_Internal>::nrm1(space, R, X);
  space.fence();
  return result;
}

/// \brief Return the nrm1 of the vector x.
///
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param x [in] Input 1-D View.
///
/// \return The nrm1 product result; a single value.
template <class XView>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrm1(
    const XView& x) {
  return nrm1(typename XView::execution_space{}, x);
}

/// \brief R(j) = nrm1(X(i,j))
///
/// Replace each entry in R with the nrm1olute value (magnitude) of the
/// corresponding entry in X.
/// This function is non-blocking and thread-safe
///
/// \tparam ExecSpace a Kokkos execution space where the kernel will run.
/// \tparam RView rank-0 or rank-1 Kokkos::View specialization.
/// \tparam XView rank-1 or rank-2 Kokkos::View specialization.  It must have
///   the same rank as RView, and its entries must be assignable to
///   those of RView.
///
/// \param space [in] the execution space instance, possibly containing a
/// stream/queue where the kernel will be executed.
/// \param R [out] Output 1-D View containing the result
/// \param X [in] Input 1-D View.
template <class ExecSpace, class RView, class XView>
void nrm1(const ExecSpace& space, const RView& R, const XView& X) {
  static_assert(Kokkos::is_view_v<RView>,
                "KokkosBlas::nrm1: "
                "R is not a Kokkos::View.");
  static_assert(Kokkos::is_view_v<XView>,
                "KokkosBlas::nrm1: "
                "X is not a Kokkos::View.");
  static_assert(!std::is_const_v<typename RView::value_type>,
                "KokkosBlas::nrm1: R is const.  "
                "It must be nonconst, because it is an output argument "
                "(we have to be able to write to its entries).");
  static_assert(((RView::rank == 0) && (XView::rank == 1)) || ((RView::rank == 1) && (XView::rank == 2)),
                "KokkosBlas::nrm1: "
                "RView and XView must either have rank 0 and 1 or rank 1 and 2.");
  static_assert(Kokkos::SpaceAccessibility<ExecSpace, typename XView::memory_space>::accessible,
                "KokkosBlas::nrm1: ExecSpace cannot access data in XView");

  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;
  static_assert(std::is_same_v<typename RView::value_type, mag_type>,
                "KokkosBlas::nrm1: R must have the magnitude type of"
                "the xvectors value_type it is an output argument "
                "(we have to be able to write to its entries).");

  // Check compatibility of dimensions at run time.
  if constexpr ((RView::rank == 1) && (XView::rank == 2)) {
    if (X.extent(1) != R.extent(0)) {
      std::ostringstream os;
      os << "KokkosBlas::nrm1 (MV): Dimensions of R and X do not match: "
         << "R: " << R.extent(0) << ", X: " << X.extent(0) << " x " << X.extent(1);
      KokkosKernels::Impl::throw_runtime_exception(os.str());
    }
  }

  using UnifiedXLayout = typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout;
  using UnifiedRViewLayout =
      typename KokkosKernels::Impl::GetUnifiedLayoutPreferring<RView, UnifiedXLayout>::array_layout;
  using UnifiedRViewDevice =
      std::conditional_t<Kokkos::SpaceAccessibility<Kokkos::HostSpace, typename RView::memory_space>::assignable,
                         Kokkos::HostSpace, ExecSpace>;

  // Create unmanaged versions of the input Views.  RView and XView may be
  // rank 1 or rank 2.
  using RView_Internal = Kokkos::View<typename RView::non_const_data_type, UnifiedRViewLayout, UnifiedRViewDevice,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;
  using XView_Internal = Kokkos::View<typename XView::const_data_type, UnifiedXLayout, ExecSpace,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged> >;

  RView_Internal R_internal = KokkosKernels::Impl::unificationCast<RView_Internal>(R);
  XView_Internal X_internal = KokkosKernels::Impl::unificationCast<XView_Internal>(X);

  Impl::Nrm1<ExecSpace, RView_Internal, XView_Internal>::nrm1(space, R_internal, X_internal);
}

/// \brief R(j) = nrm1(X(i,j))
///
/// Replace each entry in R with the nrm1olute value (magnitude) of the
/// corresponding entry in X.
/// This function is non-blocking and thread-safe. The kernel is executed in the
/// default stream/queue associated with the execution space of XView.
///
/// \tparam RView 1-D or 2-D Kokkos::View specialization.
/// \tparam XView 1-D or 2-D Kokkos::View specialization.  It must have
///   the same rank as RView, and its entries must be assignable to
///   those of RView.
///
/// \param R [out] Output 1-D View containing the result
/// \param X [in] Input 1-D View.
template <class RView, class XView>
  requires Kokkos::is_view_v<RView>
void nrm1(const RView& R, const XView& X) {
  nrm1(typename XView::execution_space{}, R, X);
}

/// \brief Return the nrm1 of the vector x via asum (the actual blas name).
template <class XView>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type asum(
    const XView& x) {
  return nrm1(x);
}

}  // namespace KokkosBlas

#endif  // KOKKOSBLAS1_NRM1_HPP_
