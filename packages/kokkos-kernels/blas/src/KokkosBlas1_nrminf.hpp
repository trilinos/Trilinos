// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#ifndef KOKKOSBLAS1_NRMINF_HPP_
#define KOKKOSBLAS1_NRMINF_HPP_

#include <KokkosBlas1_nrminf_spec.hpp>
#include <KokkosKernels_helpers.hpp>
#include <KokkosKernels_Error.hpp>

namespace KokkosBlas {

/// \brief Return the nrminf of the vector x.
///
/// \tparam ExecSpace The execution space in which the kernel will run.
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param space [in] an execution space instance that can specify computing
///                   resources to be used, for instance a stream or queue.
/// \param x [in] Input 1-D View.
///
/// \return The nrminf product result; a single value.
template <class ExecSpace, class XView>
  requires Kokkos::is_execution_space_v<ExecSpace>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrminf(
    const ExecSpace& space, const XView& x) {
  static_assert(Kokkos::is_view_v<XView>, "KokkosBlas::nrminf: XView must be a Kokkos::View.");
  static_assert(XView::rank == 1,
                "KokkosBlas::nrminf: "
                "Both Vector inputs must have rank 1.");
  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;

  using XView_Internal = Kokkos::View<typename XView::const_value_type*,
                                      typename KokkosKernels::Impl::GetUnifiedLayout<XView>::array_layout, ExecSpace,
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

  using layout_t = typename XView_Internal::array_layout;

  using RView_Internal = Kokkos::View<mag_type, layout_t, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

  mag_type result;
  RView_Internal R = RView_Internal(&result, layout_t());
  XView_Internal X = x;

  Impl::NrmInf<ExecSpace, RView_Internal, XView_Internal>::nrminf(space, R, X);
  space.fence();
  return result;
}

/// \brief Return the nrminf of the vector x.
///
/// \tparam XView Type of the first vector x; a 1-D Kokkos::View.
///
/// \param x [in] Input 1-D View.
///
/// \return The nrminf product result; a single value.
template <class XView>
typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type nrminf(
    const XView& x) {
  return nrminf(typename XView::execution_space{}, x);
}

/// \brief R(j) = nrminf(X(i,j))
///
/// Replace each entry in R with the nrminfolute value (magnitude) of the
/// corresponding entry in X.
///
/// \tparam ExecSpace, the execution space in which the kernel will run.
/// \tparam RView rank-0 or rank-1 Kokkos::View specialization.
/// \tparam XView rank-1 or rank-2 Kokkos::View specialization.  It must have
///   the same rank as RView's rank + 1, and its entries must be assignable to
///   those of RView.
template <class ExecSpace, class RView, class XView>
void nrminf(const ExecSpace& space, const RView& R, const XView& X) {
  static_assert(Kokkos::is_execution_space_v<ExecSpace>,
                "KokkosBlas::nrminf: space is not an execution space instance");
  static_assert(Kokkos::is_view_v<RView>,
                "KokkosBlas::nrminf: "
                "R is not a Kokkos::View.");
  static_assert(Kokkos::is_view_v<XView>,
                "KokkosBlas::nrminf: "
                "X is not a Kokkos::View.");
  static_assert(Kokkos::SpaceAccessibility<ExecSpace, typename XView::memory_space>::accessible,
                "KokkosBlas::nrminf: X is not accessible from ExecSpace");
  static_assert(!std::is_const_v<typename RView::value_type>,
                "KokkosBlas::nrminf: R is const.  "
                "It must be nonconst, because it is an output argument "
                "(we have to be able to write to its entries).");
  static_assert(((RView::rank == 0) && (XView::rank == 1)) || ((RView::rank == 1) && (XView::rank == 2)),
                "KokkosBlas::nrminf: "
                "RView and XView must either have rank 0 and 1 or rank 1 and 2.");

  using mag_type =
      typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type;
  static_assert(std::is_same_v<typename RView::value_type, mag_type>,
                "KokkosBlas::nrminf: R must have the magnitude type of"
                "the xvectors value_type it is an output argument "
                "(we have to be able to write to its entries).");

  // Check compatibility of dimensions at run time.
  // Only run the check when ranks assumptions are fulfiled
  if constexpr ((RView::rank == 1) && (XView::rank == 2)) {
    if (X.extent(1) != R.extent(0)) {
      std::ostringstream os;
      os << "KokkosBlas::nrminf (MV): Dimensions of R and X do not match: "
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
                                      Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  using XView_Internal =
      Kokkos::View<typename XView::const_data_type, UnifiedXLayout, ExecSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

  RView_Internal R_internal = KokkosKernels::Impl::unificationCast<RView_Internal>(R);
  XView_Internal X_internal = KokkosKernels::Impl::unificationCast<XView_Internal>(X);

  Impl::NrmInf<ExecSpace, RView_Internal, XView_Internal>::nrminf(space, R_internal, X_internal);
}

/// \brief R(j) = nrminf(X(i,j))
///
/// Replace each entry in R with the nrminfolute value (magnitude) of the
/// corresponding entry in X.
///
/// \tparam RView rank-1 or rank-2 Kokkos::View specialization.
/// \tparam XView rank-1 or rank-2 Kokkos::View specialization.  It must have
///   the same rank as RView's rank + 1, and its entries must be assignable to
///   those of RView.
template <class RView, class XView>
  requires Kokkos::is_view_v<RView>
void nrminf(const RView& R, const XView& X) {
  nrminf(typename XView::execution_space{}, R, X);
}

}  // namespace KokkosBlas

#endif  // KOKKOSBLAS1_NRMINF_HPP_
