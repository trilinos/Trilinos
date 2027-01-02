KokkosBlas::nrminf
##################

Defined in header: :code:`KokkosBlas1_nrminf.hpp`

.. code:: c++

  template <class ExecSpace, class XView>
    requires Kokkos::is_execution_space_v<ExecSpace>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type
  nrminf(const ExecSpace& space, const XView& x);

  template <class XView>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type
  nrminf(const XView& x);

  template <class ExecSpace, class RView, class XView>
  void nrminf(const ExecSpace& space, const RView& R, const XView& X);

  template <class RView, class XView>
    requires Kokkos::is_view_v<RViewiew>
  void nrminf(const RView& R, const XView& X);

Computes the norm inf (maximum absolute value) of the X vector(s) and returns or stores the result in R.

.. math::

   R(j) = \max_i (|X(i,j)|)

1. returns the largest magnitude in ``X`` and fences the ``space`` instance.
2. returns the largest magnitude in ``X`` and fences the default instance of ``typename XView::execution_space``.
3. returns the largest magnitude in each column of ``X``, stores it in the corresponding entry of ``R`` and fences the ``space`` instance.
4. returns the largest magnitude in each column of ``X``, stores it in the corresponding entry of ``R`` and fences the default instance of ``typename XView::execution_space``.

The result (returned or stored value) is undefined if ``X`` has no entries.

Note: For 3. and 4. the return view is expected to be templated on `Kokkos::HostSpace`, the function will fail with a segfault at runtime otherwise.

Parameters
==========

:space: execution space instance

:X: vector(s) to compute the norminf

:R: computed norm(s)

Type Requirements
=================

- `ExecSpace` must be a Kokkos `execution space <https://kokkos.org/kokkos-core-wiki/API/core/execution_spaces.html>`_

- `XView` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ of rank 1 or 2 that satisfies

  - ``Kokkos::SpaceAccessibility<ExecSpace, typename XView::memory_space>::accessible == true``

- `RView` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ that satisfies

  - ``RView::rank == XView::rank - 1``
  - ``!std::is_const_v<typename RView::value_type>``
  - ``std::is_same_v<typename RView::value_type, typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type>``
  - ``RView::memory_space == Kokkos::HostSpace``

Example
=======

.. literalinclude:: ../../../../example/docs/blas/KokkosBlas1_docs_nrminf.cpp
  :language: c++

output:

.. code::

   X_nrm: 50.011 Expected: 50.011
