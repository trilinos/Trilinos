KokkosBlas::nrm2w
#################

Defined in header: :code:`KokkosBlas1_nrm2w.hpp`

.. code:: c++

  template <class execution_space, class XView>
    requires Kokkos::is_execution_space_v<execution_space>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type
  nrm2w(const execution_space& space, const XView& x, const XView& w);

  template <class XView>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type
  nrm2w(const XView& x, const XView& w);

  template <class execution_space, class RV, class XView>
  void nrm2w(const execution_space& space, const RV& R, const XView& X, const XView& W);

  template <class RV, class XView>
    requires Kokkos::is_view_v<RV>
  void nrm2w(const RV& R, const XView& X, const XView& W);

Computes the square of the nrm2 of vector(s) `X` weighted by vector(s) `W` and store the result(s) in `R`, if provided, otherwise return it.

.. math::

   R(j) = \sqrt{\sum_i \left(\frac{||X(i,j)||}{||W(i, j)||}\right)^2}

1. accumulates the square of the values in ``X`` scaled by the values in ``W``, takes the square root of the result and fences the ``space`` instance
2. accumulates the square of the values in ``X`` scaled by the values in ``W``, takes the square root of the result and fences the default instance of ``typename XView::execution_space``
3. accumulates the square of the values in each column of ``X`` scaled by the values in ``W``, takes the square root of the result and store it into ``R``, fences the ``space`` instance
4. accumulates the square of the values in each column of ``X`` scaled by the values in ``W``, takes the square root of the result and store it into ``R``and fences the default instance of ``typename XView::execution_space``

The function will throw a runtime exception if ``X.extent(1) != R.extent(0)``

The result (returned or stored value) is undefined if ``X`` has no entries.

Parameters
==========

:space: execution space instance

:R: computed norm(s)

:X: input vector(s) for which we compute the norm

:W: input weight vector(s) to scale the values of `X`

Type Requirements
=================

- `execution_space` must be a Kokkos `execution space <https://kokkos.org/kokkos-core-wiki/API/core/execution_spaces.html>`_

- `XView` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ of rank 1 or 2 that satisfies

  - ``Kokkos::SpaceAccessibility<execution_space, typename XView::memory_space>::accessible``

- `RV` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ that satisfies

  - ``RV::rank == XView::rank - 1``
  - ``!std::is_const_v<typename RV::value_type>``
  - ``std::is_same_v<typename RV::value_type, typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type>``
  - ``RV::memory_space == Kokkos::HostSpace``

Example
=======

.. literalinclude:: ../../../../example/docs/blas/KokkosBlas1_docs_nrm2w.cpp
  :language: c++
  :linenos:
  :lines: 4-

output:

.. code::

   X_nrm: 15 Expected: 15
