KokkosBlas::nrm2
################

Defined in header: :code:`KokkosBlas1_nrm2.hpp`

.. code:: c++

  template <class execution_space, class XView>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename  XView::non_const_value_type>::mag_type
  nrm2(const execution_space& space, const XView& X);

  template<class XView>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename VectorX::non_const_value_type>::mag_type
  nrm2 (const XView& X);

  template <class execution_space, class RV, class XView>
  void nrm2(const execution_space& space, const RV& R, const XView& X);

  template <class RV, class XView>
  void nrm2(const RV& R, const XView& X);

Computes the norm 2 of the vector(s) stored column wise in X.

1. accumulates the square of the values in ``X``, takes the square root of the result and fences the ``space`` instance
2. accumulates the square of the values in ``X``, takes the square root of the result and fences the default instance of ``typename XView::execution_space``
3. accumulates the square of the values in each column of ``X`` into ``R``, takes the square root of each value in ``R`` and fences the ``space`` instance
4. accumulates the square of the values in each column of ``X`` into ``R``, takes the square root of each value in ``R`` and fences the default instance of ``typename XView::execution_space``

The function will throw a runtime exception if ``X.extent(1) != R.extent(0)``

The result (returned or stored value) is undefined if ``X`` has no entries.

.. math::

   R(j) = \sqrt{\sum_i X(i,j)^2}

Parameters
==========

:space: execution space instance

:X: vector(s) to compute the norm2

:R: computed norm(s)

Type Requirements
=================

- `execution_space` must be a Kokkos `execution space <https://kokkos.org/kokkos-core-wiki/API/core/execution_spaces.html>`_

- `XView` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ of rank 1 or 2 that satisfies

  - ``Kokkos::SpaceAccessibility<execution_space, typename XView::memory_space>::accessible``

- `RV` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ that satisfies

  - ``RV::rank == XView::rank - 1``
  - ``!std::is_const_v<typename RV::value_type>``
  - ``std::is_same_v<typename RV::value_type, typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type>``

Return Value
============


Example
=======

.. literalinclude:: ../../../../example/wiki/blas/KokkosBlas1_wiki_nrm2.cpp
  :language: c++

output:

.. code::

   X_nrm: 30 Expected: 30
