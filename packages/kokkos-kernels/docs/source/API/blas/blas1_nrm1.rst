KokkosBlas::nrm1
################

Defined in header: :code:`KokkosBlas1_nrm1.hpp`

.. code:: c++

  template <class ExecSpace, class XView>
    requires Kokkos::is_execution_space_v<ExecSpace>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type
  nrm1(const ExecSpace& space, const XView& x);

  template <class XView>
  typename KokkosKernels::Details::InnerProductSpaceTraits<typename XView::non_const_value_type>::mag_type
  nrm1(const XView& x)

  template <class ExecSpace, class RView, class XView>
  void nrm1(const ExecSpace& space, const RView& R, const XView& X)

  template <class RView, class XView>
    requires Kokkos::is_view_v<RView>
  void nrm1(const RView& R, const XView& X);

Computes the norm 1 (sum of absolute values) of the X vector(s) and returns or stores the result in R. Also known as ``asum``.

1. accumulates the sum of absolute values of ``X`` and fences the ``space`` instance
2. accumulates the sum of absolute values of ``X`` and fences the default instance of ``typename XView::execution_space``
3. accumulates the sum of absolute values of each column of ``X``, stores it in the corresponding entry of ``R`` and fences the ``space`` instance
4. accumulates the sum of absolute values of each column of ``X``, stores it in the corresponding entry of ``R`` and fences the default instance of ``typename XView::execution_space``

The result (returned or stored value) is undefined if ``X`` has no entries.

Parameters
==========

:space: execution space instance

:X: vector(s) to compute the norm1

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

Example
=======

.. literalinclude:: ../../../../example/wiki/blas/KokkosBlas1_wiki_nrm1.cpp
  :language: c++

output:

.. code::

   X_nrm: 300 Expected: 300
