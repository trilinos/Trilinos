KokkosBatched::Sypmv
####################

Defined in header: :code:`KokkosBatched_Sypmv.hpp`

.. code:: c++

    template <typename ArgUplo, bool Conj>
    struct SerialSypmv {
      template <typename ScalarType, typename APViewType, typename XViewType, typename YViewType>
      KOKKOS_INLINE_FUNCTION static int invoke(const ScalarType alpha, const APViewType &ap, const XViewType &x,
                                               const ScalarType beta, const YViewType &y);
    };

    template <typename MemberType, typename ArgUplo, bool Conj>
    struct TeamSypmv {
      template <typename ScalarType, typename APViewType, typename XViewType, typename YViewType>
      KOKKOS_INLINE_FUNCTION static int invoke(const MemberType &member, const ScalarType alpha, const APViewType &ap,
                                               const XViewType &x, const ScalarType beta, const YViewType &y);
    };

    template <typename MemberType, typename ArgUplo, typename ArgTrans>
    struct TeamVectorSypmv {
      template <typename ScalarType, typename APViewType, typename XViewType, typename YViewType>
      KOKKOS_INLINE_FUNCTION static int invoke(const MemberType &member, const ScalarType alpha, const APViewType &ap,
                                               const XViewType &x, const ScalarType beta, const YViewType &y);
    };

Performs one of the symmetric or hermitian matrix-vector multiplication, where :math:`\alpha` and :math:`\beta` are scalars, :math:`x` and :math:`y` are n element vectors and
:math:`A` is an n by n symmetric or hermitian matrix, supplied in packed form.

.. math::

   \begin{align}
   y &= \alpha A * x + \beta y
   \end{align}

1. If ``Conj == false``, this operation is equivalent to the BLAS routine `SSPMV <https://www.netlib.org/blas/sspmv.f>`_ (`CSPMV <https://www.netlib.org/blas/cspmv.f>`_) or `DSPMV <https://www.netlib.org/blas/dspmv.f>`_ (`ZSPMV <https://www.netlib.org/blas/zspmv.f>`_) for single or double precision for real (complex) symmetric matrix.

2. If ``Conj == true``, this operation is equivalent to the BLAS routine `CHPMV <https://www.netlib.org/blas/chpmv.f>`_ or `ZHPMV <https://www.netlib.org/blas/zhpmv.f>`_ for single or double precision for complex hermitian matrix.

.. note::

   Only the upper or lower triangular part of A is referenced.
   Then, we compute :math:`y:= \alpha * A * x + beta * y`` as if A were symmetric.

Parameters
==========

:alpha: Scaling factor
:ap: This supplies the entries of an :math:`n \times n` symmetric or Hermitian matrix :math:`A` in packed format as a length :math:`n*(n+1)/2` vector. `ap` contains only the upper or lower triangular entries of :math:`A` in column-major order, depending on whether ``ArgUplo == KokkosBatched::Uplo::Upper`` or ``ArgUplo == KokkosBatched::Uplo::Lower``.
:x: :math:`x` is a length n vector.
:beta: Scaling factor
:y: :math:`y` is a length n vector. Before entry, y must contain the vector y. On exit, y is overwritten by the result :math:`\alpha A * x + \beta Y`

Type Requirements
-----------------

- ``MemberType`` must be a Kokkos team member handle (only for ``TeamSymv`` and ``TeamVectorSymv``)
- ``ArgUplo`` must be one of the following:
   - ``KokkosBatched::Uplo::Upper`` to reference the upper triangular part of :math:`A`
   - ``KokkosBatched::Uplo::Lower`` to reference the lower triangular part of :math:`A`
- ``Conj`` must be a boolean indicating whether to perform the operation with the conjugate transpose of :math:`A` (for hermitian matrices) or not (for symmetric matrices)
- ``ScalarType`` must be a built-in floating point type (``float``, ``double``, ``Kokkos::complex<float>``, ``Kokkos::complex<double>``)
- ``APViewType`` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ of rank 1 containing a matrix :math:`A` in packed format
- ``XViewType`` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ of rank 1 containing a vector :math:`X`
- ``YViewType`` must be a Kokkos `View <https://kokkos.org/kokkos-core-wiki/API/core/view/view.html>`_ of rank 1 containing a vector :math:`Y` that satisfies ``!std::is_const_v<typename YViewType::value_type>``

Example
=======

.. literalinclude:: ../../../../../example/batched_solve/serial_sypmv.cpp
  :language: c++
  :linenos:
  :lines: 4-

output:

.. code::

   sypmv works correctly!
