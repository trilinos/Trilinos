// @HEADER
// *****************************************************************************
//                 Belos: Block Linear Solvers Package
//
// Copyright 2004-2016 NTESS and the Belos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER
//
#ifndef BELOS_DENSE_MATRIX_SOLVERS_HPP
#define BELOS_DENSE_MATRIX_SOLVERS_HPP


namespace Belos {

  //! \brief Compute spectral appoximation from a symmetric tri-diagonal matrix.
  template <class Scalar, class MagnitudeType>
  void ApproximateSpectrumTridiag(Teuchos::ArrayView<MagnitudeType> diag,
                                  Teuchos::ArrayView<MagnitudeType> offdiag,
                                  Teuchos::ArrayRCP<MagnitudeType>& lambdas) {
    /* Copied from az_cg.c: compute_condnum_tridiag_sym */
    /* diag ==      ScalarType vector of size N, containing the diagonal
       elements of A
       offdiag ==   ScalarType vector of size N-1, containing the offdiagonal
       elements of A. Note that A is supposed to be symmatric
     */
    int info = 0;
    const int N = diag.size ();
    Scalar scalar_dummy;
    std::vector<MagnitudeType> mag_dummy(4*N);
    char char_N = 'N';
    Teuchos::LAPACK<int,Scalar> lapack;

    lambdas.resize(N, 0.0);
    if( N > 2 ) {
      lapack.PTEQR (char_N, N, diag.getRawPtr (), offdiag.getRawPtr (),
                    &scalar_dummy, 1, &mag_dummy[0], &info);
      TEUCHOS_TEST_FOR_EXCEPTION
        (info < 0, std::logic_error, "Belos::PseudoBlockCGSolMgr::"
                                     "compute_condnum_tridiag_sym: LAPACK's _PTEQR failed with info = "
                                     << info << " < 0.  This suggests there might be a bug in the way Belos "
                                                "is calling LAPACK.  Please report this to the Belos developers.");
      for (int k = 0; k < N; k++) {
        lambdas[k] = diag[N - 1 - k];
      }
    }
  }

  //! \brief Compute spectral appoximation from Hessenberg matrix H.
  template <class Scalar, class DM>
  void ApproximateSpectrumHessenberg(const DM &H, Teuchos::ArrayRCP<std::complex<typename Teuchos::ScalarTraits<Scalar>::magnitudeType>> eigenEstimates, int N = -1) {
    using MagnitudeType = typename Teuchos::ScalarTraits<Scalar>::magnitudeType;
    using ComplexType = std::complex<MagnitudeType>;
    using DMT = DenseMatTraits<Scalar,DM>;

    if (N <= 0)
      N = std::min(DMT::GetNumRows(H), DMT::GetNumCols(H));

    TEUCHOS_ASSERT(N>0);
    TEUCHOS_ASSERT(N<=DMT::GetNumRows(H));

    eigenEstimates.resize(N);

    // Get the N x N submatrix of H
    auto H_copy = DMT::SubviewCopy(H, N, N);

    int info = 0;
    Teuchos::LAPACK<int,Scalar> lapack;

    if constexpr (!Teuchos::ScalarTraits<Scalar>::isComplex) {
      // Real and imaginary parts
      auto wr = DMT::Create(N, 1);
      auto wi = DMT::Create(N, 1);

      // Query required work space size
      auto work_query = DMT::Create(1, 1);
      lapack.HSEQR('E', 'N', N, 1, N, DMT::GetRawHostPtr(*H_copy), N, DMT::GetRawHostPtr(*wr), DMT::GetRawHostPtr(*wi), nullptr, 1, DMT::GetRawHostPtr(*work_query), -1, &info);
      TEUCHOS_ASSERT(info == 0);
      int lwork = DMT::ValueConst(*work_query, 0, 0);
      // Allocate work space
      auto work = DMT::Create(lwork, 1);
      lapack.HSEQR('E', 'N', N, 1, N, DMT::GetRawHostPtr(*H_copy), N, DMT::GetRawHostPtr(*wr), DMT::GetRawHostPtr(*wi), nullptr, 1, DMT::GetRawHostPtr(*work), lwork, &info);
      TEUCHOS_ASSERT(info == 0);

      for (int k = 0; k < N; k++) {
        auto ev = ComplexType(DMT::ValueConst(*wr, k, 0), DMT::ValueConst(*wi, k, 0));
        eigenEstimates[k] = ev;
      }
    } else {
      // Real and imaginary parts
      auto w = DMT::Create(N, 1);

      // Query required work space size
      auto work_query = DMT::Create(1, 1);
      lapack.HSEQR('E', 'N', N, 1, N, DMT::GetRawHostPtr(*H_copy), N, DMT::GetRawHostPtr(*w), nullptr, 1, DMT::GetRawHostPtr(*work_query), -1, &info);
      TEUCHOS_ASSERT(info == 0);
      int lwork = Teuchos::ScalarTraits<Scalar>::real(DMT::ValueConst(*work_query, 0, 0));
      // Allocate work space
      auto work = DMT::Create(lwork, 1);
      lapack.HSEQR('E', 'N', N, 1, N, DMT::GetRawHostPtr(*H_copy), N, DMT::GetRawHostPtr(*w), nullptr, 1, DMT::GetRawHostPtr(*work), lwork, &info);
      TEUCHOS_ASSERT(info == 0);

      for (int k = 0; k < N; k++) {
        auto ev = DMT::ValueConst(*w, k, 0);
        eigenEstimates[k] = ev;
      }
    }
  }

}

#endif
