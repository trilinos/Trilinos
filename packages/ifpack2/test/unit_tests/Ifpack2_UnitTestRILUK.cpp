// @HEADER
// *****************************************************************************
//       Ifpack2: Templated Object-Oriented Algebraic Preconditioner Package
//
// Copyright 2009 NTESS and the Ifpack2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file Ifpack2_UnitTestRILUK.cpp

\brief Ifpack2 parallel unit tests for the RILUK template.
*/

#include <Teuchos_ConfigDefs.hpp>
#include <Ifpack2_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>
#include <Ifpack2_Version.hpp>
#include <iostream>

#include "Tpetra_Core.hpp"
#include "Tpetra_MatrixIO.hpp"
#include "MatrixMarket_Tpetra.hpp"
#include "TpetraExt_MatrixMatrix.hpp"

#if defined(HAVE_IFPACK2_QD) && !defined(HAVE_TPETRA_EXPLICIT_INSTANTIATION)
#include <qd/dd_real.h>
#endif

#include <Ifpack2_UnitTestHelpers.hpp>
#include <Ifpack2_RILUK.hpp>

namespace {
using Tpetra::global_size_t;
typedef tif_utest::Node Node;

struct IlukImplTypeDetails {
  enum Enum { Serial,
              KSPILUK };
};
// Single-process unit tests for RILUK are located in the file Ifpack2_UnitTestSerialRILUK.cpp.

template <typename Scalar, typename LocalOrdinal, typename GlobalOrdinal>
static Teuchos::RCP<Ifpack2::RILUK<Tpetra::RowMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node> > > setupTest(const IlukImplTypeDetails::Enum ilukimplType) {
  // Test that ILU(k) can be done on a parallel sparse matrix with noncontiguous row map.
  // See bug #6033.
  typedef Tpetra::CrsMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node> crs_matrix_type;
  typedef Tpetra::RowMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node> row_matrix_type;
  typedef Tpetra::Map<LocalOrdinal, GlobalOrdinal, Node> map_type;

  using Teuchos::RCP;
  using Teuchos::rcp;

  RCP<const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm();

  int nx                    = 2;
  size_t numElementsPerProc = nx * nx;

  // create noncontiguous row map.
  Teuchos::Array<GlobalOrdinal> eltList;
  GlobalOrdinal offset = 2 * numElementsPerProc;
  for (size_t i = 0; i < numElementsPerProc; ++i)
    eltList.push_back(comm->getRank() * offset + 2 * i);
  const global_size_t INVALID = Teuchos::OrdinalTraits<global_size_t>::invalid();
  RCP<const map_type> map     = Teuchos::rcp(new map_type(INVALID, eltList(), 0, comm));

  // Construct a nondiagonal matrix.  It's not tridiagonal because of processor boundaries.
  const Scalar one       = Teuchos::ScalarTraits<Scalar>::one();
  const Scalar two       = one + one;
  RCP<crs_matrix_type> A = Teuchos::rcp(new crs_matrix_type(map, 3));
  Teuchos::Array<GlobalOrdinal> col(3);
  Teuchos::Array<Scalar> val(3);
  size_t numLocalElts = map->getLocalNumElements();
  for (LocalOrdinal l_row = 0; (size_t)l_row < numLocalElts; l_row++) {
    GlobalOrdinal g_row = map->getGlobalElement(l_row);
    size_t i            = 0;
    col[i]              = g_row;
    val[i++]            = two;
    if (l_row > 0) {
      col[i]   = map->getGlobalElement(l_row - 1);
      val[i++] = -one;
    }
    if ((size_t)l_row < numLocalElts - 1) {
      col[i]   = map->getGlobalElement(l_row + 1);
      val[i++] = -one;
    }
    A->insertGlobalValues(g_row, col(0, i), val(0, i));
  }
  A->fillComplete();

  RCP<const crs_matrix_type> constA = A;
  auto prec                         = rcp(new Ifpack2::RILUK<row_matrix_type>(constA));

  Teuchos::ParameterList params;
  GlobalOrdinal lof = 1;
  params.set("fact: iluk level-of-fill", lof);
  params.set("fact: iluk level-of-overlap", 0);
  if (ilukimplType == IlukImplTypeDetails::KSPILUK)
    params.set("fact: type", "KSPILUK");
  prec->setParameters(params);
  return prec;
}

TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL(Ifpack2RILUK, Parallel, Scalar, LocalOrdinal, GlobalOrdinal) {
  std::string version = Ifpack2::Version();
  out << "Ifpack2::Version(): " << version << std::endl;
  {
    auto prec = setupTest<Scalar, LocalOrdinal, GlobalOrdinal>(IlukImplTypeDetails::Serial);
    prec->initialize();
    prec->compute();
  }
  {
    auto prec = setupTest<Scalar, LocalOrdinal, GlobalOrdinal>(IlukImplTypeDetails::KSPILUK);
    prec->initialize();
    prec->compute();
  }
}

TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL(Ifpack2RILUK, ParallelReuse, Scalar, LocalOrdinal, GlobalOrdinal) {
  std::string version = Ifpack2::Version();
  out << "Ifpack2::Version(): " << version << std::endl;
  {
    auto prec = setupTest<Scalar, LocalOrdinal, GlobalOrdinal>(IlukImplTypeDetails::Serial);
    prec->initialize();
    prec->compute();
    // Pretend we've updated some of the numbers in the matrix, but not its structure.
    prec->compute();
  }
  {
    auto prec = setupTest<Scalar, LocalOrdinal, GlobalOrdinal>(IlukImplTypeDetails::KSPILUK);
    prec->initialize();
    prec->compute();
    // Pretend we've updated some of the numbers in the matrix, but not its structure.
    prec->compute();
  }
}

// Plain (contiguous-block, non-RCB) streams: after the matrix VALUES change, compute() must
// refresh the diagonal blocks so that the result equals a freshly initialized preconditioner on
// the new matrix (bitwise). Exercises the device-side value refresh of the plain stream path.
TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL(Ifpack2RILUK, PlainStreamValueRefresh, Scalar, LocalOrdinal, GlobalOrdinal) {
  using row_matrix_type = Tpetra::RowMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using crs_matrix_type = Tpetra::CrsMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using MV              = Tpetra::MultiVector<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using STS             = Teuchos::ScalarTraits<Scalar>;
  using mag_type        = typename STS::magnitudeType;

  // RILUK's stream path builds its diagonal-block maps on the matrix's communicator, which is only
  // consistent on a communicator of size 1 (as when RILUK is the AdditiveSchwarz subdomain solver).
  if (Tpetra::getDefaultComm()->getSize() != 1) {
    out << "Skipped: streams need a communicator of size 1" << std::endl;
    return;
  }

  Teuchos::ParameterList params;
  params.set("fact: iluk level-of-fill", 1);
  params.set("fact: type", "KSPILUK");
  params.set("fact: kspiluk number-of-streams", 2);
  params.set("fact: kspiluk streams use rcb", false);
  params.set("fact: kspiluk reordering in streams", false);

  auto apply = [&](Ifpack2::RILUK<row_matrix_type>& prec) {
    MV x(prec.getMatrix()->getDomainMap(), 1), y(prec.getMatrix()->getRangeMap(), 1);
    x.putScalar(STS::one());
    prec.apply(x, y);
    return y;
  };
  auto diffNorm = [](const MV& a_in, const MV& b) {
    MV a(a_in, Teuchos::Copy);  // Tpetra MV copy-construction is shallow; do not modify the input
    a.update(-STS::one(), b, STS::one());
    Teuchos::Array<mag_type> n(1);
    a.normInf(n());
    return n[0];
  };

  auto prec = setupTest<Scalar, LocalOrdinal, GlobalOrdinal>(IlukImplTypeDetails::KSPILUK);
  prec->setParameters(params);
  prec->initialize();
  prec->compute();
  auto y0 = apply(*prec);

  // Change the values (not the structure): scale, then make the diagonal row-dependent.
  auto A = Teuchos::rcp_const_cast<crs_matrix_type>(
      Teuchos::rcp_dynamic_cast<const crs_matrix_type>(prec->getMatrix(), true));
  A->resumeFill();
  A->scale(STS::one() + STS::one());
  for (size_t l = 0; l < A->getLocalNumRows(); ++l) {
    const GlobalOrdinal g = A->getRowMap()->getGlobalElement(static_cast<LocalOrdinal>(l));
    Teuchos::Array<GlobalOrdinal> c(1, g);
    Teuchos::Array<Scalar> v(1, static_cast<Scalar>(5.0 + static_cast<double>(l)));
    A->replaceGlobalValues(g, c(), v());
  }
  A->fillComplete();

  prec->compute();  // values-only refresh
  auto y1 = apply(*prec);

  auto fresh = Teuchos::rcp(new Ifpack2::RILUK<row_matrix_type>(Teuchos::rcp_const_cast<const crs_matrix_type>(A)));
  fresh->setParameters(params);
  fresh->initialize();
  fresh->compute();
  auto y2 = apply(*fresh);

  const mag_type refreshVsFresh = diffNorm(y1, y2);
  const mag_type refreshVsOld   = diffNorm(y1, y0);
  TEST_EQUALITY(refreshVsFresh, Teuchos::ScalarTraits<mag_type>::zero());
  // Sanity: the value change must actually be visible in the preconditioner.
  TEST_INEQUALITY(refreshVsOld, Teuchos::ScalarTraits<mag_type>::zero());
}

#define UNIT_TEST_GROUP_SC_LO_GO(SC, LO, GO)                                    \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT(Ifpack2RILUK, Parallel, SC, LO, GO)      \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT(Ifpack2RILUK, ParallelReuse, SC, LO, GO) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT(Ifpack2RILUK, PlainStreamValueRefresh, SC, LO, GO)

#include "Ifpack2_ETIHelperMacros.h"

IFPACK2_ETI_MANGLING_TYPEDEFS()

// Test all enabled combinations of Scalar (SC), LocalOrdinal (LO),
// and GlobalOrdinal (GO) types.

IFPACK2_INSTANTIATE_SLG(UNIT_TEST_GROUP_SC_LO_GO)

}  // namespace
