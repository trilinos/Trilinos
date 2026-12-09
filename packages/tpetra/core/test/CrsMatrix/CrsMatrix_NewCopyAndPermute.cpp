// @HEADER
// *****************************************************************************
//          Tpetra: Templated Linear Algebra Services Package
//
// Copyright 2008 NTESS and the Tpetra contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <cstdlib>
#include "Tpetra_TestingUtilities.hpp"
#include "Tpetra_MultiVector.hpp"
#include "Tpetra_CrsMatrix.hpp"
#include "Tpetra_Export.hpp"
#include "Tpetra_Details_getNumDiags.hpp"
#include <Tpetra_Details_Behavior.hpp>
#include <Teuchos_EnvVariables.hpp>

// TODO: add test where some nodes have zero rows
// TODO: add test where non-"zero" graph is used to build matrix; if no values are added to matrix, the operator effect should be zero. This tests that matrix values are initialized properly.
// TODO: add test where dynamic profile initially has no allocation, then entries are added. this will test new view functionality.

namespace Teuchos {
template <>
ScalarTraits<int>::magnitudeType
relErr(const int &s1, const int &s2) {
  typedef ScalarTraits<int> ST;
  return ST::magnitude(s1 - s2);
}

template <>
ScalarTraits<char>::magnitudeType
relErr(const char &s1, const char &s2) {
  typedef ScalarTraits<char> ST;
  return ST::magnitude(s1 - s2);
}
}  // namespace Teuchos

namespace {

// no ScalarTraits<>::eps() for integer types

template <class Scalar, bool hasMachineParameters>
struct TestingTolGuts {};

template <class Scalar>
struct TestingTolGuts<Scalar, true> {
  static typename Teuchos::ScalarTraits<Scalar>::magnitudeType testingTol() { return Teuchos::ScalarTraits<Scalar>::eps(); }
};

template <class Scalar>
struct TestingTolGuts<Scalar, false> {
  static typename Teuchos::ScalarTraits<Scalar>::magnitudeType testingTol() { return 0; }
};

template <class Scalar>
static typename Teuchos::ScalarTraits<Scalar>::magnitudeType testingTol() {
  return TestingTolGuts<Scalar, Teuchos::ScalarTraits<Scalar>::hasMachineParameters>::
      testingTol();
}

using Tpetra::TestingUtilities::getDefaultComm;

using std::endl;
using std::swap;

using std::string;

using Teuchos::arcp;
using Teuchos::arcpClone;
using Teuchos::Array;
using Teuchos::ArrayRCP;
using Teuchos::arrayView;
using Teuchos::ArrayView;
using Teuchos::as;
using Teuchos::broadcast;
using Teuchos::Comm;
using Teuchos::CONJ_TRANS;
using Teuchos::EDiag;
using Teuchos::ETransp;
using Teuchos::EUplo;
using Teuchos::FancyOStream;
using Teuchos::LOWER_TRI;
using Teuchos::NO_TRANS;
using Teuchos::NON_UNIT_DIAG;
using Teuchos::null;
using Teuchos::OrdinalTraits;
using Teuchos::outArg;
using Teuchos::ParameterList;
using Teuchos::parameterList;
using Teuchos::RCP;
using Teuchos::rcp;
using Teuchos::ScalarTraits;
using Teuchos::TRANS;
using Teuchos::tuple;
using Teuchos::UNIT_DIAG;
using Teuchos::UPPER_TRI;
using Teuchos::VERB_EXTREME;
using Teuchos::VERB_HIGH;
using Teuchos::VERB_LOW;
using Teuchos::VERB_MEDIUM;
using Teuchos::VERB_NONE;

using Tpetra::createContigMapWithNode;
using Tpetra::createLocalMapWithNode;
using Tpetra::createVector;
using Tpetra::CrsGraph;
using Tpetra::CrsMatrix;
using Tpetra::DoNotOptimizeStorage;
using Tpetra::DoOptimizeStorage;
using Tpetra::global_size_t;
using Tpetra::GloballyDistributed;
using Tpetra::Import;
using Tpetra::INSERT;
using Tpetra::Map;
using Tpetra::MultiVector;
using Tpetra::Operator;
using Tpetra::OptimizeOption;
using Tpetra::RowMatrix;
using Tpetra::Vector;

double errorTolSlack = 1e+1;
string filedir;

template <class tuple, class T>
inline void tupleToArray(Array<T> &arr, const tuple &tup) {
  arr.assign(tup.begin(), tup.end());
}

#define STD_TESTS(matrix)                                                                        \
  {                                                                                              \
    using Teuchos::outArg;                                                                       \
    RCP<const Comm<int> > STCOMM = matrix.getComm();                                             \
    ArrayView<const GO> STMYGIDS = matrix.getRowMap()->getLocalElementList();                    \
    ArrayView<const LO> loview;                                                                  \
    ArrayView<const Scalar> sview;                                                               \
    size_t STMAX = 0;                                                                            \
    for (size_t STR = 0; STR < matrix.getLocalNumRows(); ++STR) {                                \
      const size_t numEntries = matrix.getNumEntriesInLocalRow(STR);                             \
      TEST_EQUALITY(numEntries, matrix.getNumEntriesInGlobalRow(STMYGIDS[STR]));                 \
      matrix.getLocalRowView(STR, loview, sview);                                                \
      TEST_EQUALITY(static_cast<size_t>(loview.size()), numEntries);                             \
      TEST_EQUALITY(static_cast<size_t>(sview.size()), numEntries);                              \
      STMAX = std::max(STMAX, numEntries);                                                       \
    }                                                                                            \
    TEST_EQUALITY(matrix.getLocalMaxNumRowEntries(), STMAX);                                     \
    global_size_t STGMAX;                                                                        \
    Teuchos::reduceAll<int, global_size_t>(*STCOMM, Teuchos::REDUCE_MAX, STMAX, outArg(STGMAX)); \
    TEST_EQUALITY(matrix.getGlobalMaxNumRowEntries(), STGMAX);                                   \
  }

TEUCHOS_STATIC_SETUP() {
  Teuchos::setEnvironmentVariable("TPETRA_USE_NEW_COPY_AND_PERMUTE", "ON", 1);
  Teuchos::CommandLineProcessor &clp = Teuchos::UnitTestRepository::getCLP();
  clp.setOption(
      "filedir", &filedir, "Directory of expected matrix files.");
  clp.addOutputSetupOptions(true);
  clp.setOption(
      "test-mpi", "test-serial", &Tpetra::TestingUtilities::testMpi,
      "Test MPI (if available) or force test of serial.  In a serial build,"
      " this option is ignored and a serial comm is always used.");
  clp.setOption(
      "error-tol-slack", &errorTolSlack,
      "Slack off of machine epsilon used to check test results");
}

//
// UNIT TESTS
//

////
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(CrsMatrix, NonSquare, LO, GO, Scalar, Node) {
  typedef ScalarTraits<Scalar> ST;
  typedef CrsMatrix<Scalar, LO, GO, Node> MAT;
  typedef MultiVector<Scalar, LO, GO, Node> MV;
  typedef Map<LO, GO, Node> map_type;
  typedef typename ST::magnitudeType Mag;
  typedef ScalarTraits<Mag> MT;
  const global_size_t INVALID = OrdinalTraits<global_size_t>::invalid();
  // get a comm
  RCP<const Comm<int> > comm = getDefaultComm();
  const int M                = 3;
  const int P                = 5;
  const int N                = comm->getSize();
  const int myImageID        = comm->getRank();
  // create Maps
  // matrix is M*N-by-P
  //                  col
  //            0        1                  P-1
  //    0  [0        MN              ... (P-1)MN     ]
  //    .  [...      ...                 ...         ]
  //    0  [M-1      MN+M-1              (P-1)MN+M-1 ]
  // p   1  [M        MN+M                            ]
  // r   .  [...      ...                             ] = [A_ij], where A_ij = i+jMN
  // o   1  [2M-1     MN+2M-1                         ]
  // c   .  [...                                      ]
  //   N-1 [(N-1)M   MN+(N-1)(M-1)                   ]
  //    .  [...      ...                             ]
  //   N-1 [MN-1     MN+MN-1                         ]
  //
  // row map, range map is [0,M-1] [M,2M-1] [2M,3M-1] ... [MN-M,MN-1]
  // domain map will be map for X (lclmap)
  //
  // input multivector X is not distributed:
  //
  //   X = [  0    P    ...  (numVecs-1)P ]
  //       [ ...  ....  ...       ...     ] = [X_ji], where X_ij = i+jP
  //       [ P-1  2P-1  ...   numVecs*P-1 ]
  //
  // the result of the non-transpose multiplication should be
  //                              P-1
  // (A*X)_ij = sum_k A_ik X_kj = sum (i+kMN)(k+jP) = jiP^2 + (i+jMNP)(P^2-P)/2 + MNP(P-1)(2P-1)/6
  //                              k=0
  //
  //
  //
  const int numVecs = 3;
  RCP<const map_type> rowmap(new map_type(INVALID, M, 0, comm));
  RCP<const map_type> lclmap = createLocalMapWithNode<LO, GO, Node>(P, comm);

  // create the matrix
  MAT A(rowmap, P);
  for (GO i = 0; i < static_cast<GO>(M); ++i) {
    for (GO j = 0; j < static_cast<GO>(P); ++j) {
      A.insertGlobalValues(M * myImageID + i, tuple<GO>(j), tuple<Scalar>(M * myImageID + i + j * M * N));
    }
  }
  // call fillComplete()
  A.fillComplete(lclmap, rowmap);
  // build the input multivector X
  MV X(lclmap, numVecs);
  for (GO i = 0; i < static_cast<GO>(P); ++i) {
    for (GO j = 0; j < static_cast<GO>(numVecs); ++j) {
      X.replaceGlobalValue(i, j, static_cast<Scalar>(i + j * P));
    }
  }
  // build the expected output multivector B
  MV Bexp(rowmap, numVecs), Bout(rowmap, numVecs);
  for (GO i = static_cast<GO>(myImageID * M); i < static_cast<GO>(myImageID * M + M); ++i) {
    for (GO j = 0; j < static_cast<GO>(numVecs); ++j) {
      Bexp.replaceGlobalValue(i, j, static_cast<Scalar>(j * i * P * P + (i + j * M * N * P) * (P * P - P) / 2 + M * N * P * (P - 1) * (2 * P - 1) / 6));
    }
  }
  // test the action
  Bout.randomize();
  A.apply(X, Bout);
  Bout.update(-ST::one(), Bexp, ST::one());
  Array<Mag> norms(numVecs), zeros(numVecs, MT::zero());
  Bout.norm1(norms());
  if (ST::isOrdinal) {
    TEST_COMPARE_ARRAYS(norms, zeros);
  } else {
    TEST_COMPARE_FLOATING_ARRAYS(norms, zeros, MT::zero());
  }

  using Teuchos::outArg;
  using Teuchos::REDUCE_MIN;
  using Teuchos::reduceAll;
  const int lclSuccess = success ? 1 : 0;
  int gblSuccess       = 0;  // output argument
  reduceAll(*comm, REDUCE_MIN, lclSuccess, outArg(gblSuccess));
  TEST_EQUALITY_CONST(gblSuccess, 1);
  if (gblSuccess != 1) {
    out << "NonSquare test failed on some process!" << endl;
  }
}

////
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(CrsMatrix, DomainRange, LO, GO, Scalar, Node) {
  typedef ScalarTraits<Scalar> ST;
  typedef MultiVector<Scalar, LO, GO, Node> MV;
  typedef CrsMatrix<Scalar, LO, GO, Node> MAT;
  typedef typename ST::magnitudeType Mag;
  typedef ScalarTraits<Mag> MT;
  const global_size_t INVALID = OrdinalTraits<global_size_t>::invalid();
  // get a comm
  RCP<const Comm<int> > comm = getDefaultComm();
  const int numImages        = comm->getSize();
  const int myImageID        = comm->getRank();
  if (numImages == 1) return;
  // create Maps
  // matrix is:
  //  proc
  //    0  [1 1               ]
  //    0  [1 1 1             ]
  //    1  [  1 1 1           ]
  //    1  [    1 1           ]
  //         ................
  //   n-1 [             1 1 1]
  //   n-1 [               1 1]
  //                              proc
  // input multivector will be      0  [0    2N   4N   6N    8N  ]
  //                                0  [1    2N+1 4N+1 6N+1  8N+1]
  //                                1  [2    2N+2 4N+2 6N+2  8N+2]
  //                                1  [3    2N+3 4N+3 6N+3  8N+3]                  (i,j) = 2*N*j+i
  //                                   [                         ]
  //                               n-1 [2N-2 4N-2 6N-2 8N-2 10N-2]
  //                               n-1 [2N-1 4N-1 6N-1 8N-1 10N-1]
  //
  //                              proc
  // output multivector will be     0  [1    4N+1  8N+1 12N+1 16N+1]                    i=0:         (i,j)+(i+1,j) = 2Nj+i+2Nj+i+1 = 4Nj+2i+1 = 4Nj+1
  //                                1  [3    6N+3 12N+3 18N+3 24N+3]                 i=2n-1: (i-1,j)+(i,j)         = 2Nj+i-1+2Nj+i = 4Nj+2i-1 = 4Nj+2(2N-1)-1 = 4N(j+1)-3
  //                                2  [6    6N+6 12N+6 18N+6 24N+6]                   else: (i-1,j)+(i,j)+(i+1,j) = 2Nj+i-1+2Nj+i+2Nj+i+1 = 6Nj+3i
  //                                   [                           ]
  //                               n-1 [                           ]
  //                                0  [                           ]
  //                                1  [                           ]
  //                                   [                           ]
  //                               n-1 [4N-3 8N-3 12N-3 16N-3 20N-3]
  //
  // row map is [0,1]   [2,3]     [4,5]     etc
  // col map is [0,1,2] [1,2,3,4] [3,4,5,6] etc     (assembled by CrsMatrix, we construct one only for comparison)
  // domain map will be equal to the row map
  // range  map will be [0,np] [1,np+1] [2,np+2]
  const int numVecs              = 5;
  RCP<Map<LO, GO, Node> > rowmap = rcp(new Map<LO, GO, Node>(INVALID, tuple<GO>(2 * myImageID, 2 * myImageID + 1), 0, comm));
  RCP<Map<LO, GO, Node> > rngmap = rcp(new Map<LO, GO, Node>(INVALID, tuple<GO>(myImageID, numImages + myImageID), 0, comm));
  RCP<RowMatrix<Scalar, LO, GO, Node> > tri;
  RCP<MAT> tri_crs;
  {
    tri_crs = rcp(new MAT(rowmap, 3));
    Array<Scalar> vals(3, ST::one());
    if (myImageID == 0) {
      Array<GO> cols(tuple<GO>(2 * myImageID, 2 * myImageID + 1, 2 * myImageID + 2));
      tri_crs->insertGlobalValues(2 * myImageID, cols(0, 2), vals(0, 2));
      tri_crs->insertGlobalValues(2 * myImageID + 1, cols(0, 3), vals(0, 3));
    } else if (myImageID == numImages - 1) {
      Array<GO> cols(tuple<GO>(2 * myImageID - 1, 2 * myImageID, 2 * myImageID + 1));
      tri_crs->insertGlobalValues(2 * myImageID, cols(0, 3), vals(0, 3));
      tri_crs->insertGlobalValues(2 * myImageID + 1, cols(1, 2), vals(1, 2));
    } else {
      Array<GO> cols(tuple<GO>(2 * myImageID - 1, 2 * myImageID, 2 * myImageID + 1, 2 * myImageID + 2));
      tri_crs->insertGlobalValues(2 * myImageID, cols(0, 3), vals(0, 3));
      tri_crs->insertGlobalValues(2 * myImageID + 1, cols(1, 3), vals(0, 3));
    }
    // call fillComplete(), specifying domain and range maps and requiring custom importer and exporter
    tri_crs->fillComplete(rowmap, rngmap);
    tri = tri_crs;
  }
  // test the properties
  TEST_EQUALITY(tri->getGlobalNumEntries(), static_cast<size_t>(6 * numImages - 2));
  TEST_EQUALITY(tri->getLocalNumEntries(), (myImageID > 0 && myImageID < numImages - 1) ? 6 : 5);
  TEST_EQUALITY(tri->getGlobalNumRows(), static_cast<size_t>(2 * numImages));
  TEST_EQUALITY(tri->getLocalNumRows(), 2);
  TEST_EQUALITY(tri->getLocalNumCols(), (myImageID > 0 && myImageID < numImages - 1) ? 4 : 3);
  TEST_EQUALITY(Tpetra::Details::getGlobalNumDiags(*tri), static_cast<GO>(2 * numImages));
  TEST_EQUALITY(Tpetra::Details::getLocalNumDiags(*tri), static_cast<LO>(2));
  TEST_EQUALITY(tri->getGlobalMaxNumRowEntries(), 3);
  TEST_EQUALITY(tri->getLocalMaxNumRowEntries(), 3);
  TEST_EQUALITY(tri->getIndexBase(), 0);
  TEST_EQUALITY_CONST(tri->getRowMap()->isSameAs(*rowmap), true);
  TEST_EQUALITY_CONST(tri->getRangeMap()->isSameAs(*rngmap), true);
  TEST_EQUALITY_CONST(tri->getDomainMap()->isSameAs(*rowmap), true);
  // build the input and corresponding output multivectors
  MV mvin(rowmap, numVecs), mvout(rngmap, numVecs), mvexp(rngmap, numVecs);
  for (int j = 0; j < numVecs; ++j) {
    mvin.replaceLocalValue(0, j, static_cast<Scalar>(j * 2 * numImages + 2 * myImageID));      // entry (2*myImageID  ,j)
    mvin.replaceLocalValue(1, j, static_cast<Scalar>(j * 2 * numImages + 2 * myImageID + 1));  // entry (2*myImageID+1,j)
    // entry (myImageID,j)
    if (myImageID == 0) {
      mvexp.replaceLocalValue(0, j, static_cast<Scalar>(4 * numImages * j + 1));
    } else {
      mvexp.replaceLocalValue(0, j, static_cast<Scalar>(6 * numImages * j + 3 * myImageID));
    }
    // entry (numImages+myImageID,j)
    if (myImageID == numImages - 1) {
      mvexp.replaceLocalValue(1, j, static_cast<Scalar>(4 * numImages * (j + 1) - 3));
    } else {
      mvexp.replaceLocalValue(1, j, static_cast<Scalar>(6 * numImages * j + 3 * (numImages + myImageID)));
    }
  }
  // test the action
  mvout.randomize();
  tri->apply(mvin, mvout);
  mvout.update(-ST::one(), mvexp, ST::one());
  Array<Mag> norms(numVecs), zeros(numVecs, MT::zero());
  mvout.norm1(norms());
  if (ST::isOrdinal) {
    TEST_COMPARE_ARRAYS(norms, zeros);
  } else {
    TEST_COMPARE_FLOATING_ARRAYS(norms, zeros, MT::zero());
  }

  // test the constructors based on 4 maps + local matri_crsx
  RCP<MAT> tri_crs_2 = rcp(new MAT(tri_crs->getLocalMatrixDevice(), tri_crs->getRowMap(),
                                   tri_crs->getColMap(), tri_crs->getDomainMap(), tri_crs->getRangeMap()));
  TEST_EQUALITY(tri_crs_2->isFillComplete(), true);
  auto exporter = tri_crs_2->getGraph()->getExporter();
  auto importer = tri_crs_2->getGraph()->getImporter();
  TEST_EQUALITY(importer.is_null() || tri_crs->getDomainMap()->isSameAs(*(importer->getSourceMap())), true);
  TEST_EQUALITY(importer.is_null() || tri_crs->getColMap()->isSameAs(*(importer->getTargetMap())), true);
  TEST_EQUALITY(exporter.is_null() || tri_crs->getRowMap()->isSameAs(*(exporter->getSourceMap())), true);
  TEST_EQUALITY(exporter.is_null() || tri_crs->getRangeMap()->isSameAs(*(exporter->getTargetMap())), true);

  // test the action
  mvout.randomize();
  tri_crs_2->apply(mvin, mvout);
  mvout.update(-ST::one(), mvexp, ST::one());
  mvout.norm1(norms());
  if (ST::isOrdinal) {
    TEST_COMPARE_ARRAYS(norms, zeros);
  } else {
    TEST_COMPARE_FLOATING_ARRAYS(norms, zeros, MT::zero());
  }

  using Teuchos::outArg;
  using Teuchos::REDUCE_MIN;
  using Teuchos::reduceAll;
  const int lclSuccess = success ? 1 : 0;
  int gblSuccess       = 0;  // output argument
  reduceAll(*comm, REDUCE_MIN, lclSuccess, outArg(gblSuccess));
  TEST_EQUALITY_CONST(gblSuccess, 1);
  if (gblSuccess != 1) {
    out << "DomainRange test failed on some process!" << endl;
  }
}

////
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(CrsMatrix, FullMatrixTriDiag, LO, GO, Scalar, Node) {
  // do a FEM-type communication, then apply to a MultiVector containing the identity
  // this will check non-trivial communication and test multivector apply
  typedef CrsMatrix<Scalar, LO, GO, Node> MAT;
  typedef ScalarTraits<Scalar> ST;
  typedef MultiVector<Scalar, LO, GO, Node> MV;
  typedef typename ST::magnitudeType Mag;
  typedef ScalarTraits<Mag> MT;
  const size_t ONE            = OrdinalTraits<size_t>::one();
  const global_size_t INVALID = OrdinalTraits<global_size_t>::invalid();
  // get a comm
  RCP<const Comm<int> > comm = getDefaultComm();
  const size_t numImages     = comm->getSize();
  const size_t myImageID     = comm->getRank();
  if (numImages < 3) return;
  // create a Map
  RCP<const Map<LO, GO, Node> > map =
      createContigMapWithNode<LO, GO, Node>(INVALID, ONE, comm);

  // RCP<FancyOStream> fos = Teuchos::fancyOStream(rcp(&std::cout,false));

  /* Create the following matrix:
  0  [2 1       ]   [2 1]
  1  [1 4 1     ]   [1 2] + [2 1]
  2  [  1 4 1   ]           [1 2] +
  3  [    1     ] =
     [       4 1]
 n-1 [       1 2]
  */
  size_t myNNZ;
  MAT A(map, 4);
  A.setObjectLabel("The Matrix");
  MV mveye(map, numImages), mvans(map, numImages), mvres(map, numImages, true);
  mveye.setObjectLabel("mveye");
  mvans.setObjectLabel("mvans");
  mvres.setObjectLabel("mvres");
  if (myImageID != numImages - 1) {  // last image assigns none
    Array<Scalar> vals(tuple<Scalar>(static_cast<Scalar>(2) * ST::one(), ST::one(), static_cast<Scalar>(2) * ST::one()));
    Array<GO> cols(tuple<GO>(myImageID, myImageID + 1));
    A.insertGlobalValues(myImageID, cols(), vals(0, 2));      // insert [2 1]
    A.insertGlobalValues(myImageID + 1, cols(), vals(1, 2));  // insert [1 2]
  }
  // put one on the diagonal, setting mveye to the identity
  mveye.replaceLocalValue(0, myImageID, ST::one());
  // divine myNNZ and build multivector with matrix
  if (myImageID == 0) {
    myNNZ = 2;
    mvans.replaceLocalValue(0, 0, static_cast<Scalar>(2));
    mvans.replaceLocalValue(0, 1, static_cast<Scalar>(1));
  } else if (myImageID == numImages - 1) {
    myNNZ = 2;
    mvans.replaceLocalValue(0, numImages - 2, static_cast<Scalar>(1));
    mvans.replaceLocalValue(0, numImages - 1, static_cast<Scalar>(2));
  } else {
    myNNZ = 3;
    mvans.replaceLocalValue(0, myImageID - 1, static_cast<Scalar>(1));
    mvans.replaceLocalValue(0, myImageID, static_cast<Scalar>(4));
    mvans.replaceLocalValue(0, myImageID + 1, static_cast<Scalar>(1));
  }
  A.fillComplete();

  // test the properties
  TEST_EQUALITY(A.getGlobalNumEntries(), static_cast<size_t>(3 * numImages - 2));
  TEST_EQUALITY(A.getLocalNumEntries(), myNNZ);
  TEST_EQUALITY(A.getGlobalNumRows(), static_cast<size_t>(numImages));
  TEST_EQUALITY_CONST(A.getLocalNumRows(), ONE);
  TEST_EQUALITY(A.getLocalNumCols(), myNNZ);
  TEST_EQUALITY(Tpetra::Details::getGlobalNumDiags(A), static_cast<GO>(numImages));
  TEST_EQUALITY_CONST(Tpetra::Details::getLocalNumDiags(A), static_cast<LO>(ONE));
  TEST_EQUALITY(A.getGlobalMaxNumRowEntries(), 3);
  TEST_EQUALITY(A.getLocalMaxNumRowEntries(), myNNZ);
  TEST_EQUALITY_CONST(A.getIndexBase(), 0);
  TEST_EQUALITY_CONST(A.getRowMap()->isSameAs(*A.getColMap()), false);
  TEST_EQUALITY_CONST(A.getRowMap()->isSameAs(*A.getDomainMap()), true);
  TEST_EQUALITY_CONST(A.getRowMap()->isSameAs(*A.getRangeMap()), true);
  // test the action
  A.apply(mveye, mvres);
  mvres.update(-ST::one(), mvans, ST::one());
  Array<Mag> norms(numImages), zeros(numImages, MT::zero());
  mvres.norm1(norms());
  if (ST::isOrdinal) {
    TEST_COMPARE_ARRAYS(norms, zeros);
  } else {
    const Mag tol = TestingTolGuts<Mag, !MT::isOrdinal>::testingTol();
    TEST_COMPARE_FLOATING_ARRAYS(norms, zeros, tol);
  }

  using Teuchos::outArg;
  using Teuchos::REDUCE_MIN;
  using Teuchos::reduceAll;
  const int lclSuccess = success ? 1 : 0;
  int gblSuccess       = 0;  // output argument
  reduceAll(*comm, REDUCE_MIN, lclSuccess, outArg(gblSuccess));
  TEST_EQUALITY_CONST(gblSuccess, 1);
  if (gblSuccess != 1) {
    out << "FullMatrixTriDiag test failed on some process!" << endl;
  }
}

////
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(CrsMatrix, BadGID, LO, GO, Scalar, Node) {
  // what happens when we call CrsMatrix::insertGlobalValues() for a row that isn't on the Map?
  typedef ScalarTraits<Scalar> ST;
  typedef CrsMatrix<Scalar, LO, GO, Node> MAT;
  typedef Map<LO, GO, Node> map_type;

  const global_size_t INVALID = OrdinalTraits<global_size_t>::invalid();
  // get a comm
  RCP<const Comm<int> > comm = getDefaultComm();
  const size_t myImageID     = comm->getRank();
  const size_t numImages     = comm->getSize();
  // create a Map
  const size_t numLocal = 10;
  RCP<const map_type> map(new map_type(INVALID, numLocal, 0, comm));
  {
    // create the matrix
    MAT A(map, 1);
    // add an entry off the map: row too high
    // this will only be off the map for the last node, for the others it will induce communication
    A.insertGlobalValues(map->getMaxGlobalIndex() + 1, tuple<GO>(map->getIndexBase()), tuple<Scalar>(ST::one()));
    TEST_THROW(A.fillComplete(), std::runtime_error);
  }
  {
    // create the matrix
    MAT A(map, 1);
    // add an entry off the map: row too high
    // this will only be off the map for the last node, for the others there is nothing
    if (myImageID == numImages - 1) {
      A.insertGlobalValues(map->getMaxAllGlobalIndex() + 1, tuple<GO>(map->getIndexBase()), tuple<Scalar>(ST::one()));
    }
    TEST_THROW(A.fillComplete(), std::runtime_error);
  }

  using Teuchos::outArg;
  using Teuchos::REDUCE_MIN;
  using Teuchos::reduceAll;
  const int lclSuccess = success ? 1 : 0;
  int gblSuccess       = 0;  // output argument
  reduceAll(*comm, REDUCE_MIN, lclSuccess, outArg(gblSuccess));
  TEST_EQUALITY_CONST(gblSuccess, 1);
  if (gblSuccess != 1) {
    out << "BadGID test failed on some process!" << endl;
  }
}

////
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(CrsMatrix, EmptyRowsStaticGraph, LO, GO, Scalar, Node) {
  // Export into a matrix with a static graph whose trailing rows are empty, or
  // whose graph has no entries.  The first empty trailing row starts at the end
  // of the values array, so it must not be indexed (caught by Kokkos bounds checking).
  typedef ScalarTraits<Scalar> ST;
  typedef CrsMatrix<Scalar, LO, GO, Node> MAT;
  typedef CrsGraph<LO, GO, Node> graph_type;
  typedef Map<LO, GO, Node> map_type;
  typedef Tpetra::Export<LO, GO, Node> export_type;
  typedef typename Node::execution_space execution_space;

  const global_size_t INVALID = OrdinalTraits<global_size_t>::invalid();
  RCP<const Comm<int> > comm  = getDefaultComm();
  const size_t numLocal       = 4;
  RCP<const map_type> map(new map_type(INVALID, numLocal, 0, comm));
  export_type exporter(map, map);

  for (const LO numFilled : {LO(2), LO(0)}) {
    out << "Rows with entries per process: " << numFilled << endl;

    // Only the first numFilled local rows get a diagonal entry
    RCP<graph_type> graph = rcp(new graph_type(map, 1));
    for (LO i = 0; i < numFilled; ++i) {
      const GO gid = map->getGlobalElement(i);
      graph->insertGlobalIndices(gid, tuple<GO>(gid));
    }
    graph->fillComplete();

    MAT src(graph);
    for (LO i = 0; i < numFilled; ++i) {
      const GO gid = map->getGlobalElement(i);
      src.replaceGlobalValues(gid, tuple<GO>(gid), tuple<Scalar>(ST::one()));
    }
    src.fillComplete();

    // Same pattern as an assembly ghost-to-global export into a static graph
    MAT tgt(graph);
    tgt.fillComplete();
    tgt.resumeFill();
    tgt.setAllToScalar(ST::zero());
    TEST_NOTHROW(tgt.doExport(src, exporter, Tpetra::ADD));
    tgt.fillComplete();
    execution_space().fence();

    TEST_EQUALITY(tgt.getLocalNumEntries(), static_cast<size_t>(numFilled));
    const auto vals = tgt.getLocalMatrixHost().values;
    for (size_t k = 0; k < vals.extent(0); ++k) {
      TEST_EQUALITY(static_cast<Scalar>(vals(k)), ST::one());
    }
  }

  using Teuchos::outArg;
  using Teuchos::REDUCE_MIN;
  using Teuchos::reduceAll;
  const int lclSuccess = success ? 1 : 0;
  int gblSuccess       = 0;  // output argument
  reduceAll(*comm, REDUCE_MIN, lclSuccess, outArg(gblSuccess));
  TEST_EQUALITY_CONST(gblSuccess, 1);
  if (gblSuccess != 1) {
    out << "EmptyRowsStaticGraph test failed on some process!" << endl;
  }
}

//
// INSTANTIATIONS
//

#define UNIT_TEST_GROUP(SCALAR, LO, GO, NODE)                                                 \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(CrsMatrix, EmptyRowsStaticGraph, LO, GO, SCALAR, NODE) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(CrsMatrix, BadGID, LO, GO, SCALAR, NODE)               \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(CrsMatrix, FullMatrixTriDiag, LO, GO, SCALAR, NODE)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(CrsMatrix, DomainRange, LO, GO, SCALAR, NODE)          \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(CrsMatrix, NonSquare, LO, GO, SCALAR, NODE)

TPETRA_ETI_MANGLING_TYPEDEFS()

TPETRA_INSTANTIATE_SLGN(UNIT_TEST_GROUP)

}  // namespace
