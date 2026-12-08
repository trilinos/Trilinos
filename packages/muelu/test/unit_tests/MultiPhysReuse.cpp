// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_UnitTestHarness.hpp>

#include "MueLu_TestHelpers.hpp"
#include "MueLu_TestHelpersMultiPhys.hpp"

#include <Xpetra_CrsMatrixWrap.hpp>

#include <MueLu_Hierarchy.hpp>
#include <MueLu_MultiPhys.hpp>

namespace MueLuTests {

namespace {

/// Adds sigma0 to the diagonal of the rows of M with global IDs below field1Offset, and sigma1 to the other rows, in
/// place. A diagonal shift (e.g. a mass term of a new time step) changes the smoothed-aggregation prolongators; scaling
/// a diagonal block uniformly would not, because aggregation and the prolongator damping are scale invariant.
/// The cached max eigenvalue estimate is cleared, since SaPFactory would otherwise reuse the stale one.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
void shiftDiagonal(Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>& M, GlobalOrdinal field1Offset, Scalar sigma0, Scalar sigma1) {
  using CrsMatrixWrap = Xpetra::CrsMatrixWrap<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  auto diag           = Xpetra::VectorFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>::Build(M.getRowMap(), true);
  M.getLocalDiagCopy(*diag);
  auto rowMap   = M.getRowMap();
  auto diagData = diag->getDataNonConst(0);
  for (size_t i = 0; i < rowMap->getLocalNumElements(); ++i)
    diagData[i] += (rowMap->getGlobalElement(i) < field1Offset) ? sigma0 : sigma1;
  diagData = Teuchos::null;
  dynamic_cast<CrsMatrixWrap&>(M).getCrsMatrix()->replaceDiag(*diag);
  M.SetMaxEigenvalueEstimate(-Teuchos::ScalarTraits<Scalar>::one());
}

/// Shifts the two diagonal blocks of a two-field problem in place by sigma0 and sigma1, in both the auxiliary matrices
/// and the merged operator.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
void shiftProblem(TestHelpers::MultiPhys::TwoFieldProblem<Scalar, LocalOrdinal, GlobalOrdinal, Node>& problem, Scalar sigma0, Scalar sigma1) {
  // The merged operator numbers field 1 after field 0.
  const GlobalOrdinal field1Offset = problem.auxMatrices[0]->getRowMap()->getMaxAllGlobalIndex() + 1;
  const GlobalOrdinal noRows       = Teuchos::OrdinalTraits<GlobalOrdinal>::max();
  shiftDiagonal(*problem.auxMatrices[0], noRows, sigma0, sigma0);
  shiftDiagonal(*problem.auxMatrices[1], noRows, sigma1, sigma1);
  shiftDiagonal(*problem.A, field1Offset, sigma0, sigma1);
}

/// A two-field problem with diagonal blocks A_ii + sigma_i I, built from new matrix objects.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
TestHelpers::MultiPhys::TwoFieldProblem<Scalar, LocalOrdinal, GlobalOrdinal, Node> buildShiftedProblem(const Teuchos::RCP<const Teuchos::Comm<int>>& comm, Xpetra::UnderlyingLib lib,
                                                                                                       GlobalOrdinal nx, GlobalOrdinal ny, Scalar alpha, Scalar beta, Scalar sigma0, Scalar sigma1) {
  auto problem = TestHelpers::MultiPhys::BuildTwoFieldProblem<Scalar, LocalOrdinal, GlobalOrdinal, Node>(comm, lib, nx, ny, alpha, beta);
  shiftProblem(problem, sigma0, sigma1);
  return problem;
}

/// Deterministic MultiPhys setup (relaxation smoothers, direct coarse solve, uncoupled aggregation), so that two
/// setups on the same matrices give the same preconditioner up to round-off. Subblock 1 is shallower than subblock 0.
Teuchos::ParameterList reuseList(const std::string& subblockReuseType, bool repartition, bool useMaxLevels = false) {
  Teuchos::ParameterList list;
  list.set("verbosity", "none");
  list.set("combine: useMaxLevels", useMaxLevels);
  list.set("smoother: type", "RELAXATION");
  list.sublist("smoother: params").set("relaxation: type", "Symmetric Gauss-Seidel");
  list.sublist("smoother: params").set("relaxation: sweeps", 1);
  list.set("coarse: type", "KLU2");
  if (repartition) {
    list.set("repartition: enable", true);
    list.set("repartition: use subcommunicators", false);
  }
  for (int i = 0; i < 2; ++i) {
    auto& sub = list.sublist("subblockList" + Teuchos::toString(i));
    sub.set("verbosity", "none");
    sub.set("aggregation: type", "uncoupled");
    sub.set("max levels", 3);
    sub.set("coarse: max size", i == 0 ? 100 : 200);
    sub.set("coarse: type", "none");
    sub.set("reuse: type", subblockReuseType);
    if (repartition) {
      sub.set("repartition: start level", 1);
      sub.set("repartition: min rows per proc", 300);
      sub.set("repartition: partitioner", "zoltan2");
      sub.sublist("repartition: params").set("algorithm", "multijagged");
    }
  }
  return list;
}

/// Relative difference ||A x - B x|| / ||B x|| of two preconditioners applied to the same random vector.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
typename Teuchos::ScalarTraits<Scalar>::magnitudeType applyDifference(const MueLu::MultiPhys<Scalar, LocalOrdinal, GlobalOrdinal, Node>& A,
                                                                      const MueLu::MultiPhys<Scalar, LocalOrdinal, GlobalOrdinal, Node>& B) {
  using STS                = Teuchos::ScalarTraits<Scalar>;
  using MultiVectorFactory = Xpetra::MultiVectorFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  auto X                   = MultiVectorFactory::Build(B.getDomainMap(), 1);
  auto YA                  = MultiVectorFactory::Build(B.getRangeMap(), 1, true);
  auto YB                  = MultiVectorFactory::Build(B.getRangeMap(), 1, true);
  X->setSeed(4242);
  X->randomize();
  A.apply(*X, *YA);
  B.apply(*X, *YB);
  Teuchos::Array<typename STS::magnitudeType> refNorm(1), diffNorm(1);
  YB->norm2(refNorm());
  YA->update(-STS::one(), *YB, STS::one());
  YA->norm2(diffNorm());
  return diffNorm[0] / refNorm[0];
}

/// Number of ranks that own rows of the operator on the given level of a subblock hierarchy.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
int numActiveRanks(MueLu::Hierarchy<Scalar, LocalOrdinal, GlobalOrdinal, Node>& H, int levelId) {
  using Operator = Xpetra::Operator<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  auto A         = H.GetLevel(levelId)->template Get<Teuchos::RCP<Operator>>("A");
  const int mine = (A->getRangeMap()->getLocalNumElements() > 0) ? 1 : 0;
  int active     = 0;
  auto comm      = H.GetLevel(0)->template Get<Teuchos::RCP<Operator>>("A")->getRangeMap()->getComm();
  Teuchos::reduceAll(*comm, Teuchos::REDUCE_SUM, mine, Teuchos::outArg(active));
  return active;
}

/// The repartitioning cases to cover; repartitioning needs Zoltan2 and MPI.
std::vector<bool> repartitionCases() {
  std::vector<bool> cases{false};
#if defined(HAVE_MUELU_ZOLTAN2) && defined(HAVE_MPI)
  cases.push_back(true);
#endif
  return cases;
}

}  // namespace

// The one-argument resetMatrix is correct when the caller updates the subblock matrices in place: after shifting
// every block (and the merged operator) in place, the reset preconditioner matches a fresh MultiPhys built on the
// shifted problem. With repartitioning, the rebuild must still repartition the subblocks.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseInPlaceUpdate, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  auto comm   = Parameters::getDefaultComm();
  auto lib    = Parameters::getLib();
  const GO nx = 60, ny = 60;
  const SC alpha = 0.05, beta = -0.05, sigma0 = 2.0, sigma1 = 0.5;

  for (const bool repartition : repartitionCases()) {
    out << "repartition " << repartition << std::endl;
    auto problem   = TestHelpers::MultiPhys::BuildTwoFieldProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha, beta);
    auto list      = reuseList("none", repartition);
    auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(problem.A, problem.auxMatrices, problem.nullspaces, problem.coords, 2, list));

    shiftProblem(problem, sigma0, sigma1);
    multiPhys->resetMatrix(problem.A);

    auto reference     = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha, beta, sigma0, sigma1);
    auto referenceList = reuseList("none", repartition);
    auto fresh         = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(reference.A, reference.auxMatrices, reference.nullspaces, reference.coords, 2, referenceList));

    const auto diff = applyDifference(*multiPhys, *fresh);
    out << "  ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
    TEST_COMPARE(diff, <=, 1e3 * STS::eps());

    // The full rebuild in resetMatrix keeps the subblock repartitioning, and the user's list is not changed.
    TEST_EQUALITY(list.get<bool>("repartition: enable", false), repartition);
    TEST_EQUALITY(list.sublist("subblockList0").get<bool>("repartition: enable"), repartition);
    if (repartition && comm->getSize() > 1) {
      const int activeReset = numActiveRanks(*multiPhys->subblockHierarchies()[0], 1);
      const int activeFresh = numActiveRanks(*fresh->subblockHierarchies()[0], 1);
      out << "  ranks owning subblock 0, level 1: reset " << activeReset << ", fresh " << activeFresh << std::endl;
      TEST_COMPARE(activeFresh, <, comm->getSize());
      TEST_EQUALITY(activeReset, activeFresh);
    }
  }
}

#define MUELU_ETI_GROUP(SC, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseInPlaceUpdate, SC, LO, GO, Node)

#include <MueLu_ETI_4arg.hpp>

}  // namespace MueLuTests
