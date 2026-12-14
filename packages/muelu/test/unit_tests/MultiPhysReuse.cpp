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
#include <Xpetra_MatrixMatrix.hpp>

#include <array>

#include <MueLu_Hierarchy.hpp>
#include <MueLu_MultiPhys.hpp>

namespace MueLuTests {

namespace {

/// Adds sigma0 to the diagonal of the rows of M with global IDs below field1Offset, and sigma1 to the other rows, in
/// place. A diagonal shift (e.g. a mass term of a new time step) changes the smoothed-aggregation prolongators; scaling
/// a diagonal block uniformly would not, because aggregation and the prolongator damping are scale invariant.
/// The cached max eigenvalue estimate is cleared, since SaPFactory and Chebyshev would otherwise reuse the stale one
/// (as with ReuseXpetraPreconditioner, that is the caller's job for matrices updated in place).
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
/// An empty comboReuseType leaves the top-level "reuse: type" unset. (Not an overload of reuseList: a call with two
/// string literals and a bool would resolve to that one, converting the second literal to bool.)
Teuchos::ParameterList blockReuseList(const std::string& reuseType0, const std::string& reuseType1, bool repartition, bool useMaxLevels = false,
                                      const std::string& comboReuseType = "", bool subcommunicators = false) {
  Teuchos::ParameterList list;
  if (!comboReuseType.empty()) list.set("reuse: type", comboReuseType);
  list.set("verbosity", "none");
  list.set("combine: useMaxLevels", useMaxLevels);
  list.set("smoother: type", "RELAXATION");
  list.sublist("smoother: params").set("relaxation: type", "Symmetric Gauss-Seidel");
  list.sublist("smoother: params").set("relaxation: sweeps", 1);
  list.set("coarse: type", "KLU2");
  if (repartition) {
    list.set("repartition: enable", true);
    // MultiPhys defaults to subcommunicators; leave that default when they are wanted.
    if (!subcommunicators) list.set("repartition: use subcommunicators", false);
  }
  for (int i = 0; i < 2; ++i) {
    auto& sub = list.sublist("subblockList" + Teuchos::toString(i));
    sub.set("verbosity", "none");
    sub.set("aggregation: type", "uncoupled");
    sub.set("aggregation: deterministic", true);  // otherwise the coarse numbering differs between setups on threaded nodes
    sub.set("max levels", 3);
    sub.set("coarse: max size", i == 0 ? 100 : 400);
    sub.set("coarse: type", "none");
    sub.set("reuse: type", i == 0 ? reuseType0 : reuseType1);
    if (repartition) {
      sub.set("repartition: start level", 1);
      sub.set("repartition: min rows per proc", 300);
      sub.set("repartition: partitioner", "zoltan2");
      sub.sublist("repartition: params").set("algorithm", "multijagged");
    }
  }
  return list;
}

Teuchos::ParameterList reuseList(const std::string& subblockReuseType, bool repartition, bool useMaxLevels = false) {
  return blockReuseList(subblockReuseType, subblockReuseType, repartition, useMaxLevels);
}

/// Smoothers of the combined hierarchy to cover. Unlike Gauss-Seidel, Chebyshev uses a max eigenvalue estimate of
/// each level's matrix, and caches it on the matrix, including on the user's combined operator on level 0.
/// Ifpack2's Chebyshev is real-valued only.
template <class Scalar>
std::vector<std::string> comboSmoothers() {
  if (Teuchos::ScalarTraits<Scalar>::isComplex) return {"RELAXATION"};
  return {"RELAXATION", "CHEBYSHEV"};
}

void setComboSmoother(Teuchos::ParameterList& list, const std::string& smoother) {
  if (smoother != "CHEBYSHEV") return;
  list.set("smoother: type", "CHEBYSHEV");
  list.remove("smoother: params");
  list.sublist("smoother: params").set("chebyshev: degree", 2);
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
  // With subcommunicators, ranks that were repartitioned away have no operator on the level.
  const int mine = (!A.is_null() && A->getRangeMap()->getLocalNumElements() > 0) ? 1 : 0;
  int active     = 0;
  auto comm      = H.GetLevel(0)->template Get<Teuchos::RCP<Operator>>("A")->getRangeMap()->getComm();
  Teuchos::reduceAll(*comm, Teuchos::REDUCE_SUM, mine, Teuchos::outArg(active));
  return active;
}

/// ||A - B||_F / ||B||_F
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
typename Teuchos::ScalarTraits<Scalar>::magnitudeType relativeFrobeniusDifference(const Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>& A,
                                                                                  const Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>& B) {
  using STS                                                                 = Teuchos::ScalarTraits<Scalar>;
  Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>> D = Teuchos::null;
  Teuchos::FancyOStream fos(Teuchos::rcpFromRef(std::cout));
  Xpetra::MatrixMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>::TwoMatrixAdd(A, false, STS::one(), B, false, -STS::one(), D, fos);
  if (!D->isFillComplete()) D->fillComplete(B.getDomainMap(), B.getRangeMap());
  return D->getFrobeniusNorm() / B.getFrobeniusNorm();
}

/// A matrix stored as user data (NoFactory), e.g. "Psubblock0", on a level of the combined hierarchy.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>> levelMatrix(MueLu::Hierarchy<Scalar, LocalOrdinal, GlobalOrdinal, Node>& H, int levelId,
                                                                                    const std::string& name) {
  auto level = H.GetLevel(levelId);
  if (!level->IsAvailable(name, MueLu::NoFactory::get())) return Teuchos::null;
  return level->template Get<Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>>>(name, MueLu::NoFactory::get());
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
// shifted problem, also after a full setup again (which must still repartition the subblocks).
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
    for (const auto& smoother : comboSmoothers<SC>()) {
      out << "repartition " << repartition << ", smoother " << smoother << std::endl;
      auto problem = TestHelpers::MultiPhys::BuildTwoFieldProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha, beta);
      auto list    = reuseList("none", repartition);
      setComboSmoother(list, smoother);
      auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(problem.A, problem.auxMatrices, problem.nullspaces, problem.coords, 2, list));

      shiftProblem(problem, sigma0, sigma1);
      multiPhys->resetMatrix(problem.A);

      auto reference     = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha, beta, sigma0, sigma1);
      auto referenceList = reuseList("none", repartition);
      setComboSmoother(referenceList, smoother);
      auto fresh = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(reference.A, reference.auxMatrices, reference.nullspaces, reference.coords, 2, referenceList));

      const auto diff = applyDifference(*multiPhys, *fresh);
      out << "  ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
      TEST_COMPARE(diff, <=, 1e3 * STS::eps());

      // A full setup again (compute without reuse) keeps the subblock repartitioning and doesn't change the user's list.
      multiPhys->compute(false);
      const auto diffFull = applyDifference(*multiPhys, *fresh);
      out << "  after a full setup again: " << diffFull << std::endl;
      TEST_COMPARE(diffFull, <=, 1e3 * STS::eps());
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
}

// Shared settings of the reuse tests: problem P1 is reset to P2, which has other coupling coefficients and shifted
// diagonal blocks, built from new matrix objects.
#define MUELU_MULTIPHYS_REUSE_SETUP                                       \
  auto comm   = Parameters::getDefaultComm();                             \
  auto lib    = Parameters::getLib();                                     \
  const GO nx = 60, ny = 60;                                              \
  const SC alpha1 = 0.05, beta1 = -0.05, alpha2 = 0.2, beta2 = -0.1;      \
  const SC sigma0 = 2.0, sigma1 = 0.5;                                    \
  [[maybe_unused]] auto buildP1 = [&]() {                                 \
    return TestHelpers::MultiPhys::BuildTwoFieldProblem<SC, LO, GO, NO>(  \
        comm, lib, nx, ny, alpha1, beta1);                                \
  };                                                                      \
  [[maybe_unused]] auto buildP2 = [&]() {                                 \
    return buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha2, \
                                               beta2, sigma0, sigma1);    \
  };

// Resetting with new subblock matrices gives the same preconditioner as a fresh MultiPhys on the new problem, for
// the reuse types that keep nothing that depends on the matrix values here: "none", "S" (the subblocks have no
// smoothers) and "tP" (no dropping, so the aggregates only depend on the sparsity pattern).
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseNewBlocks, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  for (const bool repartition : repartitionCases()) {
    std::vector<std::string> reuseTypes{"none", "S"};
    if (!repartition) reuseTypes.push_back("tP");  // "tP" requires "repartition: rebalance P and R" = false
    for (const auto& reuseType : reuseTypes)
      for (const auto& smoother : comboSmoothers<SC>()) {
        out << "repartition " << repartition << ", reuse type " << reuseType << ", smoother " << smoother << std::endl;
        auto p1   = buildP1();
        auto list = reuseList(reuseType, repartition);
        setComboSmoother(list, smoother);
        auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));

        auto p2 = buildP2();
        multiPhys->resetMatrix(p2.A, p2.auxMatrices);

        auto freshList = reuseList(reuseType, repartition);
        setComboSmoother(freshList, smoother);
        auto fresh = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p2.A, p2.auxMatrices, p2.nullspaces, p2.coords, 2, freshList));

        const auto diff = applyDifference(*multiPhys, *fresh);
        out << "  ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
        TEST_COMPARE(diff, <=, 1e3 * STS::eps());

        if (reuseType == "none") {
          // Negative check, not asserted: the one-argument resetMatrix keeps using the P1 subblock matrices, so the
          // subblock prolongators and "Operatorsubblock<i>" are stale (relative difference ~1e-3).
          auto oldList = reuseList(reuseType, repartition);
          setComboSmoother(oldList, smoother);
          auto oldMultiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, oldList));
          oldMultiPhys->resetMatrix(p2.A);
          out << "  one-argument resetMatrix with new subblock objects (stale): " << applyDifference(*oldMultiPhys, *fresh) << std::endl;
        }
      }
  }
}

// Subblock reuse types that keep P ("RP", "RAP", "full", and "RAP" mixed with "none" on the other subblock): the kept
// subblock prolongators are copied to the combined hierarchy as the same objects, the subblock operators follow the
// reuse type ("RAP" and "full" keep them, "RP" recomputes them in place, "none" rebuilds them), the combined
// prolongator is kept if every subblock keeps its prolongator, and the combined coarse operator is recomputed.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseSubblockKeepsP, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  for (const bool repartition : repartitionCases()) {
    std::vector<std::array<std::string, 2>> cases{{"RAP", "RAP"}, {"full", "full"}, {"RAP", "none"}};
    if (!repartition) cases.push_back({"RP", "RP"});  // "RP" requires "repartition: rebalance P and R" = false
    for (const auto& reuseTypes : cases) {
      out << "repartition " << repartition << ", reuse types " << reuseTypes[0] << ", " << reuseTypes[1] << std::endl;
      auto p1             = buildP1();
      auto list           = blockReuseList(reuseTypes[0], reuseTypes[1], repartition);
      auto multiPhys      = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
      auto H              = multiPhys->multiphysicsHierarchy();
      const int numLevels = H->GetNumLevels();
      TEST_COMPARE(numLevels, >=, 2);

      std::vector<std::array<RCP<Matrix>, 2>> oldP(numLevels), oldOp(numLevels);
      for (int l = 0; l < numLevels; ++l)
        for (int i = 0; i < 2; ++i) {
          oldP[l][i]  = levelMatrix(*H, l, "Psubblock" + Teuchos::toString(i));
          oldOp[l][i] = levelMatrix(*H, l, "Operatorsubblock" + Teuchos::toString(i));
        }
      std::vector<RCP<Matrix>> oldComboP(numLevels);
      for (int l = 1; l < numLevels; ++l) oldComboP[l] = levelMatrix(*H, l, "P");
      // RAP reuse recomputes the combined coarse operator in the same object, so keep its norm.
      const auto oldAcNorm = levelMatrix(*H, 1, "A")->getFrobeniusNorm();

      auto p2 = buildP2();
      multiPhys->resetMatrix(p2.A, p2.auxMatrices);
      TEST_EQUALITY(multiPhys->multiphysicsHierarchy().get(), H.get());
      TEST_EQUALITY(H->GetNumLevels(), numLevels);
      if (H->GetNumLevels() != numLevels) continue;

      for (int i = 0; i < 2; ++i) {
        const std::string& reuseType = reuseTypes[i];
        TEST_EQUALITY(levelMatrix(*H, 0, "Operatorsubblock" + Teuchos::toString(i)).get(), p2.auxMatrices[i].get());
        for (int l = 1; l < numLevels; ++l) {
          auto P  = levelMatrix(*H, l, "Psubblock" + Teuchos::toString(i));
          auto Op = levelMatrix(*H, l, "Operatorsubblock" + Teuchos::toString(i));
          TEST_ASSERT(!P.is_null() && !Op.is_null());
          if (P.is_null() || Op.is_null()) continue;
          // Galerkin product of this level's subblock prolongator with the previous level's (new) subblock operator.
          auto prevOp       = levelMatrix(*H, l - 1, "Operatorsubblock" + Teuchos::toString(i));
          auto AP           = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*prevOp, false, *P, false, out);
          auto PtAP         = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P, true, *AP, false, out);
          const auto galErr = relativeFrobeniusDifference(*Op, *PtAP);
          out << "  level " << l << ", subblock " << i << ": P kept " << (P.get() == oldP[l][i].get()) << ", operator object kept "
              << (Op.get() == oldOp[l][i].get()) << ", ||Op - P^T Op_prev P||_F / ||P^T Op_prev P||_F = " << galErr << std::endl;
          if (reuseType == "none") {
            TEST_INEQUALITY(P.get(), oldP[l][i].get());
            TEST_INEQUALITY(Op.get(), oldOp[l][i].get());
            TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
          } else {
            TEST_EQUALITY(P.get(), oldP[l][i].get());
            if (reuseType == "RAP" || reuseType == "full") {
              // "RAP" and "full" keep the subblock coarse operators of the old matrix.
              TEST_EQUALITY(Op.get(), oldOp[l][i].get());
              TEST_COMPARE(galErr, >, 1e-3);
            } else {
              // "RP" recomputes them (in the kept matrix object) from the new matrix.
              TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
            }
          }
        }
      }

      // The combined prolongator is kept exactly when every subblock keeps its prolongator; the combined coarse
      // operator is recomputed from the new combined operator either way.
      const bool keepComboP = reuseTypes[0] != "none" && reuseTypes[1] != "none";
      for (int l = 1; l < numLevels; ++l) {
        auto comboP = levelMatrix(*H, l, "P");
        out << "  level " << l << ": combined prolongator kept " << (comboP.get() == oldComboP[l].get()) << std::endl;
        if (keepComboP) {
          TEST_EQUALITY(comboP.get(), oldComboP[l].get());
        } else {
          TEST_INEQUALITY(comboP.get(), oldComboP[l].get());
        }
      }
      auto Ac = levelMatrix(*H, 1, "A");
      TEST_ASSERT(!Ac.is_null());
      if (!Ac.is_null()) {
        const auto acChange = std::abs(Ac->getFrobeniusNorm() - oldAcNorm) / oldAcNorm;
        out << "  relative change of the norm of the combined level-1 operator " << acChange << std::endl;
        TEST_COMPARE(acChange, >, 1e-3);
      }

      // A rebuilt ("none") subblock matches the one of a fresh MultiPhys on the new problem.
      if (reuseTypes[1] == "none") {
        auto freshList   = blockReuseList(reuseTypes[0], reuseTypes[1], repartition);
        auto fresh       = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p2.A, p2.auxMatrices, p2.nullspaces, p2.coords, 2, freshList));
        auto P           = levelMatrix(*H, 1, "Psubblock1");
        auto freshP      = levelMatrix(*fresh->multiphysicsHierarchy(), 1, "Psubblock1");
        const auto pDiff = relativeFrobeniusDifference(*P, *freshP);
        out << "  rebuilt subblock 1 prolongator vs fresh: " << pDiff << std::endl;
        TEST_COMPARE(pDiff, <=, 1e3 * STS::eps());
      }
    }
  }
}

// After a reset, the combined coarse operator is the Galerkin product P^T A2 P of the new combined operator with the
// combined prolongator of that level.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseComboRefreshed, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  for (const bool repartition : repartitionCases()) {
    std::vector<std::string> reuseTypes{"RAP", "full", "none"};
    if (!repartition) {
      reuseTypes.push_back("RP");
      reuseTypes.push_back("tP");
    }
    for (const auto& reuseType : reuseTypes) {
      out << "repartition " << repartition << ", reuse type " << reuseType << std::endl;
      auto p1        = buildP1();
      auto list      = reuseList(reuseType, repartition);
      auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));

      auto p2 = buildP2();
      multiPhys->resetMatrix(p2.A, p2.auxMatrices);

      auto H  = multiPhys->multiphysicsHierarchy();
      auto P  = levelMatrix(*H, 1, "P");
      auto Ac = levelMatrix(*H, 1, "A");
      TEST_ASSERT(!P.is_null() && !Ac.is_null());
      if (P.is_null() || Ac.is_null()) continue;
      TEST_EQUALITY(levelMatrix(*H, 0, "A").get(), p2.A.get());

      auto AP        = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*p2.A, false, *P, false, out);
      auto PtAP      = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P, true, *AP, false, out);
      const auto err = relativeFrobeniusDifference(*Ac, *PtAP);
      out << "  ||A_1 - P^T A2 P||_F / ||P^T A2 P||_F = " << err << std::endl;
      TEST_COMPARE(err, <=, 1e4 * STS::eps());
    }
  }
}

// "combine: useMaxLevels": the shallower subblock's coarsest operator, copied to the deeper levels of the combined
// hierarchy, is refreshed by a reset.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseUseMaxLevels, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  for (const bool repartition : repartitionCases()) {
    // "none" subblocks with top-level "S", so the reuse path runs, and "RP".
    std::vector<std::array<std::string, 2>> cases{{"none", "S"}};
    if (!repartition) cases.push_back({"RP", ""});
    for (const auto& reuseCase : cases) {
      out << "repartition " << repartition << ", subblock reuse type " << reuseCase[0] << ", top-level reuse type '" << reuseCase[1] << "'" << std::endl;
      auto p1              = buildP1();
      auto list            = blockReuseList(reuseCase[0], reuseCase[0], repartition, true, reuseCase[1]);
      auto multiPhys       = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
      auto H               = multiPhys->multiphysicsHierarchy();
      auto H1              = multiPhys->subblockHierarchies()[1];
      const int numLevels  = H->GetNumLevels();
      const int numLevels1 = H1->GetNumLevels();
      out << "  combined levels " << numLevels << ", subblock 1 levels " << numLevels1 << std::endl;
      TEST_COMPARE(numLevels1, <, numLevels);
      if (numLevels1 >= numLevels) continue;

      std::vector<RCP<Matrix>> oldOp(numLevels);
      for (int l = numLevels1; l < numLevels; ++l) oldOp[l] = levelMatrix(*H, l, "Operatorsubblock1");

      auto p2 = buildP2();
      multiPhys->resetMatrix(p2.A, p2.auxMatrices);
      H  = multiPhys->multiphysicsHierarchy();
      H1 = multiPhys->subblockHierarchies()[1];
      TEST_EQUALITY(H->GetNumLevels(), numLevels);
      TEST_EQUALITY(H1->GetNumLevels(), numLevels1);
      if (H->GetNumLevels() != numLevels || H1->GetNumLevels() != numLevels1) continue;

      // The coarsest subblock 1 operator is the Galerkin product with the new matrix. "RP" recomputes it in the kept
      // matrix object, "none" builds a new one.
      auto coarsest     = H1->GetLevel(numLevels1 - 1)->template Get<RCP<Matrix>>("A");
      auto P1           = H1->GetLevel(numLevels1 - 1)->template Get<RCP<Matrix>>("P");
      auto AP           = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*p2.auxMatrices[1], false, *P1, false, out);
      auto PtAP         = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P1, true, *AP, false, out);
      const auto galErr = relativeFrobeniusDifference(*coarsest, *PtAP);
      out << "  coarsest subblock 1 operator: ||A_c - P^T A2_11 P||_F / ||P^T A2_11 P||_F = " << galErr << std::endl;
      TEST_EQUALITY(numLevels1, 2);  // so that the Galerkin product above is with the fine matrix
      TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
      for (int l = numLevels1; l < numLevels; ++l) {
        auto Op = levelMatrix(*H, l, "Operatorsubblock1");
        out << "  level " << l << ": copied subblock 1 operator is the coarsest one " << (Op.get() == coarsest.get())
            << ", same object as before the reset " << (Op.get() == oldOp[l].get()) << std::endl;
        TEST_EQUALITY(Op.get(), coarsest.get());
        if (reuseCase[0] == "none") TEST_INEQUALITY(Op.get(), oldOp[l].get());
      }
    }
  }
}

// Top-level "reuse: type": "S" keeps the smoothers of the combined hierarchy, while its operators are recomputed.
// Other values are ignored (with a warning); they belong in the subblock lists.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseComboSmoothers, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  {
    out << "top-level reuse type S" << std::endl;
    auto p1          = buildP1();
    auto list        = blockReuseList("none", "none", false, false, "S");
    auto multiPhys   = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
    auto H           = multiPhys->multiphysicsHierarchy();
    auto oldSmoother = H->GetLevel(0)->template Get<RCP<SmootherBase>>("PreSmoother");
    auto oldAc       = levelMatrix(*H, 1, "A");

    auto p2 = buildP2();
    multiPhys->resetMatrix(p2.A, p2.auxMatrices);
    TEST_EQUALITY(multiPhys->multiphysicsHierarchy().get(), H.get());
    TEST_EQUALITY(H->GetLevel(0)->template Get<RCP<SmootherBase>>("PreSmoother").get(), oldSmoother.get());
    auto Ac = levelMatrix(*H, 1, "A");
    TEST_COMPARE(relativeFrobeniusDifference(*Ac, *oldAc), >, 1e-3);
  }

  {
    // Were it honored, the combined hierarchy would keep its prolongator and coarse operators although the "none"
    // subblocks rebuild theirs, and differ from a fresh setup.
    out << "top-level reuse type RAP (ignored)" << std::endl;
    auto p1        = buildP1();
    auto list      = blockReuseList("none", "none", false, false, "RAP");
    auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));

    auto p2 = buildP2();
    multiPhys->resetMatrix(p2.A, p2.auxMatrices);
    auto freshList  = blockReuseList("none", "none", false);
    auto fresh      = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p2.A, p2.auxMatrices, p2.nullspaces, p2.coords, 2, freshList));
    const auto diff = applyDifference(*multiPhys, *fresh);
    out << "  ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
    TEST_COMPARE(diff, <=, 1e3 * STS::eps());
  }
}

// The two-argument resetMatrix needs one matrix per subblock.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseResetMatrixChecks, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  MUELU_MULTIPHYS_REUSE_SETUP;

  auto p1        = buildP1();
  auto list      = reuseList("RAP", false);
  auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));

  Teuchos::ArrayRCP<RCP<Matrix>> oneBlock(1);
  oneBlock[0] = p1.auxMatrices[0];
  TEST_THROW(multiPhys->resetMatrix(p1.A, oneBlock), MueLu::Exceptions::RuntimeError);
}

// Several resets in a row, with the MultiPhys default "repartition: use subcommunicators" = true (ranks drop out of
// the coarse subblock levels), and a reset with ComputePrec = false followed by compute(true). After every reset, a
// reuse type that keeps nothing value dependent here ("S", "tP") matches a fresh MultiPhys, and a type that keeps P
// ("RAP", "RP") gives a combined coarse operator that is the Galerkin product with the new combined operator.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseRepeatedResets, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  struct Step {
    SC alpha, beta, sigma0, sigma1;
  };
  const std::vector<Step> steps{{alpha2, beta2, sigma0, sigma1}, {SC(0.1), SC(0.3), SC(0.5), SC(3.0)}, {alpha1, beta1, SC(1.0), SC(1.0)}};

  std::vector<bool> subcommCases{false};
#if defined(HAVE_MUELU_ZOLTAN2) && defined(HAVE_MPI)
  subcommCases.push_back(true);
#endif
  for (const bool subcommunicators : subcommCases) {
    const bool repartition = subcommunicators;
    std::vector<std::string> reuseTypes{"S", "RAP"};
    if (!repartition) {  // "tP" and "RP" require "repartition: rebalance P and R" = false
      reuseTypes.push_back("tP");
      reuseTypes.push_back("RP");
    }
    for (const auto& reuseType : reuseTypes) {
      out << "subcommunicators " << subcommunicators << ", reuse type " << reuseType << std::endl;
      auto p1        = buildP1();
      auto list      = blockReuseList(reuseType, reuseType, repartition, false, "", subcommunicators);
      auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
      auto H         = multiPhys->multiphysicsHierarchy();
      if (subcommunicators && comm->getSize() > 1) {
        const int active = numActiveRanks(*multiPhys->subblockHierarchies()[0], 1);
        out << "  subblock 0, level 1 lives on " << active << " of " << comm->getSize() << " ranks" << std::endl;
        TEST_COMPARE(active, <, comm->getSize());
      }

      for (size_t k = 0; k < steps.size(); ++k) {
        const auto& st = steps[k];
        auto pk        = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, st.alpha, st.beta, st.sigma0, st.sigma1);
        if (k == 1) {
          // Store the new matrices first, set up later.
          multiPhys->resetMatrix(pk.A, pk.auxMatrices, false);
          multiPhys->compute(true);
        } else
          multiPhys->resetMatrix(pk.A, pk.auxMatrices);
        TEST_EQUALITY(multiPhys->multiphysicsHierarchy().get(), H.get());

        if (reuseType == "S" || reuseType == "tP") {
          auto freshList  = blockReuseList(reuseType, reuseType, repartition, false, "", subcommunicators);
          auto fresh      = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(pk.A, pk.auxMatrices, pk.nullspaces, pk.coords, 2, freshList));
          const auto diff = applyDifference(*multiPhys, *fresh);
          out << "  reset " << k + 1 << ": ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
          TEST_COMPARE(diff, <=, 1e3 * STS::eps());
        } else {
          auto P  = levelMatrix(*H, 1, "P");
          auto Ac = levelMatrix(*H, 1, "A");
          TEST_ASSERT(!P.is_null() && !Ac.is_null());
          if (P.is_null() || Ac.is_null()) continue;
          auto AP        = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*pk.A, false, *P, false, out);
          auto PtAP      = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P, true, *AP, false, out);
          const auto err = relativeFrobeniusDifference(*Ac, *PtAP);
          out << "  reset " << k + 1 << ": ||A_1 - P^T A P||_F / ||P^T A P||_F = " << err << std::endl;
          TEST_COMPARE(err, <=, 1e4 * STS::eps());
        }
      }
    }
  }
}

// A reset that changes the number of levels of a subblock hierarchy rebuilds the combined hierarchy. Subblock 1 drops
// connections weaker than 0.2 relative to the diagonal: Laplacian entries are 1/4 of the diagonal, so it coarsens to
// 2 levels, but after adding 3 to its diagonal they are 1/7, all connections are dropped, aggregation stagnates and
// it runs to its 3 max levels. Subblock 0 reuses with "RAP", so the reuse path runs and keeps its prolongators.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseLevelCountChange, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  for (const bool repartition : repartitionCases()) {
    out << "repartition " << repartition << std::endl;
    auto p1   = buildP1();
    auto list = blockReuseList("RAP", "none", repartition);
    list.sublist("subblockList1").set("aggregation: drop tol", 0.2);
    list.sublist("subblockList1").set("aggregation: dropping may create Dirichlet", false);
    auto multiPhys          = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
    auto H                  = multiPhys->multiphysicsHierarchy();
    auto H0                 = multiPhys->subblockHierarchies()[0];
    const int oldNumLevels1 = multiPhys->subblockHierarchies()[1]->GetGlobalNumLevels();
    const int oldNumLevels  = H->GetGlobalNumLevels();
    auto oldP0              = levelMatrix(*H, 1, "Psubblock0");
    out << "  before: combined levels " << oldNumLevels << ", subblock 1 levels " << oldNumLevels1 << std::endl;
    TEST_EQUALITY(oldNumLevels1, 2);
    TEST_EQUALITY(oldNumLevels, 2);

    auto p2 = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha2, beta2, sigma0, SC(3.0));
    multiPhys->resetMatrix(p2.A, p2.auxMatrices);

    auto newH               = multiPhys->multiphysicsHierarchy();
    const int newNumLevels1 = multiPhys->subblockHierarchies()[1]->GetGlobalNumLevels();
    const int newNumLevels  = newH->GetGlobalNumLevels();
    out << "  after: combined levels " << newNumLevels << ", subblock 1 levels " << newNumLevels1 << ", new combined hierarchy "
        << (newH.get() != H.get()) << std::endl;
    TEST_EQUALITY(newNumLevels1, 3);
    TEST_EQUALITY(newNumLevels, 3);
    // The combined hierarchy was rebuilt; subblock 0 was still set up again with reuse.
    TEST_INEQUALITY(newH.get(), H.get());
    TEST_EQUALITY(multiPhys->subblockHierarchies()[0].get(), H0.get());
    TEST_EQUALITY(levelMatrix(*newH, 1, "Psubblock0").get(), oldP0.get());

    // Every combined coarse operator is the Galerkin product with the new combined operator.
    for (int l = 1; l < newH->GetNumLevels(); ++l) {
      auto Afine = levelMatrix(*newH, l - 1, "A");
      auto P     = levelMatrix(*newH, l, "P");
      auto Ac    = levelMatrix(*newH, l, "A");
      TEST_ASSERT(!Afine.is_null() && !P.is_null() && !Ac.is_null());
      if (Afine.is_null() || P.is_null() || Ac.is_null()) continue;
      auto AP        = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*Afine, false, *P, false, out);
      auto PtAP      = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P, true, *AP, false, out);
      const auto err = relativeFrobeniusDifference(*Ac, *PtAP);
      out << "  level " << l << ": ||A_c - P^T A P||_F / ||P^T A P||_F = " << err << std::endl;
      TEST_COMPARE(err, <=, 1e4 * STS::eps());
    }
    TEST_EQUALITY(levelMatrix(*newH, 0, "A").get(), p2.A.get());
  }
}

// Changing a subblock list's "reuse: type" between resets takes effect at the next full setup only, as for a single
// hierarchy. Here subblock 0 goes from "RP" to "none": until compute(false), subblock 0 and the combined prolongator are
// still kept; after it, a reset rebuilds them and matches a fresh MultiPhys with the new reuse types.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseTypeChange, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  auto p1        = buildP1();
  auto list      = blockReuseList("RP", "RP", false);
  auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
  // The same setup without the change of the list.
  auto unchangedList = blockReuseList("RP", "RP", false);
  auto unchanged     = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, unchangedList));
  auto H             = multiPhys->multiphysicsHierarchy();
  auto oldP0         = levelMatrix(*H, 1, "Psubblock0");
  auto oldComboP     = levelMatrix(*H, 1, "P");

  list.sublist("subblockList0").set("reuse: type", "none");
  auto p2 = buildP2();
  multiPhys->resetMatrix(p2.A, p2.auxMatrices);
  unchanged->resetMatrix(p2.A, p2.auxMatrices);
  TEST_EQUALITY(levelMatrix(*H, 1, "Psubblock0").get(), oldP0.get());
  TEST_EQUALITY(levelMatrix(*H, 1, "P").get(), oldComboP.get());
  const auto diffUnchanged = applyDifference(*multiPhys, *unchanged);
  out << "before the full setup, vs the unchanged list: " << diffUnchanged << std::endl;
  TEST_COMPARE(diffUnchanged, <=, 1e3 * STS::eps());

  multiPhys->compute(false);
  H         = multiPhys->multiphysicsHierarchy();
  oldP0     = levelMatrix(*H, 1, "Psubblock0");
  oldComboP = levelMatrix(*H, 1, "P");
  auto p3   = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, SC(0.1), SC(0.3), SC(0.5), SC(3.0));
  multiPhys->resetMatrix(p3.A, p3.auxMatrices);
  TEST_INEQUALITY(levelMatrix(*H, 1, "Psubblock0").get(), oldP0.get());
  TEST_INEQUALITY(levelMatrix(*H, 1, "P").get(), oldComboP.get());
  auto freshList   = blockReuseList("none", "RP", false);
  auto fresh       = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p3.A, p3.auxMatrices, p3.nullspaces, p3.coords, 2, freshList));
  auto P0          = levelMatrix(*H, 1, "Psubblock0");
  auto freshP0     = levelMatrix(*fresh->multiphysicsHierarchy(), 1, "Psubblock0");
  const auto pDiff = relativeFrobeniusDifference(*P0, *freshP0);
  out << "after the full setup, rebuilt subblock 0 prolongator vs fresh: " << pDiff << std::endl;
  TEST_COMPARE(pDiff, <=, 1e3 * STS::eps());
}

#define MUELU_ETI_GROUP(SC, LO, GO, Node)                                                   \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseInPlaceUpdate, SC, LO, GO, Node)     \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseNewBlocks, SC, LO, GO, Node)         \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseSubblockKeepsP, SC, LO, GO, Node)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseComboRefreshed, SC, LO, GO, Node)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseUseMaxLevels, SC, LO, GO, Node)      \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseComboSmoothers, SC, LO, GO, Node)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseResetMatrixChecks, SC, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseRepeatedResets, SC, LO, GO, Node)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseLevelCountChange, SC, LO, GO, Node)  \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseTypeChange, SC, LO, GO, Node)

#include <MueLu_ETI_4arg.hpp>

}  // namespace MueLuTests
