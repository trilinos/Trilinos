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

/// Chebyshev smoothing of the combined hierarchy. Unlike Gauss-Seidel, Chebyshev uses a max eigenvalue estimate of
/// each level's matrix, and caches it on the matrix, including on the user's combined operator on level 0.
void setChebyshevSmoother(Teuchos::ParameterList& list) {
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

/// Whether to cover repartitioning: it needs Zoltan2 and MPI, and does nothing on a single rank.
bool canRepartition([[maybe_unused]] const Teuchos::Comm<int>& comm) {
#if defined(HAVE_MUELU_ZOLTAN2) && defined(HAVE_MPI)
  return comm.getSize() > 1;
#else
  return false;
#endif
}

}  // namespace

// The one-argument resetMatrix is correct when the caller updates the subblock matrices in place: after shifting
// every block (and the merged operator) in place, the reset preconditioner matches a fresh MultiPhys built on the
// shifted problem, also after a full setup again, which still repartitions the subblocks and doesn't change the user's
// list. The combined smoother is Chebyshev, whose max eigenvalue estimate is cached on the combined operator, so the
// reset must not use the estimate of the matrix before the update.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseInPlaceUpdate, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS = Teuchos::ScalarTraits<SC>;

  auto comm   = Parameters::getDefaultComm();
  auto lib    = Parameters::getLib();
  const GO nx = 60, ny = 60;
  const SC alpha = 0.05, beta = -0.05, sigma0 = 2.0, sigma1 = 0.5;

  const bool repartition = canRepartition(*comm);
  out << "repartition " << repartition << std::endl;
  auto problem = TestHelpers::MultiPhys::BuildTwoFieldProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha, beta);
  auto list    = blockReuseList("none", "none", repartition);
  setChebyshevSmoother(list);
  auto multiPhys = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(problem.A, problem.auxMatrices, problem.nullspaces, problem.coords, 2, list));

  shiftProblem(problem, sigma0, sigma1);
  multiPhys->resetMatrix(problem.A);

  auto reference     = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha, beta, sigma0, sigma1);
  auto referenceList = blockReuseList("none", "none", repartition);
  setChebyshevSmoother(referenceList);
  auto fresh = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(reference.A, reference.auxMatrices, reference.nullspaces, reference.coords, 2, referenceList));

  const auto diff = applyDifference(*multiPhys, *fresh);
  out << "  ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
  TEST_COMPARE(diff, <=, 1e3 * STS::eps());

  // A full setup again (compute without reuse).
  multiPhys->compute(false);
  const auto diffFull = applyDifference(*multiPhys, *fresh);
  out << "  after a full setup again: " << diffFull << std::endl;
  TEST_COMPARE(diffFull, <=, 1e3 * STS::eps());
  TEST_EQUALITY(list.get<bool>("repartition: enable", false), repartition);
  TEST_EQUALITY(list.sublist("subblockList0").get<bool>("repartition: enable", false), repartition);
  if (repartition) {
    const int activeReset = numActiveRanks(*multiPhys->subblockHierarchies()[0], 1);
    const int activeFresh = numActiveRanks(*fresh->subblockHierarchies()[0], 1);
    out << "  ranks owning subblock 0, level 1: reset " << activeReset << ", fresh " << activeFresh << std::endl;
    TEST_COMPARE(activeFresh, <, comm->getSize());
    TEST_EQUALITY(activeReset, activeFresh);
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

// Resets with new matrix objects (the two-argument resetMatrix), in three cases that together cover the decisions of
// MultiPhys: rebuilding a "none" subblock or reusing the others, keeping the combined prolongator exactly when every
// subblock keeps its prolongator ("RP", "RAP", "full"), recopying the subblock data to the combined hierarchy, the
// deferred setup (ComputePrec = false, then compute(true)), "combine: useMaxLevels", the top-level "reuse: type",
// a change of a subblock reuse type, and repartitioning with subcommunicators. After every reset:
// - the combined hierarchy is the same object on the new combined operator, its coarse operators are the Galerkin
//   products with the new combined operator, and its prolongators are kept exactly when every subblock keeps its own;
// - a subblock that keeps its prolongator copies it to the combined hierarchy as the same object, and its coarse
//   operators follow the reuse type ("RAP" and "full" keep the old ones, "RP" recomputes them); "none" rebuilds both,
//   and "S" recomputes them from the new subblock matrix;
// - on the combined levels below a shallower subblock, its copied coarsest operator is the current one.
// The subblock checks are skipped with subcommunicators, where ranks drop out of the coarse subblock levels.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(MultiPhys, ReuseResets, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using STS       = Teuchos::ScalarTraits<SC>;
  using MultiPhys = MueLu::MultiPhys<SC, LO, GO, NO>;

  MUELU_MULTIPHYS_REUSE_SETUP;

  auto p1        = buildP1();
  auto p2        = buildP2();
  auto p3        = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, SC(0.1), SC(0.3), SC(0.5), SC(3.0));
  using Problem  = decltype(p1);
  auto keepsP    = [](const std::string& reuseType) { return reuseType == "RP" || reuseType == "RAP" || reuseType == "full"; };
  auto blockName = [](const std::string& what, int i) { return what + "subblock" + Teuchos::toString(i); };

  // What a reset may keep or must replace.
  struct Snapshot {
    RCP<Hierarchy> H;
    std::vector<std::array<RCP<Matrix>, 2>> P, Op;
    std::vector<RCP<Matrix>> comboP;
    RCP<SmootherBase> smoother;
  };
  auto snapshot = [&](MultiPhys& multiPhys, bool subblocks) {
    Snapshot s;
    s.H                 = multiPhys.multiphysicsHierarchy();
    const int numLevels = s.H->GetNumLevels();
    s.P.resize(numLevels);
    s.Op.resize(numLevels);
    s.comboP.resize(numLevels);
    for (int l = 0; l < numLevels; ++l) {
      for (int i = 0; i < 2 && subblocks; ++i) {
        s.P[l][i]  = levelMatrix(*s.H, l, blockName("P", i));
        s.Op[l][i] = levelMatrix(*s.H, l, blockName("Operator", i));
      }
      if (l > 0) s.comboP[l] = levelMatrix(*s.H, l, "P");
    }
    s.smoother = s.H->GetLevel(0)->template Get<RCP<SmootherBase>>("PreSmoother");
    return s;
  };

  auto checkReset = [&](MultiPhys& multiPhys, const Snapshot& before, const Problem& pk, const std::array<std::string, 2>& types, bool subblocks,
                        bool keptSmoothers) {
    auto H              = multiPhys.multiphysicsHierarchy();
    const int numLevels = before.comboP.size();
    TEST_EQUALITY(H.get(), before.H.get());
    TEST_EQUALITY(H->GetNumLevels(), numLevels);
    if (H.get() != before.H.get() || H->GetNumLevels() != numLevels) return;
    TEST_EQUALITY(levelMatrix(*H, 0, "A").get(), pk.A.get());

    for (int i = 0; i < 2 && subblocks; ++i) {
      const std::string& reuseType = types[i];
      auto Hi                      = multiPhys.subblockHierarchies()[i];
      const int numLevelsBlk       = std::min(Hi->GetNumLevels(), numLevels);
      TEST_EQUALITY(levelMatrix(*H, 0, blockName("Operator", i)).get(), pk.auxMatrices[i].get());
      for (int l = 1; l < numLevelsBlk; ++l) {
        auto P  = levelMatrix(*H, l, blockName("P", i));
        auto Op = levelMatrix(*H, l, blockName("Operator", i));
        TEST_ASSERT(!P.is_null() && !Op.is_null());
        if (P.is_null() || Op.is_null()) continue;
        // Galerkin product of this level's subblock prolongator with the previous level's (new) subblock operator.
        auto prevOp       = levelMatrix(*H, l - 1, blockName("Operator", i));
        auto AP           = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*prevOp, false, *P, false, out);
        auto PtAP         = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P, true, *AP, false, out);
        const auto galErr = relativeFrobeniusDifference(*Op, *PtAP);
        out << "  level " << l << ", subblock " << i << " (" << reuseType << "): P kept " << (P.get() == before.P[l][i].get()) << ", operator object kept "
            << (Op.get() == before.Op[l][i].get()) << ", ||Op - P^T Op_prev P||_F / ||P^T Op_prev P||_F = " << galErr << std::endl;
        if (reuseType == "none") {
          TEST_INEQUALITY(P.get(), before.P[l][i].get());
          TEST_INEQUALITY(Op.get(), before.Op[l][i].get());
          TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
        } else if (!keepsP(reuseType)) {
          TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
        } else {
          TEST_EQUALITY(P.get(), before.P[l][i].get());
          if (reuseType == "RAP" || reuseType == "full") {
            // "RAP" and "full" keep the subblock coarse operators of the previous setup: stale on level 1, and still
            // the Galerkin products of each other below it.
            TEST_EQUALITY(Op.get(), before.Op[l][i].get());
            if (l == 1) {
              TEST_COMPARE(galErr, >, 1e-3);
            } else {
              TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
            }
          } else {
            // "RP" recomputes them (in the kept matrix object) from the new matrix.
            TEST_COMPARE(galErr, <=, 1e4 * STS::eps());
          }
        }
      }
      // "combine: useMaxLevels" copies the coarsest operator of a shallower subblock to the deeper combined levels.
      for (int l = numLevelsBlk; l < numLevels; ++l) {
        auto coarsest = Hi->GetLevel(numLevelsBlk - 1)->template Get<RCP<Matrix>>("A");
        auto Op       = levelMatrix(*H, l, blockName("Operator", i));
        out << "  level " << l << ", subblock " << i << ": copied coarsest operator current " << (Op.get() == coarsest.get()) << std::endl;
        TEST_EQUALITY(Op.get(), coarsest.get());
        if (reuseType == "none") TEST_INEQUALITY(Op.get(), before.Op[l][i].get());
      }
    }

    const bool keepComboP = keepsP(types[0]) && keepsP(types[1]);
    for (int l = 1; l < numLevels; ++l) {
      auto Afine = levelMatrix(*H, l - 1, "A");
      auto P     = levelMatrix(*H, l, "P");
      auto Ac    = levelMatrix(*H, l, "A");
      TEST_ASSERT(!Afine.is_null() && !P.is_null() && !Ac.is_null());
      if (Afine.is_null() || P.is_null() || Ac.is_null()) continue;
      auto AP        = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*Afine, false, *P, false, out);
      auto PtAP      = Xpetra::MatrixMatrix<SC, LO, GO, NO>::Multiply(*P, true, *AP, false, out);
      const auto err = relativeFrobeniusDifference(*Ac, *PtAP);
      out << "  level " << l << ": combined prolongator kept " << (P.get() == before.comboP[l].get()) << ", ||A_c - P^T A P||_F / ||P^T A P||_F = " << err << std::endl;
      if (keepComboP) {
        TEST_EQUALITY(P.get(), before.comboP[l].get());
      } else {
        TEST_INEQUALITY(P.get(), before.comboP[l].get());
      }
      TEST_COMPARE(err, <=, 1e4 * STS::eps());
    }
    if (keptSmoothers) TEST_EQUALITY(H->GetLevel(0)->template Get<RCP<SmootherBase>>("PreSmoother").get(), before.smoother.get());
  };

  {
    // A rebuilt and a reused subblock; with "combine: useMaxLevels", subblock 1 is shallower, so its coarsest operator
    // is copied. The top-level "S" keeps the combined smoothers. The second reset is deferred.
    out << "case 1: subblock reuse types RAP, none; combine: useMaxLevels; top-level reuse type S" << std::endl;
    auto list      = blockReuseList("RAP", "none", false, true, "S");
    auto multiPhys = rcp(new MultiPhys(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
    TEST_COMPARE(multiPhys->subblockHierarchies()[1]->GetNumLevels(), <, multiPhys->multiphysicsHierarchy()->GetNumLevels());
    for (int k = 0; k < 2; ++k) {
      const Problem& pk = (k == 0) ? p2 : p3;
      auto before       = snapshot(*multiPhys, true);
      if (k == 0) {
        out << " reset" << std::endl;
        multiPhys->resetMatrix(pk.A, pk.auxMatrices);
      } else {
        out << " deferred reset" << std::endl;
        multiPhys->resetMatrix(pk.A, pk.auxMatrices, false);
        multiPhys->compute(true);
      }
      checkReset(*multiPhys, before, pk, {"RAP", "none"}, true, true);
    }
    // The rebuilt subblock has the prolongator of a fresh MultiPhys.
    auto freshList   = blockReuseList("RAP", "none", false, true, "S");
    auto fresh       = rcp(new MultiPhys(p3.A, p3.auxMatrices, p3.nullspaces, p3.coords, 2, freshList));
    auto freshP      = levelMatrix(*fresh->multiphysicsHierarchy(), 1, blockName("P", 1));
    const auto pDiff = relativeFrobeniusDifference(*levelMatrix(*multiPhys->multiphysicsHierarchy(), 1, blockName("P", 1)), *freshP);
    out << "  rebuilt subblock 1 prolongator vs fresh: " << pDiff << std::endl;
    TEST_COMPARE(pDiff, <=, 1e3 * STS::eps());
  }

  {
    // Every subblock keeps its prolongator, so the combined one is kept too. Then subblock 0 changes to "none", which,
    // as for a single hierarchy, takes effect at the next full setup only.
    out << "case 2: subblock reuse types RP, full, then none, full" << std::endl;
    auto list      = blockReuseList("RP", "full", false);
    auto multiPhys = rcp(new MultiPhys(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
    auto before    = snapshot(*multiPhys, true);
    out << " reset" << std::endl;
    multiPhys->resetMatrix(p2.A, p2.auxMatrices);
    checkReset(*multiPhys, before, p2, {"RP", "full"}, true, false);

    // The two-argument resetMatrix needs one matrix per subblock.
    Teuchos::ArrayRCP<RCP<Matrix>> oneBlock(1);
    oneBlock[0] = p3.auxMatrices[0];
    TEST_THROW(multiPhys->resetMatrix(p3.A, oneBlock), MueLu::Exceptions::RuntimeError);

    list.sublist("subblockList0").set("reuse: type", "none");
    before = snapshot(*multiPhys, true);
    out << " reset after changing the reuse type of subblock 0 to none" << std::endl;
    multiPhys->resetMatrix(p3.A, p3.auxMatrices);
    checkReset(*multiPhys, before, p3, {"RP", "full"}, true, false);

    multiPhys->compute(false);
    before = snapshot(*multiPhys, true);
    out << " reset after a full setup" << std::endl;
    multiPhys->resetMatrix(p2.A, p2.auxMatrices);
    checkReset(*multiPhys, before, p2, {"none", "full"}, true, false);
  }

  {
    // "S" and "none" keep nothing that depends on the matrix values here ("S": the combined hierarchy doesn't use the
    // subblock smoothers), so the reset matches a fresh MultiPhys. The top-level "RAP" is ignored: were it honored, the
    // combined hierarchy would keep its prolongator and coarse operators and differ.
    const bool repartition = canRepartition(*comm);
    out << "case 3: subblock reuse types S, none; repartitioning with subcommunicators " << repartition << "; top-level reuse type RAP" << std::endl;
    auto list      = blockReuseList("S", "none", repartition, false, "RAP", true);
    auto multiPhys = rcp(new MultiPhys(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
    if (repartition) {
      const int active = numActiveRanks(*multiPhys->subblockHierarchies()[0], 1);
      out << "  subblock 0, level 1 lives on " << active << " of " << comm->getSize() << " ranks" << std::endl;
      TEST_COMPARE(active, <, comm->getSize());
    }
    auto before = snapshot(*multiPhys, !repartition);
    out << " reset" << std::endl;
    multiPhys->resetMatrix(p2.A, p2.auxMatrices);
    checkReset(*multiPhys, before, p2, {"S", "none"}, !repartition, false);
    auto freshList  = blockReuseList("S", "none", repartition, false, "", true);
    auto fresh      = rcp(new MultiPhys(p2.A, p2.auxMatrices, p2.nullspaces, p2.coords, 2, freshList));
    const auto diff = applyDifference(*multiPhys, *fresh);
    out << "  ||M_reset x - M_fresh x|| / ||M_fresh x|| = " << diff << std::endl;
    TEST_COMPARE(diff, <=, 1e3 * STS::eps());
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

  auto p1   = buildP1();
  auto list = blockReuseList("RAP", "none", false);
  list.sublist("subblockList1").set("aggregation: drop tol", 0.2);
  list.sublist("subblockList1").set("aggregation: dropping may create Dirichlet", false);
  auto multiPhys          = rcp(new MueLu::MultiPhys<SC, LO, GO, NO>(p1.A, p1.auxMatrices, p1.nullspaces, p1.coords, 2, list));
  auto H                  = multiPhys->multiphysicsHierarchy();
  auto H0                 = multiPhys->subblockHierarchies()[0];
  const int oldNumLevels1 = multiPhys->subblockHierarchies()[1]->GetGlobalNumLevels();
  const int oldNumLevels  = H->GetGlobalNumLevels();
  auto oldP0              = levelMatrix(*H, 1, "Psubblock0");
  out << "before: combined levels " << oldNumLevels << ", subblock 1 levels " << oldNumLevels1 << std::endl;
  TEST_EQUALITY(oldNumLevels1, 2);
  TEST_EQUALITY(oldNumLevels, 2);

  auto p2 = buildShiftedProblem<SC, LO, GO, NO>(comm, lib, nx, ny, alpha2, beta2, sigma0, SC(3.0));
  multiPhys->resetMatrix(p2.A, p2.auxMatrices);

  auto newH               = multiPhys->multiphysicsHierarchy();
  const int newNumLevels1 = multiPhys->subblockHierarchies()[1]->GetGlobalNumLevels();
  const int newNumLevels  = newH->GetGlobalNumLevels();
  out << "after: combined levels " << newNumLevels << ", subblock 1 levels " << newNumLevels1 << ", new combined hierarchy "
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
    out << "level " << l << ": ||A_c - P^T A P||_F / ||P^T A P||_F = " << err << std::endl;
    TEST_COMPARE(err, <=, 1e4 * STS::eps());
  }
  TEST_EQUALITY(levelMatrix(*newH, 0, "A").get(), p2.A.get());
}

#define MUELU_ETI_GROUP(SC, LO, GO, Node)                                               \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseInPlaceUpdate, SC, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseResets, SC, LO, GO, Node)        \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(MultiPhys, ReuseLevelCountChange, SC, LO, GO, Node)

// Real scalar types only: the reuse logic doesn't depend on the scalar type, and Ifpack2's Chebyshev is real-valued.
#define MUELU_ETI_GROUP_DOUBLE(LO, GO, Node) MUELU_ETI_GROUP(double, LO, GO, Node)
#define MUELU_ETI_GROUP_FLOAT(LO, GO, Node) MUELU_ETI_GROUP(float, LO, GO, Node)

#include <TpetraCore_config.h>
#include <TpetraCore_ETIHelperMacros.h>

TPETRA_ETI_MANGLING_TYPEDEFS()
#ifdef HAVE_TPETRA_INST_DOUBLE
TPETRA_INSTANTIATE_LGN(MUELU_ETI_GROUP_DOUBLE)
#endif
#ifdef HAVE_TPETRA_INST_FLOAT
TPETRA_INSTANTIATE_LGN(MUELU_ETI_GROUP_FLOAT)
#endif

}  // namespace MueLuTests
