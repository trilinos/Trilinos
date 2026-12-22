// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_AUTOTUNEBRIDGE_HPP
#define MUELU_AUTOTUNEBRIDGE_HPP

#include <memory>

#include <Teuchos_Comm.hpp>
#include <Teuchos_RCP.hpp>
#include <Teuchos_TestForException.hpp>

#include <Teuchos_Array.hpp>
#include <Teuchos_CommHelpers.hpp>
#include <Teuchos_ScalarTraits.hpp>

#include <Xpetra_Matrix.hpp>
#include <Xpetra_MultiVectorFactory.hpp>

#include "MueLu_config.hpp"
#include "MueLu_FixedTuningBackend.hpp"
#include "MueLu_Hierarchy.hpp"
#include "MueLu_AutotuneParameterList.hpp"
#ifdef HAVE_MUELU_AUTOTUNE_WORKER
#include "MueLu_WorkerTuningBackend.hpp"
#endif
#include "MueLu_TuningEvaluator.hpp"
#include "MueLu_TuningLoop.hpp"

namespace MueLu {
namespace Autotune {

template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
struct StartupTuningResult : public TuningRunSummary {
  using Hierarchy = MueLu::Hierarchy<Scalar, LocalOrdinal, GlobalOrdinal, Node>;

  Teuchos::RCP<Hierarchy> bestHierarchy;
};

inline std::unique_ptr<TuningBackend> CreateTuningBackend(const ParsedSpec& spec,
                                                          const Teuchos::RCP<const Teuchos::Comm<int>>& comm = Teuchos::null) {
  switch (spec.backend) {
    case Backend::Fixed:
      return std::unique_ptr<TuningBackend>(new FixedTuningBackend());
    case Backend::Worker:
#ifdef HAVE_MUELU_AUTOTUNE_WORKER
      return std::unique_ptr<TuningBackend>(new WorkerTuningBackend(comm));
#else
      TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                                 "MueLu autotune backend 'worker' requires MueLu_ENABLE_AUTOTUNE_WORKER=ON and an autotune.worker.argv command");
      break;
#endif
  }

  TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                             "Unknown MueLu autotune backend");
  return std::unique_ptr<TuningBackend>();
}

//! Problem facts for the open-mode init message.  Collective; all values are
//! global.  The symmetry estimate is ||A x - A^T x|| / ||A x|| for one random
//! x, and is omitted when a transpose apply is not available.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
ProblemFacts ComputeProblemFacts(const Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>>& op,
                                 const Teuchos::ParameterList& baseParams,
                                 const Teuchos::ParameterList& fullParams,
                                 const ParsedSpec& spec) {
  using MV        = Xpetra::MultiVector<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using STS       = Teuchos::ScalarTraits<Scalar>;
  using Magnitude = typename STS::magnitudeType;

  ProblemFacts facts;
  const auto comm     = op->getDomainMap()->getComm();
  facts.available     = true;
  facts.description   = spec.problem_description;
  facts.globalRows    = static_cast<double>(op->getGlobalNumRows());
  facts.globalNnz     = static_cast<double>(op->getGlobalNumEntries());
  facts.nnzPerRowMean = facts.globalRows > 0.0 ? facts.globalNnz / facts.globalRows : 0.0;

  double localMax = static_cast<double>(op->getLocalMaxNumRowEntries());
  Teuchos::reduceAll<int, double>(*comm, Teuchos::REDUCE_MAX, localMax, Teuchos::outArg(facts.nnzPerRowMax));

  facts.blockSize      = baseParams.isType<int>("number of equations") ? baseParams.get<int>("number of equations")
                                                                       : static_cast<int>(op->GetFixedBlockSize());
  facts.numRanks       = comm->getSize();
  facts.executionSpace = Node::execution_space::name();

  if (fullParams.isSublist("user data")) {
    const auto& userData = fullParams.sublist("user data");
    for (auto it = userData.begin(); it != userData.end(); ++it) facts.userData.push_back(userData.name(it));
  }

  if (op->getDomainMap()->isSameAs(*op->getRangeMap())) {
    int ok           = 1;
    Magnitude normAx = 0, normDiff = 0;
    try {
      auto x   = Xpetra::MultiVectorFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>::Build(op->getDomainMap(), 1);
      auto Ax  = Xpetra::MultiVectorFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>::Build(op->getRangeMap(), 1);
      auto ATx = Xpetra::MultiVectorFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>::Build(op->getDomainMap(), 1);
      x->randomize();
      op->apply(*x, *Ax, Teuchos::NO_TRANS, STS::one(), STS::zero());
      op->apply(*x, *ATx, Teuchos::TRANS, STS::one(), STS::zero());
      Teuchos::Array<Magnitude> norms(1);
      Ax->norm2(norms());
      normAx = norms[0];
      ATx->update(STS::one(), *Ax, -STS::one());
      ATx->norm2(norms());
      normDiff = norms[0];
    } catch (...) {
      ok = 0;
    }
    int allOk = 0;
    Teuchos::reduceAll<int, int>(*comm, Teuchos::REDUCE_MIN, ok, Teuchos::outArg(allOk));
    if (allOk && normAx > 0) {
      facts.hasSymmetryEstimate = true;
      facts.symmetryEstimate    = static_cast<double>(normDiff / normAx);
    }
  }
  return facts;
}

template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
StartupTuningResult<Scalar, LocalOrdinal, GlobalOrdinal, Node>
RunStartupTuning(const Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>>& op,
                 const Teuchos::ParameterList& baseParams,
                 const Teuchos::ParameterList& fullParams,
                 const ParsedSpec& spec) {
  StartupTuningResult<Scalar, LocalOrdinal, GlobalOrdinal, Node> result;

  auto backend = CreateTuningBackend(spec, op->getDomainMap()->getComm());
  if (spec.search_mode == SearchMode::Open) {
    backend->setProblemFacts(ComputeProblemFacts<Scalar, LocalOrdinal, GlobalOrdinal, Node>(op, baseParams, fullParams, spec));
  }
  MueLuHierarchyEvaluator<Scalar, LocalOrdinal, GlobalOrdinal, Node> evaluator(op, baseParams, fullParams, spec);
  if (spec.evaluate_baseline) {
    // The user's deck as-is: tuning should never return something worse
    // than where it started, by its own measure.
    backend->setBaseline(evaluator.evaluateBaseline());
  }
  const auto summary = RunTuningLoop(spec, *backend, evaluator, baseParams);

  result.history = evaluator.history();
  int evaluated  = 0;
  for (const auto& record : result.history) {
    if (record.result.status != "invalid" && !record.baseline) ++evaluated;
    if (record.baseline && record.retainedAsBest) result.baselineWasBest = true;
  }
  // The baseline was best only if no later candidate replaced it.
  for (const auto& record : result.history) {
    if (!record.baseline && record.retainedAsBest) result.baselineWasBest = false;
  }
  result.evaluationsPerformed = summary.evaluationsPerformed == 0 ? evaluated : summary.evaluationsPerformed;
  result.status               = summary.status;
  result.message              = summary.message;

  if (evaluator.hasBest()) {
    result.hasBestCandidate     = true;
    result.bestCandidate        = evaluator.bestCandidate();
    result.bestObjective        = evaluator.bestObjective();
    result.bestParameterList    = evaluator.bestParameterList();
    result.bestHierarchy        = evaluator.bestHierarchy();
    result.hasRetainedHierarchy = !result.bestHierarchy.is_null();
    if (result.status != "success") {
      result.status = "success";
    }
    if (result.message.empty()) {
      result.message = "MueLu startup tuning selected the best evaluated candidate.";
    }
    if (result.baselineWasBest) {
      result.message += " No proposal beat the unchanged base deck, so it was kept.";
    }
    if (!spec.write_tuned_deck.empty() && op->getDomainMap()->getComm()->getRank() == 0) {
      // Only rank 0 writes; record errors instead of throwing so ranks stay in step.
      try {
        WriteTunedDeck(result.bestParameterList, spec.write_tuned_deck);
        result.message += " Wrote tuned deck to '" + spec.write_tuned_deck + "'.";
      } catch (const std::exception& exc) {
        result.message += " Failed to write tuned deck to '" + spec.write_tuned_deck + "': " + exc.what();
      }
    }
  } else {
    result.bestCandidate    = summary.bestCandidate;
    result.bestObjective    = summary.bestObjective;
    result.hasBestCandidate = !summary.bestCandidate.empty();
    if (result.hasBestCandidate) {
      result.bestParameterList = baseParams;
      ApplyCandidateToParameterList(result.bestCandidate, result.bestParameterList);
    }
    if (!spec.write_tuned_deck.empty()) {
      result.message += " No candidate succeeded; tuned deck '" + spec.write_tuned_deck + "' not written.";
    }
  }

  return result;
}

}  // namespace Autotune
}  // namespace MueLu

#define MUELU_AUTOTUNEBRIDGE_SHORT

#endif  // MUELU_AUTOTUNEBRIDGE_HPP
