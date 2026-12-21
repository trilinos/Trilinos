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

#include <Xpetra_Matrix.hpp>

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

template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
StartupTuningResult<Scalar, LocalOrdinal, GlobalOrdinal, Node>
RunStartupTuning(const Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>>& op,
                 const Teuchos::ParameterList& baseParams,
                 const Teuchos::ParameterList& fullParams,
                 const ParsedSpec& spec) {
  StartupTuningResult<Scalar, LocalOrdinal, GlobalOrdinal, Node> result;

  auto backend = CreateTuningBackend(spec, op->getDomainMap()->getComm());
  MueLuHierarchyEvaluator<Scalar, LocalOrdinal, GlobalOrdinal, Node> evaluator(op, baseParams, fullParams, spec);
  const auto summary = RunTuningLoop(spec, *backend, evaluator, baseParams);

  result.history = evaluator.history();
  result.evaluationsPerformed = summary.evaluationsPerformed == 0 ? static_cast<int>(result.history.size())
                                                                   : summary.evaluationsPerformed;
  result.status = summary.status;
  result.message = summary.message;

  if (evaluator.hasBest()) {
    result.hasBestCandidate = true;
    result.bestCandidate = evaluator.bestCandidate();
    result.bestObjective = evaluator.bestObjective();
    result.bestParameterList = evaluator.bestParameterList();
    result.bestHierarchy = evaluator.bestHierarchy();
    result.hasRetainedHierarchy = !result.bestHierarchy.is_null();
    if (result.status != "success") {
      result.status = "success";
    }
    if (result.message.empty()) {
      result.message = "MueLu startup tuning selected the best evaluated candidate.";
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
    result.bestCandidate = summary.bestCandidate;
    result.bestObjective = summary.bestObjective;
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
