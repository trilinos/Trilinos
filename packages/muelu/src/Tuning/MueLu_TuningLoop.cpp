// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "MueLu_TuningLoop.hpp"

#include <sstream>

namespace MueLu {
namespace Autotune {

BackendSummary RunTuningLoop(const ParsedSpec& spec,
                             TuningBackend& backend,
                             CandidateEvaluator& evaluator,
                             const Teuchos::ParameterList& baseParams) {
  backend.initialize(spec, baseParams);

  // Invalid proposals (rejected before setup) do not use up the budget, but
  // too many in a row end the run; the best result so far is kept.
  int evaluations        = 0;
  int consecutiveInvalid = 0;
  bool stoppedOnInvalid  = false;
  while (evaluations < spec.max_evaluations) {
    auto request = backend.ask();
    if (request.stop) break;
    if (!request.hasCandidate) {
      break;
    }

    EvaluationResult result;
    if (request.invalid) {
      result.status            = "invalid";
      result.message           = request.invalidReason;
      result.objective         = spec.failure_penalty;
      result.metrics.converged = false;
      evaluator.recordInvalid(request.candidateId, request.candidate, result);
    } else {
      evaluator.beginEvaluation(request.candidateId, evaluations);
      result = evaluator.evaluate(request.candidate);
    }
    backend.tell(request.candidateId, request.candidate, result);

    if (result.status == "invalid") {
      if (++consecutiveInvalid >= spec.max_consecutive_invalid) {
        stoppedOnInvalid = true;
        break;
      }
    } else {
      consecutiveInvalid = 0;
      ++evaluations;
    }
  }

  auto summary = backend.finalize();
  if (summary.evaluationsPerformed == 0) {
    summary.evaluationsPerformed = evaluations;
  }
  if (stoppedOnInvalid) {
    std::ostringstream os;
    os << "Stopped after " << spec.max_consecutive_invalid << " consecutive invalid proposals.";
    summary.message = summary.message.empty() ? os.str() : summary.message + " " + os.str();
  }
  backend.shutdown();
  return summary;
}

}  // namespace Autotune
}  // namespace MueLu
