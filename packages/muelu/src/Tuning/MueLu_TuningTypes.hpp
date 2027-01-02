// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_TUNINGTYPES_HPP
#define MUELU_TUNINGTYPES_HPP

#include <string>
#include <vector>

#include <Teuchos_ParameterList.hpp>

#include "MueLu_AutotuneParameterList.hpp"

namespace MueLu {
namespace Autotune {

struct EvaluationMetrics {
  double setupTime   = 0.0;
  double solveTime   = 0.0;
  double totalTime   = 0.0;
  int iterationCount = -1;
  bool converged     = true;
};

//! Statistics of the hierarchy built for one candidate (global values).
struct HierarchyStats {
  bool available = false;
  int levels     = 0;
  std::vector<double> rowsPerLevel;
  std::vector<double> nnzPerLevel;
  double operatorComplexity = 0.0;
  std::string coarseSolver;
};

//! Status values: "success", "failed" (setup or solve failed, or a limit was
//! hit), and "invalid" (rejected before setup; does not use up the budget).
struct EvaluationResult {
  double objective = 0.0;
  EvaluationMetrics metrics;
  std::string status = "success";
  std::string message;
  HierarchyStats hierarchy;
};

struct CandidateRequest {
  bool hasCandidate = false;
  bool stop         = false;
  Candidate candidate;
  std::string candidateId;
  //! Set when the proposal could not be turned into a valid candidate (open
  //! mode: unknown, frozen or disallowed keys, wrong types).  The loop reports
  //! it back as "invalid" without evaluating it.
  bool invalid = false;
  std::string invalidReason;
};

//! Facts about the problem sent to the worker in open mode.  All values are
//! global (reduced over ranks).
struct ProblemFacts {
  bool available = false;
  std::string description;
  double globalRows        = 0.0;
  double globalNnz         = 0.0;
  double nnzPerRowMean     = 0.0;
  double nnzPerRowMax      = 0.0;
  int blockSize            = 1;
  bool hasSymmetryEstimate = false;
  double symmetryEstimate  = 0.0;
  std::vector<std::string> userData;
  int numRanks = 1;
  std::string executionSpace;
};

struct CandidateEvaluationRecord {
  int evaluationIndex = -1;
  std::string candidateId;
  Candidate candidate;
  EvaluationResult result;
  bool retainedAsBest = false;
  bool baseline       = false;  // the unchanged base deck; uses no budget
};

struct TuningRunSummary {
  Candidate bestCandidate;
  double bestObjective     = 0.0;
  int evaluationsPerformed = 0;
  std::string status       = "disabled";
  std::string message;
  std::vector<CandidateEvaluationRecord> history;
  Teuchos::ParameterList bestParameterList;
  bool hasBestCandidate          = false;
  bool hasRetainedHierarchy      = false;
  bool returnedRetainedHierarchy = false;
  bool baselineWasBest           = false;
};

struct BackendSummary {
  Candidate bestCandidate;
  double bestObjective     = 0.0;
  int evaluationsPerformed = 0;
  std::string status       = "disabled";
  std::string message;
};

}  // namespace Autotune
}  // namespace MueLu

#endif  // MUELU_TUNINGTYPES_HPP
