// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_AUTOTUNEJSON_HPP
#define MUELU_AUTOTUNEJSON_HPP

#include <string>
#include <vector>

#include "MueLu_AutotuneParameterList.hpp"
#include "MueLu_TuningTypes.hpp"

namespace MueLu {
namespace Autotune {

//! Protocol version MueLu speaks.  Version 1 workers (no 'modes' in
//! 'ready') are accepted for declared mode.
constexpr int kWorkerProtocolVersion = 2;

struct WorkerMessage {
  std::string type;
  std::string candidateId;
  Candidate candidate;
  Candidate bestCandidate;
  double bestObjective     = 0.0;
  int evaluationsPerformed = 0;
  std::string status;
  std::string message;

  // 'ready'
  int version   = 0;
  bool hasModes = false;
  std::vector<std::string> modes;

  // 'candidate' in open mode: set when the proposal cannot be converted to a
  // valid candidate (unknown, frozen or disallowed keys, wrong types).
  bool candidateInvalid = false;
  std::string invalidReason;
};

std::string BuildWorkerInitMessage(const ParsedSpec& spec);

//! In open mode the init message carries the base deck, the allowed and
//! frozen lists and the problem facts.
//! If 'baseline' is given, init carries the result of evaluating the
//! unchanged base deck (in both modes).
std::string BuildWorkerInitMessage(const ParsedSpec& spec,
                                   const Teuchos::ParameterList& baseParams,
                                   const ProblemFacts& facts,
                                   const EvaluationResult* baseline = nullptr);

//! Declared mode sends the flat 'candidate'; open mode sends the nested
//! 'applied_parameters' and 'removed_parameters'.  Both include hierarchy
//! statistics when available.
std::string BuildWorkerTellMessage(const std::string& candidateId,
                                   const Candidate& candidate,
                                   const EvaluationResult& result,
                                   SearchMode mode = SearchMode::Declared);

std::string BuildWorkerShutdownMessage();

//! baseParams is needed in open mode to type keys inside sublists.
WorkerMessage ParseWorkerMessage(const std::string& line,
                                 const ParsedSpec& spec,
                                 const Teuchos::ParameterList* baseParams = nullptr);

//! Serializable part of a parameter list as nested JSON ('autotune' and
//! 'user data' omitted).
std::string ParameterListToJson(const Teuchos::ParameterList& params);

std::string ModeName(SearchMode mode);

}  // namespace Autotune
}  // namespace MueLu

#endif  // MUELU_AUTOTUNEJSON_HPP
