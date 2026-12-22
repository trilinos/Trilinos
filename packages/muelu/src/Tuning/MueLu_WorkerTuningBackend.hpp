// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_WORKERTUNINGBACKEND_HPP
#define MUELU_WORKERTUNINGBACKEND_HPP

#include <functional>
#include <string>

#include <Teuchos_Comm.hpp>
#include <Teuchos_RCP.hpp>

#include "MueLu_AutotuneJson.hpp"
#include "MueLu_Process.hpp"
#include "MueLu_TuningBackend.hpp"

namespace MueLu {
namespace Autotune {

class WorkerTuningBackend : public TuningBackend {
 public:
  // With a communicator, only rank 0 runs the worker process; worker output is
  // broadcast so every rank sees the same candidates and errors.
  explicit WorkerTuningBackend(const Teuchos::RCP<const Teuchos::Comm<int>>& comm = Teuchos::null)
    : comm_(comm) {}

  void setProblemFacts(const ProblemFacts& facts) override { facts_ = facts; }

  void setBaseline(const EvaluationResult& result) override {
    baseline_    = result;
    hasBaseline_ = true;
  }

  void initialize(const ParsedSpec& spec,
                  const Teuchos::ParameterList& baseParams) override;

  CandidateRequest ask() override;

  void tell(const std::string& candidateId,
            const Candidate& candidate,
            const EvaluationResult& result) override;

  BackendSummary finalize() override;

  void shutdown() override;

 private:
  WorkerMessage readWorkerMessage();

  bool isRoot() const;

  std::string onRoot(const std::function<std::string()>& action);

  Teuchos::RCP<const Teuchos::Comm<int>> comm_;

  ParsedSpec spec_;
  Teuchos::ParameterList baseParams_;
  ProblemFacts facts_;
  EvaluationResult baseline_;
  bool hasBaseline_ = false;
  Process worker_;
  bool running_     = false;
  bool haveSummary_ = false;
  BackendSummary summary_;
};

}  // namespace Autotune
}  // namespace MueLu

#endif  // MUELU_WORKERTUNINGBACKEND_HPP
