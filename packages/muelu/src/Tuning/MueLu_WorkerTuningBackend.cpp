// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "MueLu_WorkerTuningBackend.hpp"

#include <stdexcept>

#include <Teuchos_CommHelpers.hpp>
#include <Teuchos_TestForException.hpp>

namespace MueLu {
namespace Autotune {

void WorkerTuningBackend::initialize(const ParsedSpec& spec,
                                           const Teuchos::ParameterList& /* baseParams */) {
  TEUCHOS_TEST_FOR_EXCEPTION(spec.worker.argv.empty(), std::runtime_error,
                             "MueLu autotune worker backend requires autotune.worker.argv");

  spec_ = spec;
  summary_ = BackendSummary{};
  summary_.status = "running";
  summary_.message = "Tuning worker is running.";
  haveSummary_ = false;

  const auto readyLine = onRoot([this]() {
    worker_.start(spec_.worker.argv);
    worker_.writeLine(BuildWorkerInitMessage(spec_));
    return worker_.readLine(spec_.worker.startup_timeout_seconds);
  });
  running_ = true;

  const auto ready = ParseWorkerMessage(readyLine, spec_);
  TEUCHOS_TEST_FOR_EXCEPTION(ready.type != "ready", std::runtime_error,
                             "Expected tuning worker 'ready' message but received '" << ready.type << "'");
}

bool WorkerTuningBackend::isRoot() const {
  return comm_.is_null() || comm_->getRank() == 0;
}

std::string WorkerTuningBackend::onRoot(const std::function<std::string()>& action) {
  int ok = 1;
  std::string payload;
  if (isRoot()) {
    try {
      payload = action();
    } catch (const std::exception& exc) {
      ok      = 0;
      payload = exc.what();
    }
  }

  if (!comm_.is_null() && comm_->getSize() > 1) {
    int length = static_cast<int>(payload.size());
    Teuchos::broadcast<int, int>(*comm_, 0, &ok);
    Teuchos::broadcast<int, int>(*comm_, 0, &length);
    payload.resize(length);
    if (length > 0)
      Teuchos::broadcast<int, char>(*comm_, 0, length, &payload[0]);
  }

  TEUCHOS_TEST_FOR_EXCEPTION(!ok, std::runtime_error, payload);
  return payload;
}

WorkerMessage WorkerTuningBackend::readWorkerMessage() {
  return ParseWorkerMessage(onRoot([this]() { return worker_.readLine(spec_.worker.request_timeout_seconds); }),
                            spec_);
}

CandidateRequest WorkerTuningBackend::ask() {
  CandidateRequest request;
  if (haveSummary_) {
    request.stop = true;
    return request;
  }

  const auto message = readWorkerMessage();
  if (message.type == "candidate") {
    request.hasCandidate = true;
    request.candidateId = message.candidateId;
    request.candidate = message.candidate;
    return request;
  }

  if (message.type == "best") {
    summary_.bestCandidate = message.bestCandidate;
    summary_.bestObjective = message.bestObjective;
    summary_.evaluationsPerformed = message.evaluationsPerformed;
    summary_.status = message.status.empty() ? std::string("success") : message.status;
    summary_.message = message.message;
    haveSummary_ = true;
    request.stop = true;
    return request;
  }

  if (message.type == "stop") {
    summary_.status = message.status.empty() ? std::string("stopped") : message.status;
    summary_.message = message.message;
    haveSummary_ = true;
    request.stop = true;
    return request;
  }

  TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                             "Unexpected tuning worker message type in ask(): '" << message.type << "'");
  return request;
}

void WorkerTuningBackend::tell(const std::string& candidateId,
                                     const Candidate& candidate,
                                     const EvaluationResult& result) {
  TEUCHOS_TEST_FOR_EXCEPTION(!running_, std::runtime_error,
                             "Cannot tell tuning worker before it is running");
  const auto message = BuildWorkerTellMessage(candidateId, candidate, result);
  onRoot([this, &message]() {
    worker_.writeLine(message);
    return std::string();
  });
}

BackendSummary WorkerTuningBackend::finalize() {
  if (!haveSummary_) {
    try {
      const auto message = readWorkerMessage();
      if (message.type == "best") {
        summary_.bestCandidate = message.bestCandidate;
        summary_.bestObjective = message.bestObjective;
        summary_.evaluationsPerformed = message.evaluationsPerformed;
        summary_.status = message.status.empty() ? std::string("success") : message.status;
        summary_.message = message.message;
        haveSummary_ = true;
      }
    } catch (const std::exception& exc) {
      summary_.status = "failed";
      summary_.message = std::string("tuning worker failed to finalize: ") + exc.what();
    }
  }

  return summary_;
}

void WorkerTuningBackend::shutdown() {
  if (running_ && isRoot()) {
    try {
      worker_.writeLine(BuildWorkerShutdownMessage());
    } catch (...) {
    }
    worker_.shutdown();
  }
  running_ = false;
}

}  // namespace Autotune
}  // namespace MueLu
