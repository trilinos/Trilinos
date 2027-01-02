// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_TUNINGEVALUATOR_HPP
#define MUELU_TUNINGEVALUATOR_HPP

#include <algorithm>
#include <cctype>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include <utility>

#include <Teuchos_CommHelpers.hpp>
#include <Teuchos_Time.hpp>
#include <Teuchos_TimeMonitor.hpp>
#include <Teuchos_TestForException.hpp>
#include <Teuchos_ScalarTraits.hpp>

#include <Xpetra_Matrix.hpp>
#include <Xpetra_MultiVector.hpp>

#ifdef HAVE_MUELU_BELOS
#include <BelosLinearProblem.hpp>
#include <BelosOperatorT.hpp>
#include <BelosSolverFactory.hpp>
#include <BelosXpetraAdapter.hpp>
#include <Xpetra_MultiVectorFactory.hpp>
#endif

#include "MueLu_Exceptions.hpp"
#include "MueLu_Hierarchy.hpp"
#include "MueLu_HierarchyUtils.hpp"
#include "MueLu_Level.hpp"
#include "MueLu_MasterList.hpp"
#include "MueLu_ML2MueLuParameterTranslator.hpp"
#include "MueLu_ParameterListInterpreter.hpp"
#include "MueLu_TuningBackend.hpp"
#include "MueLu_Utilities.hpp"

namespace MueLu {
namespace Autotune {

inline bool IsSolveDependentObjective(const Objective objective) {
  return objective == Objective::SolveTime ||
         objective == Objective::IterationCount ||
         objective == Objective::AmortizedSolveTime;
}

inline std::string ToLower(const std::string& value) {
  std::string result(value);
  std::transform(result.begin(), result.end(), result.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return result;
}

inline std::string BelosSolverName(const std::string& solver) {
  const std::string lower = ToLower(solver);
  if (lower == "cg") {
    return "Pseudo Block CG";
  }
  if (lower == "gmres") {
    return "Pseudo Block GMRES";
  }
  return solver;
}

inline double ObjectiveFromMetrics(const ParsedSpec& spec,
                                   const EvaluationMetrics& metrics) {
  switch (spec.objective) {
    case Objective::SetupTime:
      return metrics.setupTime;
    case Objective::SolveTime:
      return metrics.solveTime;
    case Objective::TotalTime:
      return metrics.totalTime;
    case Objective::IterationCount:
      return static_cast<double>(metrics.iterationCount);
    case Objective::AmortizedSolveTime:
      return metrics.solveTime + metrics.setupTime / std::max(1, spec.reuse_count);
  }

  TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                             "Unknown MueLu autotune objective");
  return spec.failure_penalty;
}

template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
class MueLuHierarchyEvaluator final : public CandidateEvaluator {
 public:
  using SC                       = Scalar;
  using LO                       = LocalOrdinal;
  using GO                       = GlobalOrdinal;
  using NO                       = Node;
  using Matrix                   = Xpetra::Matrix<SC, LO, GO, NO>;
  using MultiVector              = Xpetra::MultiVector<SC, LO, GO, NO>;
  using Hierarchy                = MueLu::Hierarchy<SC, LO, GO, NO>;
  using HierarchyManager         = MueLu::HierarchyManager<SC, LO, GO, NO>;
  using HierarchyUtils           = MueLu::HierarchyUtils<SC, LO, GO, NO>;
  using ParameterListInterpreter = MueLu::ParameterListInterpreter<SC, LO, GO, NO>;

  MueLuHierarchyEvaluator(const Teuchos::RCP<Matrix>& op,
                          const Teuchos::ParameterList& baseParams,
                          const Teuchos::ParameterList& fullParams,
                          const ParsedSpec& spec)
    : op_(op)
    , baseParams_(baseParams)
    , fullParams_(fullParams)
    , spec_(spec) {}

  void beginEvaluation(const std::string& candidateId, int evaluationIndex) override {
    pendingCandidateId_     = candidateId;
    pendingEvaluationIndex_ = evaluationIndex;
  }

  EvaluationResult evaluate(const Candidate& candidate) override {
    EvaluationResult result;
    Teuchos::RCP<Hierarchy> H;
    Teuchos::ParameterList params(baseParams_);
    const auto comm     = op_->getDomainMap()->getComm();
    const bool openMode = spec_.search_mode == SearchMode::Open;
    const double limit  = spec_.max_seconds_per_candidate;

    // Phase 1 (local): build the parameter list and run MueLu's validation.
    // In open mode a validation error makes the candidate "invalid": it is
    // reported to the worker verbatim and setup never runs.
    bool invalid = false, failed = false;
    std::string label;
    Teuchos::ParameterList nonSerialList, serialList;
    Teuchos::RCP<HierarchyManager> mueLuFactory;
    Teuchos::Time timer("MueLu autotune candidate setup");
    try {
      ApplyCandidateToParameterList(candidate, params);

      if (params.isParameter("hierarchy label")) {
        label = params.get<std::string>("hierarchy label");
      } else if (!op_.is_null()) {
        label = op_->getObjectLabel();
      }

      MueLu::ExtractNonSerializableData(fullParams_, serialList, nonSerialList);

      if (params.isParameter("parameterlist: syntax") &&
          params.get<std::string>("parameterlist: syntax") == "ml") {
        params.remove("parameterlist: syntax");
        params = *MueLu::ML2MueLuParameterTranslator::translate(params, "");
      }

      timer.start();
      mueLuFactory = Teuchos::rcp(new ParameterListInterpreter(params, comm));
    } catch (const std::exception& exc) {
      (openMode ? invalid : failed) = true;
      result.message                = exc.what();
    }

    // Phase 2 (collective): hierarchy setup.
    if (!invalid && !failed) {
      try {
        H = mueLuFactory->CreateHierarchy(label);
        H->setlib(op_->getDomainMap()->lib());
        H->GetLevel(0)->Set("A", op_);
        H->SetProcRankVerbose(comm->getRank());
        HierarchyUtils::AddNonSerializableDataToHierarchy(*mueLuFactory, *H, nonSerialList);
        mueLuFactory->SetupHierarchy(*H);
      } catch (const std::exception& exc) {
        failed         = true;
        result.message = exc.what();
      }
    }
    if (timer.isRunning()) timer.stop();
    result.metrics.setupTime = timer.totalElapsedTime();

    // Every decision below is made from max-reduced values so that all ranks
    // take the same branch; otherwise their collectives would diverge.
    {
      double local[3] = {invalid ? 1.0 : 0.0, failed ? 1.0 : 0.0, result.metrics.setupTime};
      double global[3];
      Teuchos::reduceAll<int, double>(*comm, Teuchos::REDUCE_MAX, 3, local, global);
      invalid                  = global[0] > 0.0;
      failed                   = !invalid && global[1] > 0.0;
      result.metrics.setupTime = global[2];
    }
    if (failed && result.message.empty()) {
      result.message = "MueLu autotune candidate evaluation failed on another rank";
    }

    if (invalid) {
      result.status            = "invalid";
      result.objective         = spec_.failure_penalty;
      result.metrics.converged = false;
      if (result.message.empty()) result.message = "MueLu rejected the candidate on another rank";
      H = Teuchos::null;
      recordEvaluation(candidate, result, false, -1);
      return result;
    }

    bool overLimit = false;
    if (!failed) {
      result.hierarchy = CollectHierarchyStats(*H, params);
      if (limit > 0.0 && result.metrics.setupTime > limit) {
        overLimit = true;
        std::ostringstream os;
        os << "Setup took " << result.metrics.setupTime << " s, over the 'max seconds per candidate' limit of "
           << limit << " s; solve skipped";
        result.message = os.str();
      }
    }

    if (!failed && !overLimit) {
      try {
        if (spec_.evaluation.measure_solve) {
          const double remaining = limit > 0.0 ? limit - result.metrics.setupTime : 0.0;
          overLimit              = RunSolve(*H, result, remaining);
        } else if (IsSolveDependentObjective(spec_.objective)) {
          TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                                     "Selected MueLu autotune objective requires solve measurement");
        }
      } catch (const std::exception& exc) {
        failed                   = true;
        result.message           = exc.what();
        result.metrics.converged = false;
      }
    }

    // Ranks time candidates independently; use the slowest rank and a shared
    // failure flag so every rank scores and retains the same candidate.
    double local[2] = {failed ? 1.0 : 0.0, result.metrics.solveTime};
    double global[2];
    Teuchos::reduceAll<int, double>(*comm, Teuchos::REDUCE_MAX, 2, local, global);
    result.metrics.solveTime = global[1];

    result.metrics.totalTime = 0.0;
    if (spec_.evaluation.measure_setup) {
      result.metrics.totalTime += result.metrics.setupTime;
    }
    if (spec_.evaluation.measure_solve) {
      result.metrics.totalTime += result.metrics.solveTime;
    }

    if (global[0] > 0.0 || overLimit) {
      result.objective         = spec_.failure_penalty;
      result.status            = "failed";
      result.metrics.converged = false;
      if (result.message.empty()) {
        result.message = "MueLu autotune candidate evaluation failed on another rank";
      }
    } else if (!result.metrics.converged && spec_.evaluation.fail_on_nonconvergence) {
      result.objective = spec_.failure_penalty;
      result.status    = "failed";
    } else {
      result.objective = ObjectiveFromMetrics(spec_, result.metrics);
      result.status    = "success";
    }

    bool retainedAsBest = result.status == "success" &&
                          !H.is_null() &&
                          (!hasBest_ || result.objective < bestObjective_);
    if (retainedAsBest && spec_.verify_best_candidate) {
      std::string why;
      if (!VerifyOnRandomRhs(*H, why)) {
        retainedAsBest           = false;
        result.status            = "failed";
        result.objective         = spec_.failure_penalty;
        result.metrics.converged = false;
        result.message           = "Rejected although it was the fastest so far: " + why +
                         ". The preconditioner is not robust (for a Chebyshev smoother, check the eigenvalue estimate).";
      }
    }
    if (retainedAsBest) {
      hasBest_       = true;
      bestObjective_ = result.objective;
      bestCandidate_ = candidate;
      bestParams_    = params;
      bestHierarchy_ = H;
    }

    recordEvaluation(candidate, result, retainedAsBest,
                     pendingEvaluationIndex_ >= 0 ? pendingEvaluationIndex_ : static_cast<int>(history_.size()));
    return result;
  }

  //! Evaluate the unchanged base deck.  Recorded as a baseline (evaluation
  //! index -1): it uses no budget, and it is kept if nothing beats it.
  EvaluationResult evaluateBaseline() {
    pendingCandidateId_     = "baseline";
    pendingEvaluationIndex_ = -1;
    baselineNext_           = true;
    return evaluate(Candidate());
  }

  void recordInvalid(const std::string& candidateId,
                     const Candidate& candidate,
                     const EvaluationResult& result) override {
    pendingCandidateId_ = candidateId;
    recordEvaluation(candidate, result, false, -1);
  }

  const std::vector<CandidateEvaluationRecord>& history() const { return history_; }

  bool hasBest() const { return hasBest_; }

  const Candidate& bestCandidate() const { return bestCandidate_; }

  double bestObjective() const { return bestObjective_; }

  const Teuchos::ParameterList& bestParameterList() const { return bestParams_; }

  const Teuchos::RCP<Hierarchy>& bestHierarchy() const { return bestHierarchy_; }

 private:
#ifdef HAVE_MUELU_BELOS
  class HierarchyBelosOperator final : public Belos::OperatorT<MultiVector> {
   public:
    explicit HierarchyBelosOperator(const Teuchos::RCP<Hierarchy>& hierarchy)
      : hierarchy_(hierarchy) {}

    void Apply(const MultiVector& x, MultiVector& y, Belos::ETrans trans = Belos::NOTRANS) const override {
      TEUCHOS_TEST_FOR_EXCEPTION(trans != Belos::NOTRANS, std::runtime_error,
                                 "MueLu autotune Belos hierarchy operator does not support transpose apply");
      y.putScalar(Teuchos::ScalarTraits<SC>::zero());
      hierarchy_->Iterate(x, y, 1, true);
    }

   private:
    Teuchos::RCP<Hierarchy> hierarchy_;
  };
#endif

  //! Invalid proposals get evaluation index -1: they used no budget.
  void recordEvaluation(const Candidate& candidate, const EvaluationResult& result,
                        bool retainedAsBest, int evaluationIndex) {
    CandidateEvaluationRecord record;
    record.evaluationIndex = evaluationIndex;
    record.candidateId     = pendingCandidateId_;
    record.candidate       = candidate;
    record.result          = result;
    record.retainedAsBest  = retainedAsBest;
    record.baseline        = baselineNext_;
    if (record.baseline) record.evaluationIndex = -1;
    history_.push_back(record);
    baselineNext_ = false;

    pendingCandidateId_.clear();
    pendingEvaluationIndex_ = -1;
  }

  //! Global statistics; collective.  Coarse levels may be null on ranks that
  //! were left out by repartitioning, so values are max-reduced.
  HierarchyStats CollectHierarchyStats(Hierarchy& H, const Teuchos::ParameterList& params) const {
    HierarchyStats stats;
    const auto comm = op_->getDomainMap()->getComm();

    const int localLevels = H.GetNumLevels();
    int levels            = 0;
    Teuchos::reduceAll<int, int>(*comm, Teuchos::REDUCE_MAX, localLevels, Teuchos::outArg(levels));

    std::vector<double> local(2 * levels, 0.0), global(2 * levels, 0.0);
    for (int i = 0; i < localLevels; ++i) {
      try {
        auto level = H.GetLevel(i);
        if (!level->IsAvailable("A")) continue;
        auto A  = level->template Get<Teuchos::RCP<Xpetra::Operator<SC, LO, GO, NO>>>("A");
        auto Am = Teuchos::rcp_dynamic_cast<Matrix>(A);
        if (Am.is_null()) continue;
        const double block = static_cast<double>(Am->GetStorageBlockSize());
        local[2 * i]       = static_cast<double>(Am->getGlobalNumRows()) * block;
        if (Am->haveGlobalConstants())
          local[2 * i + 1] = static_cast<double>(Am->getGlobalNumEntries()) * block * block;
      } catch (...) {
      }
    }
    if (levels > 0)
      Teuchos::reduceAll<int, double>(*comm, Teuchos::REDUCE_MAX, 2 * levels, local.data(), global.data());

    stats.available = true;
    stats.levels    = levels;
    double totalNnz = 0.0;
    for (int i = 0; i < levels; ++i) {
      stats.rowsPerLevel.push_back(global[2 * i]);
      stats.nnzPerLevel.push_back(global[2 * i + 1]);
      totalNnz += global[2 * i + 1];
    }
    stats.operatorComplexity = (levels > 0 && global[1] > 0.0) ? totalNnz / global[1] : 0.0;
    stats.coarseSolver       = params.isType<std::string>("coarse: type")
                                   ? params.get<std::string>("coarse: type")
                                   : MueLu::MasterList::getDefault<std::string>("coarse: type");
    return stats;
  }

#ifdef HAVE_MUELU_BELOS
  struct SolveOutcome {
    Belos::ReturnType ret = Belos::Unconverged;
    double seconds        = 0.0;
    int iterations        = 0;
  };

  //! One preconditioned Belos solve from a zero initial guess, with the
  //! evaluation's solver, tolerance and iteration cap.  Collective.
  SolveOutcome SolveWith(Hierarchy& H, const Teuchos::RCP<MultiVector>& rhs) const {
    using BelosOperator = Belos::OperatorT<MultiVector>;
    H.IsPreconditioner(true);
    Teuchos::RCP<BelosOperator> belosOp   = Teuchos::rcp(new Belos::XpetraOp<SC, LO, GO, NO>(op_));
    Teuchos::RCP<BelosOperator> belosPrec = Teuchos::rcp(new HierarchyBelosOperator(Teuchos::rcpFromRef(H)));

    Teuchos::RCP<MultiVector> x = Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(op_->getDomainMap(), 1);
    x->putScalar(Teuchos::ScalarTraits<SC>::zero());

    auto problem = Teuchos::rcp(new Belos::LinearProblem<SC, MultiVector, BelosOperator>(belosOp, x, rhs));
    if (spec_.evaluation.solve_preconditioned) {
      problem->setRightPrec(belosPrec);
    }
    TEUCHOS_TEST_FOR_EXCEPTION(!problem->setProblem(), std::runtime_error,
                               "Belos failed to set up the MueLu autotune evaluation problem");

    Teuchos::ParameterList belosList;
    belosList.set("Maximum Iterations", spec_.evaluation.max_iterations);
    belosList.set("Convergence Tolerance", spec_.evaluation.tolerance);

    Belos::SolverFactory<SC, MultiVector, BelosOperator> factory;
    auto solver = factory.create(BelosSolverName(spec_.evaluation.solver), Teuchos::rcp(&belosList, false));
    solver->setProblem(problem);

    SolveOutcome outcome;
    Teuchos::Time timer("MueLu autotune candidate solve");
    timer.start();
    outcome.ret = solver->solve();
    timer.stop();
    outcome.seconds    = timer.totalElapsedTime();
    outcome.iterations = solver->getNumIters();
    return outcome;
  }
#endif

  //! Check a would-be best candidate on a random right-hand side.  The timed
  //! evaluation uses A*ones, which is smooth and can hide a preconditioner
  //! that is indefinite (for example Chebyshev with a poor eigenvalue
  //! estimate).  Collective; returns false with a reason on breakdown or
  //! non-convergence.  Without Belos the check is skipped.
  bool VerifyOnRandomRhs(Hierarchy& H, std::string& why) const {
#ifdef HAVE_MUELU_BELOS
    const auto comm = op_->getDomainMap()->getComm();
    int ok          = 1;
    std::ostringstream os;
    try {
      Teuchos::RCP<MultiVector> rhs = Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(op_->getRangeMap(), 1);
      rhs->randomize();
      const auto outcome = SolveWith(H, rhs);
      if (outcome.ret != Belos::Converged) {
        ok = 0;
        os << "the solve on a random right-hand side did not converge in " << spec_.evaluation.max_iterations
           << " iterations";
      }
    } catch (const std::exception& exc) {
      ok = 0;
      os << "the solve on a random right-hand side failed: " << exc.what();
    }
    int allOk = 0;
    Teuchos::reduceAll<int, int>(*comm, Teuchos::REDUCE_MIN, ok, Teuchos::outArg(allOk));
    if (!allOk) {
      why = os.str().empty() ? std::string("the solve on a random right-hand side failed on another rank") : os.str();
      return false;
    }
#else
    (void)H;
    (void)why;
#endif
    return true;
  }

  //! Returns true if the soft time limit ('remaining' seconds, 0 = none) was
  //! hit.  The limit is checked between solves from max-reduced times; a
  //! running Belos solve is capped only by its iteration limit.
  bool RunSolve(Hierarchy& H, EvaluationResult& result, double remaining) const {
#ifdef HAVE_MUELU_BELOS
    TEUCHOS_TEST_FOR_EXCEPTION(ToLower(spec_.evaluation.objective_aggregation) != "mean",
                               std::runtime_error,
                               "MueLu autotune C++ evaluator currently supports only mean objective aggregation");

    const auto one  = Teuchos::ScalarTraits<SC>::one();
    const auto zero = Teuchos::ScalarTraits<SC>::zero();

    Teuchos::RCP<MultiVector> xExact =
        Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(op_->getDomainMap(), 1);
    Teuchos::RCP<MultiVector> rhs =
        Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(op_->getRangeMap(), 1);
    xExact->putScalar(one);
    rhs->putScalar(zero);
    op_->apply(*xExact, *rhs, Teuchos::NO_TRANS, one, zero);

    const int reruns   = std::max(1, spec_.evaluation.reruns);
    double solveTime   = 0.0;
    int iterationCount = 0;
    bool converged     = true;

    auto runOneSolve = [&]() {
      const auto outcome = SolveWith(H, rhs);
      return std::make_pair(outcome.ret, std::make_pair(outcome.seconds, outcome.iterations));
    };

    const auto comm = op_->getDomainMap()->getComm();
    double elapsed  = 0.0;
    auto overLimit  = [&](double seconds) {
      if (remaining <= 0.0) return false;
      double slowest = 0.0;
      Teuchos::reduceAll<int, double>(*comm, Teuchos::REDUCE_MAX, seconds, Teuchos::outArg(slowest));
      elapsed += slowest;
      return elapsed > remaining;
    };
    auto limitMessage = [&]() {
      std::ostringstream os;
      os << "Solve stopped: setup plus solve time exceeded the 'max seconds per candidate' limit of "
         << spec_.max_seconds_per_candidate << " s";
      return os.str();
    };

    if (spec_.evaluation.warmup_solve) {
      const auto warmup = runOneSolve();
      if (overLimit(warmup.second.first)) {
        result.message = limitMessage();
        return true;
      }
    }

    int completed = 0;
    for (int i = 0; i < reruns; ++i) {
      const auto solve = runOneSolve();
      solveTime += solve.second.first;
      iterationCount += solve.second.second;
      converged = converged && (solve.first == Belos::Converged);
      ++completed;
      if (overLimit(solve.second.first)) {
        result.metrics.solveTime      = solveTime / static_cast<double>(completed);
        result.metrics.iterationCount = iterationCount / completed;
        result.metrics.converged      = converged;
        result.message                = limitMessage();
        return true;
      }
    }

    result.metrics.solveTime      = solveTime / static_cast<double>(reruns);
    result.metrics.iterationCount = iterationCount / reruns;
    result.metrics.converged      = converged;
    if (!converged) {
      result.message = "Belos solve did not converge for MueLu autotune candidate evaluation";
    }
    return false;
#else
    TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                               "MueLu autotune solve-time evaluation requires MueLu_ENABLE_Belos=ON and Belos_ENABLE_Xpetra=ON");
    return false;
#endif
  }

  Teuchos::RCP<Matrix> op_;
  Teuchos::ParameterList baseParams_;
  Teuchos::ParameterList fullParams_;
  ParsedSpec spec_;

  std::vector<CandidateEvaluationRecord> history_;
  bool hasBest_         = false;
  double bestObjective_ = std::numeric_limits<double>::max();
  Candidate bestCandidate_;
  Teuchos::ParameterList bestParams_;
  Teuchos::RCP<Hierarchy> bestHierarchy_;
  std::string pendingCandidateId_;
  int pendingEvaluationIndex_ = -1;
  bool baselineNext_          = false;
};

}  // namespace Autotune
}  // namespace MueLu

#endif  // MUELU_TUNINGEVALUATOR_HPP
