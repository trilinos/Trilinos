// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_Array.hpp>
#include <Teuchos_ParameterList.hpp>
#include <Teuchos_RCP.hpp>
#include <Teuchos_any.hpp>

#include <Teuchos_CommHelpers.hpp>
#include <Tpetra_Core.hpp>
#include <Tpetra_Map.hpp>

#include "MueLu_config.hpp"
#include "MueLu_FixedTuningBackend.hpp"
#include "MueLu_AutotuneParameterList.hpp"
#include "MueLu_TuningEvaluator.hpp"
#ifdef HAVE_MUELU_AUTOTUNE_WORKER
#include "MueLu_WorkerTuningBackend.hpp"
#endif
#include "MueLu_TuningLoop.hpp"

namespace MueLuTests {

namespace {

class SumEvaluator : public MueLu::Autotune::CandidateEvaluator {
 public:
  MueLu::Autotune::EvaluationResult evaluate(const MueLu::Autotune::Candidate& candidate) override {
    MueLu::Autotune::EvaluationResult result;
    result.objective = 0.0;
    for (const auto& kv : candidate) {
      if (kv.second.type() == typeid(int)) {
        result.objective += Teuchos::any_cast<int>(kv.second);
      } else if (kv.second.type() == typeid(double)) {
        result.objective += Teuchos::any_cast<double>(kv.second);
      }
    }
    return result;
  }
};

MueLu::Autotune::Candidate RunFixedBackend(const MueLu::Autotune::ParsedSpec& spec,
                                           const Teuchos::ParameterList& baseParams) {
  MueLu::Autotune::FixedTuningBackend backend;
  SumEvaluator evaluator;
  const auto summary = MueLu::Autotune::RunTuningLoop(spec, backend, evaluator, baseParams);
  return summary.bestCandidate;
}

}  // namespace

TEUCHOS_UNIT_TEST(AutotuneParameterList, ParseMinimalValidSpec) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("objective", "setup time");
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  const auto spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);

  TEST_ASSERT(spec.enabled);
  TEST_EQUALITY(spec.search_parameters.size(), 1);
  TEST_EQUALITY(spec.search_parameters[0].muelu_key, "relaxation: sweeps");
  TEST_EQUALITY(static_cast<int>(spec.search_parameters[0].type), static_cast<int>(MueLu::Autotune::ParamType::Integer));
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, ObjectiveFromMetricsUsesRequestedMetric) {
  MueLu::Autotune::ParsedSpec spec;
  MueLu::Autotune::EvaluationMetrics metrics;
  metrics.setupTime      = 2.0;
  metrics.solveTime      = 5.0;
  metrics.totalTime      = 7.0;
  metrics.iterationCount = 11;

  spec.objective = MueLu::Autotune::Objective::SetupTime;
  TEST_EQUALITY(MueLu::Autotune::ObjectiveFromMetrics(spec, metrics), 2.0);

  spec.objective = MueLu::Autotune::Objective::SolveTime;
  TEST_EQUALITY(MueLu::Autotune::ObjectiveFromMetrics(spec, metrics), 5.0);

  spec.objective = MueLu::Autotune::Objective::TotalTime;
  TEST_EQUALITY(MueLu::Autotune::ObjectiveFromMetrics(spec, metrics), 7.0);

  spec.objective = MueLu::Autotune::Objective::IterationCount;
  TEST_EQUALITY(MueLu::Autotune::ObjectiveFromMetrics(spec, metrics), 11.0);

  spec.objective   = MueLu::Autotune::Objective::AmortizedSolveTime;
  spec.reuse_count = 4;
  TEST_EQUALITY(MueLu::Autotune::ObjectiveFromMetrics(spec, metrics), 5.5);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, ValidBackendsParse) {
  const Teuchos::Array<std::string> backends{"fixed", "worker"};
  const Teuchos::Array<MueLu::Autotune::Backend> expected{
      MueLu::Autotune::Backend::Fixed,
      MueLu::Autotune::Backend::Worker};

  for (int i = 0; i < backends.size(); ++i) {
    Teuchos::ParameterList params;
    auto& gt = params.sublist("autotune");
    gt.set("enabled", true);
    gt.set("backend", backends[i]);
    auto& search = gt.sublist("search space");
    auto& sweeps = search.sublist("relaxation: sweeps");
    sweeps.set("type", "integer");
    sweeps.set("min", 1);
    sweeps.set("max", 4);

    const auto spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);
    TEST_ASSERT(spec.enabled);
    TEST_EQUALITY(static_cast<int>(spec.backend), static_cast<int>(expected[i]));
  }
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, BackendDefaultsFromWorkerArgv) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  auto& sweeps = gt.sublist("search space").sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  auto spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);
  TEST_EQUALITY(static_cast<int>(spec.backend), static_cast<int>(MueLu::Autotune::Backend::Fixed));

  gt.sublist("worker").set("argv", Teuchos::Array<std::string>{"python3", "worker.py"});
  spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);
  TEST_EQUALITY(static_cast<int>(spec.backend), static_cast<int>(MueLu::Autotune::Backend::Worker));
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, RemovedBackendsThrow) {
  for (const std::string name : {"python", "external-driver", "embedded"}) {
    Teuchos::ParameterList params;
    auto& gt = params.sublist("autotune");
    gt.set("enabled", true);
    gt.set("backend", name);
    auto& sweeps = gt.sublist("search space").sublist("relaxation: sweeps");
    sweeps.set("type", "integer");
    sweeps.set("min", 1);
    sweeps.set("max", 4);
    TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
  }
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, InvalidModeThrows) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("mode", "bad-mode");
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, InvalidBackendThrows) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("backend", "not-a-backend");
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, InvalidBoundsThrow) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  auto& search  = gt.sublist("search space");
  auto& dropTol = search.sublist("aggregation: drop tol");
  dropTol.set("type", "real");
  dropTol.set("min", 1.0e-2);
  dropTol.set("max", 1.0e-4);

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, InvalidActiveIfThrows) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  auto& search       = gt.sublist("search space");
  auto& smootherType = search.sublist("smoother: type");
  smootherType.set("type", "categorical");
  smootherType.set("values", Teuchos::Array<std::string>{"RELAXATION", "CHEBYSHEV"});

  auto& degree = search.sublist("chebyshev: degree");
  degree.set("type", "integer");
  degree.set("min", 2);
  degree.set("max", 6);
  degree.sublist("active if").set("not-a-tuned-key", "CHEBYSHEV");

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, LogTransformRequiresPositiveBounds) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  auto& search  = gt.sublist("search space");
  auto& dropTol = search.sublist("aggregation: drop tol");
  dropTol.set("type", "real");
  dropTol.set("transform", "log");
  dropTol.set("min", 0.0);
  dropTol.set("max", 1.0e-2);

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, ObjectiveRequiresSolveMeasurement) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("objective", "solve time");
  auto& evaluation = gt.sublist("evaluation");
  evaluation.set("measure solve", false);
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, AmortizedSolveTimeRequiresSetupAndSolveMeasurement) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("objective", "amortized solve time");
  auto& evaluation = gt.sublist("evaluation");
  evaluation.set("measure setup", true);
  evaluation.set("measure solve", false);
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  TEST_THROW(MueLu::Autotune::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, TaskParametersParseTypedValues) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  auto& task = gt.sublist("task parameters");
  task.set("matrix family", std::string("laplace1d"));
  task.set("rows", 128);
  task.set("drop tolerance", 1.0e-3);
  task.set("source", std::string("auto"));
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  const auto spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);

  TEST_ASSERT(spec.task_parameters.at("matrix family").kind == MueLu::Autotune::TaskParameterValue::Kind::String);
  TEST_ASSERT(spec.task_parameters.at("rows").kind == MueLu::Autotune::TaskParameterValue::Kind::Int);
  TEST_ASSERT(spec.task_parameters.at("drop tolerance").kind == MueLu::Autotune::TaskParameterValue::Kind::Double);
  TEST_ASSERT(spec.task_parameters.at("source").kind == MueLu::Autotune::TaskParameterValue::Kind::Auto);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, WorkerSublistParses) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("backend", "worker");
  auto& worker = gt.sublist("worker");
  worker.set("argv", Teuchos::Array<std::string>{"python3", "muelu_gptune_worker.py"});
  worker.set("startup timeout seconds", 7);
  worker.set("request timeout seconds", 11);
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  const auto spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);

  TEST_EQUALITY(spec.worker.argv.size(), 2);
  TEST_EQUALITY(spec.worker.argv[0], "python3");
  TEST_EQUALITY(spec.worker.argv[1], "muelu_gptune_worker.py");
  TEST_EQUALITY(spec.worker.startup_timeout_seconds, 7);
  TEST_EQUALITY(spec.worker.request_timeout_seconds, 11);
}

#ifdef HAVE_MUELU_AUTOTUNE_WORKER
TEUCHOS_UNIT_TEST(AutotuneParameterList, WorkerBackendUsesFakeWorker) {
  Teuchos::ParameterList baseParams;

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled                        = true;
  spec.backend                        = MueLu::Autotune::Backend::Worker;
  spec.max_evaluations                = 2;
  spec.worker.argv                    = {"python3", MUELU_AUTOTUNE_FAKE_WORKER};
  spec.worker.request_timeout_seconds = 10;

  MueLu::Autotune::SearchParameter sweeps;
  sweeps.muelu_key         = "relaxation: sweeps";
  sweeps.type              = MueLu::Autotune::ParamType::Integer;
  sweeps.has_int_bounds    = true;
  sweeps.int_min           = 1;
  sweeps.int_max           = 4;
  sweeps.has_initial_value = true;
  sweeps.initial_value     = 4;
  spec.search_parameters.push_back(sweeps);

  MueLu::Autotune::WorkerTuningBackend backend;
  SumEvaluator evaluator;
  const auto summary = MueLu::Autotune::RunTuningLoop(spec, backend, evaluator, baseParams);

  TEST_EQUALITY(summary.status, "success");
  TEST_EQUALITY(summary.evaluationsPerformed, 2);
  TEST_EQUALITY(Teuchos::any_cast<int>(summary.bestCandidate.at("relaxation: sweeps")), 1);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, WorkerBackendAgreesAcrossRanks) {
  auto comm = Tpetra::getDefaultComm();
  Teuchos::ParameterList baseParams;

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled                        = true;
  spec.backend                        = MueLu::Autotune::Backend::Worker;
  spec.max_evaluations                = 2;
  spec.worker.argv                    = {"python3", MUELU_AUTOTUNE_FAKE_WORKER};
  spec.worker.request_timeout_seconds = 10;

  MueLu::Autotune::SearchParameter sweeps;
  sweeps.muelu_key         = "relaxation: sweeps";
  sweeps.type              = MueLu::Autotune::ParamType::Integer;
  sweeps.has_int_bounds    = true;
  sweeps.int_min           = 1;
  sweeps.int_max           = 4;
  sweeps.has_initial_value = true;
  sweeps.initial_value     = 4;
  spec.search_parameters.push_back(sweeps);

  // Non-root ranks prefer the opposite candidate; only rank 0's worker decides.
  class RankEvaluator : public SumEvaluator {
   public:
    explicit RankEvaluator(int rank)
      : rank_(rank) {}
    MueLu::Autotune::EvaluationResult evaluate(const MueLu::Autotune::Candidate& candidate) override {
      auto result = SumEvaluator::evaluate(candidate);
      if (rank_ != 0) result.objective = -result.objective;
      return result;
    }

   private:
    int rank_;
  };

  MueLu::Autotune::WorkerTuningBackend backend(comm);
  RankEvaluator evaluator(comm->getRank());
  const auto summary = MueLu::Autotune::RunTuningLoop(spec, backend, evaluator, baseParams);

  const int best = Teuchos::any_cast<int>(summary.bestCandidate.at("relaxation: sweeps"));
  int minBest = 0, maxBest = 0;
  Teuchos::reduceAll<int, int>(*comm, Teuchos::REDUCE_MIN, best, Teuchos::outArg(minBest));
  Teuchos::reduceAll<int, int>(*comm, Teuchos::REDUCE_MAX, best, Teuchos::outArg(maxBest));

  TEST_EQUALITY(summary.status, "success");
  TEST_EQUALITY(summary.evaluationsPerformed, 2);
  TEST_EQUALITY(minBest, 1);
  TEST_EQUALITY(maxBest, 1);
}
#endif

TEUCHOS_UNIT_TEST(AutotuneParameterList, IsActiveHonorsActiveIfClauses) {
  MueLu::Autotune::SearchParameter degree;
  degree.muelu_key = "chebyshev: degree";
  degree.active_if.push_back({"smoother: type", "CHEBYSHEV"});

  MueLu::Autotune::Candidate activeCandidate;
  activeCandidate["smoother: type"] = std::string("CHEBYSHEV");
  TEST_ASSERT(MueLu::Autotune::IsActive(degree, activeCandidate));

  MueLu::Autotune::Candidate inactiveCandidate;
  inactiveCandidate["smoother: type"] = std::string("RELAXATION");
  TEST_ASSERT(!MueLu::Autotune::IsActive(degree, inactiveCandidate));

  MueLu::Autotune::Candidate missingCandidate;
  TEST_ASSERT(!MueLu::Autotune::IsActive(degree, missingCandidate));
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, StripAutotuneSublistRemovesOnlyAutotune) {
  Teuchos::ParameterList params;
  params.set("max levels", 3);
  params.sublist("autotune").set("enabled", true);

  const auto stripped = MueLu::Autotune::StripAutotuneSublist(params);

  TEST_ASSERT(!stripped.isSublist("autotune"));
  TEST_EQUALITY(stripped.get<int>("max levels"), 3);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, ApplyCandidateWritesValues) {
  Teuchos::ParameterList params;
  params.set("max levels", 3);

  MueLu::Autotune::Candidate candidate;
  candidate["max levels"]            = 5;
  candidate["aggregation: drop tol"] = 1.0e-3;
  candidate["smoother: type"]        = std::string("RELAXATION");

  MueLu::Autotune::ApplyCandidateToParameterList(candidate, params);

  TEST_EQUALITY(params.get<int>("max levels"), 5);
  TEST_FLOATING_EQUALITY(params.get<double>("aggregation: drop tol"), 1.0e-3, 1.0e-15);
  TEST_EQUALITY(params.get<std::string>("smoother: type"), "RELAXATION");
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, ApplyCandidateWritesNestedValues) {
  Teuchos::ParameterList params;
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  MueLu::Autotune::Candidate candidate;
  candidate["smoother: params||relaxation: sweeps"]         = 3;
  candidate["smoother: params||relaxation: damping factor"] = 0.75;

  MueLu::Autotune::ApplyCandidateToParameterList(candidate, params);

  const auto& smootherParams = params.sublist("smoother: params");
  TEST_EQUALITY(smootherParams.get<int>("relaxation: sweeps"), 3);
  TEST_FLOATING_EQUALITY(smootherParams.get<double>("relaxation: damping factor"), 0.75, 1.0e-15);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, NestedSearchSpaceKeyParses) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("smoother: params||relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);

  const auto spec = MueLu::Autotune::ParseAndValidateAutotuneList(params);
  TEST_EQUALITY(spec.search_parameters[0].muelu_key, "smoother: params||relaxation: sweeps");
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, WriteResultsLeavesTopLevelUntouchedWhenDisabled) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("set best parameters on output", false);
  params.set("max levels", 3);

  MueLu::Autotune::Candidate candidate;
  candidate["max levels"] = 7;

  MueLu::Autotune::WriteResultsToParameterList(params, candidate, 12.5, 4, "success", "placeholder");

  const auto& results = params.sublist("autotune").sublist("results");
  TEST_EQUALITY(results.get<std::string>("status"), "success");
  TEST_EQUALITY(results.sublist("best parameters").get<int>("max levels"), 7);
  TEST_EQUALITY(params.get<int>("max levels"), 3);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, WriteResultsPopulatesResultsSublist) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("set best parameters on output", true);

  MueLu::Autotune::Candidate candidate;
  candidate["max levels"]     = 7;
  candidate["smoother: type"] = std::string("CHEBYSHEV");

  MueLu::Autotune::WriteResultsToParameterList(params, candidate, 12.5, 4, "success", "placeholder");

  const auto& results = params.sublist("autotune").sublist("results");
  TEST_EQUALITY(results.get<std::string>("status"), "success");
  TEST_EQUALITY(results.get<std::string>("message"), "placeholder");
  TEST_FLOATING_EQUALITY(results.get<double>("best objective"), 12.5, 1.0e-15);
  TEST_EQUALITY(results.get<int>("evaluations performed"), 4);
  TEST_EQUALITY(results.sublist("best parameters").get<int>("max levels"), 7);
  TEST_EQUALITY(results.sublist("best parameters").get<std::string>("smoother: type"), "CHEBYSHEV");
  TEST_EQUALITY(params.get<int>("max levels"), 7);
  TEST_EQUALITY(params.get<std::string>("smoother: type"), "CHEBYSHEV");
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, WriteResultsSetsNestedValuesWhenEnabled) {
  Teuchos::ParameterList params;
  auto& gt = params.sublist("autotune");
  gt.set("set best parameters on output", true);
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  MueLu::Autotune::Candidate candidate;
  candidate["smoother: params||relaxation: sweeps"] = 4;

  MueLu::Autotune::WriteResultsToParameterList(params, candidate, 1.5, 2, "success", "fixed");

  const auto& results = params.sublist("autotune").sublist("results");
  TEST_EQUALITY(results.sublist("best parameters").get<int>("smoother: params||relaxation: sweeps"), 4);
  TEST_EQUALITY(params.sublist("smoother: params").get<int>("relaxation: sweeps"), 4);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, WriteResultsFromSummaryIncludesHistory) {
  Teuchos::ParameterList params;
  params.sublist("autotune").set("set best parameters on output", false);

  MueLu::Autotune::TuningRunSummary summary;
  summary.status                      = "success";
  summary.message                     = "selected best candidate";
  summary.bestObjective               = 2.5;
  summary.evaluationsPerformed        = 1;
  summary.hasBestCandidate            = true;
  summary.hasRetainedHierarchy        = true;
  summary.bestCandidate["max levels"] = 3;
  summary.bestParameterList.set("max levels", 3);

  MueLu::Autotune::CandidateEvaluationRecord record;
  record.evaluationIndex               = 0;
  record.candidateId                   = "candidate-0";
  record.candidate["max levels"]       = 3;
  record.result.objective              = 2.5;
  record.result.status                 = "success";
  record.result.metrics.setupTime      = 1.0;
  record.result.metrics.solveTime      = 1.5;
  record.result.metrics.totalTime      = 2.5;
  record.result.metrics.iterationCount = 7;
  record.retainedAsBest                = true;
  summary.history.push_back(record);

  MueLu::Autotune::WriteResultsToParameterList(params, summary);

  const auto& results = params.sublist("autotune").sublist("results");
  TEST_EQUALITY(results.get<std::string>("status"), "success");
  TEST_EQUALITY(results.get<bool>("has best candidate"), true);
  TEST_EQUALITY(results.get<bool>("retained best hierarchy"), true);
  TEST_EQUALITY(results.sublist("best parameters").get<int>("max levels"), 3);
  TEST_EQUALITY(results.sublist("best parameter list").get<int>("max levels"), 3);

  const auto& hist0 = results.sublist("history").sublist("0");
  TEST_EQUALITY(hist0.get<std::string>("candidate id"), "candidate-0");
  TEST_EQUALITY(hist0.get<bool>("retained as best"), true);
  TEST_EQUALITY(hist0.sublist("metrics").get<int>("iteration count"), 7);
  TEST_EQUALITY(hist0.sublist("candidate").get<int>("max levels"), 3);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, FixedBackendUsesInitialValueBeforeBaseValue) {
  Teuchos::ParameterList baseParams;
  baseParams.set("relaxation: sweeps", 2);

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled         = true;
  spec.max_evaluations = 1;

  MueLu::Autotune::SearchParameter sweeps;
  sweeps.muelu_key         = "relaxation: sweeps";
  sweeps.type              = MueLu::Autotune::ParamType::Integer;
  sweeps.has_int_bounds    = true;
  sweeps.int_min           = 1;
  sweeps.int_max           = 4;
  sweeps.has_initial_value = true;
  sweeps.initial_value     = 4;
  spec.search_parameters.push_back(sweeps);

  const auto bestCandidate = RunFixedBackend(spec, baseParams);

  TEST_EQUALITY(Teuchos::any_cast<int>(bestCandidate.at("relaxation: sweeps")), 4);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, FixedBackendUsesBaseValueWhenNoInitialValue) {
  Teuchos::ParameterList baseParams;
  baseParams.set("relaxation: sweeps", 3);

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled         = true;
  spec.max_evaluations = 1;

  MueLu::Autotune::SearchParameter sweeps;
  sweeps.muelu_key      = "relaxation: sweeps";
  sweeps.type           = MueLu::Autotune::ParamType::Integer;
  sweeps.has_int_bounds = true;
  sweeps.int_min        = 1;
  sweeps.int_max        = 4;
  spec.search_parameters.push_back(sweeps);

  const auto bestCandidate = RunFixedBackend(spec, baseParams);

  TEST_EQUALITY(Teuchos::any_cast<int>(bestCandidate.at("relaxation: sweeps")), 3);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, FixedBackendUsesNestedBaseValueWhenNoInitialValue) {
  Teuchos::ParameterList baseParams;
  baseParams.sublist("smoother: params").set("relaxation: sweeps", 3);

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled         = true;
  spec.max_evaluations = 1;

  MueLu::Autotune::SearchParameter sweeps;
  sweeps.muelu_key      = "smoother: params||relaxation: sweeps";
  sweeps.type           = MueLu::Autotune::ParamType::Integer;
  sweeps.has_int_bounds = true;
  sweeps.int_min        = 1;
  sweeps.int_max        = 4;
  spec.search_parameters.push_back(sweeps);

  const auto bestCandidate = RunFixedBackend(spec, baseParams);

  TEST_EQUALITY(Teuchos::any_cast<int>(bestCandidate.at("smoother: params||relaxation: sweeps")), 3);
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, FixedBackendFallsBackToCategoricalFirstValue) {
  Teuchos::ParameterList baseParams;

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled = true;

  MueLu::Autotune::SearchParameter smoother;
  smoother.muelu_key          = "smoother: type";
  smoother.type               = MueLu::Autotune::ParamType::Categorical;
  smoother.categorical_values = {"RELAXATION", "CHEBYSHEV"};
  spec.search_parameters.push_back(smoother);

  const auto bestCandidate = RunFixedBackend(spec, baseParams);

  TEST_EQUALITY(Teuchos::any_cast<std::string>(bestCandidate.at("smoother: type")), "RELAXATION");
}

TEUCHOS_UNIT_TEST(AutotuneParameterList, FixedBackendFallsBackToNumericMins) {
  Teuchos::ParameterList baseParams;

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled         = true;
  spec.max_evaluations = 1;

  MueLu::Autotune::SearchParameter sweeps;
  sweeps.muelu_key      = "relaxation: sweeps";
  sweeps.type           = MueLu::Autotune::ParamType::Integer;
  sweeps.has_int_bounds = true;
  sweeps.int_min        = 2;
  sweeps.int_max        = 5;
  spec.search_parameters.push_back(sweeps);

  MueLu::Autotune::SearchParameter dropTol;
  dropTol.muelu_key       = "aggregation: drop tol";
  dropTol.type            = MueLu::Autotune::ParamType::Real;
  dropTol.has_real_bounds = true;
  dropTol.real_min        = 1.0e-4;
  dropTol.real_max        = 1.0e-2;
  spec.search_parameters.push_back(dropTol);

  const auto bestCandidate = RunFixedBackend(spec, baseParams);

  TEST_EQUALITY(Teuchos::any_cast<int>(bestCandidate.at("relaxation: sweeps")), 2);
  TEST_FLOATING_EQUALITY(Teuchos::any_cast<double>(bestCandidate.at("aggregation: drop tol")), 1.0e-4, 1.0e-15);
}

}  // namespace MueLuTests
