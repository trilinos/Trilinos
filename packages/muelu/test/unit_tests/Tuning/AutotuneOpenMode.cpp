// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

// Unit tests for autotune open mode: parsing, allowed/frozen matching,
// JSON-to-candidate conversion, and loop accounting for invalid proposals.

#include <deque>
#include <string>
#include <vector>

#include <Teuchos_Array.hpp>
#include <Teuchos_ParameterList.hpp>
#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_any.hpp>

#include <Tpetra_Core.hpp>

#include "MueLu_config.hpp"
#include "MueLu_AutotuneJson.hpp"
#include "MueLu_AutotuneParameterList.hpp"
#include "MueLu_TuningLoop.hpp"
#ifdef HAVE_MUELU_AUTOTUNE_WORKER
#include "MueLu_WorkerTuningBackend.hpp"
#endif

namespace MueLuTests {

namespace {

namespace AT = MueLu::Autotune;

Teuchos::ParameterList OpenDeck() {
  Teuchos::ParameterList params;
  params.set("max levels", 4);
  params.set("smoother: type", "RELAXATION");
  auto& smoo = params.sublist("smoother: params");
  smoo.set("relaxation: type", "Jacobi");
  smoo.set("relaxation: sweeps", 1);
  smoo.set("relaxation: damping factor", 0.7);
  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.sublist("worker").set("argv", Teuchos::Array<std::string>{"python3", "worker.py"});
  return params;
}

AT::ParsedSpec OpenSpec() {
  return AT::ParseAndValidateAutotuneList(OpenDeck());
}

AT::WorkerMessage ParseCandidate(const std::string& parameters,
                                 const AT::ParsedSpec& spec,
                                 const Teuchos::ParameterList& base) {
  return AT::ParseWorkerMessage("{\"type\":\"candidate\",\"candidate_id\":\"0\",\"parameters\":" + parameters + "}",
                                spec, &base);
}

bool Contains(const std::string& haystack, const std::string& needle) {
  return haystack.find(needle) != std::string::npos;
}

// Backend that replays a fixed list of requests.
class ScriptedBackend : public AT::TuningBackend {
 public:
  explicit ScriptedBackend(std::deque<AT::CandidateRequest> script)
    : script_(std::move(script)) {}

  void initialize(const AT::ParsedSpec&, const Teuchos::ParameterList&) override {}

  AT::CandidateRequest ask() override {
    if (script_.empty()) {
      AT::CandidateRequest stop;
      stop.stop = true;
      return stop;
    }
    auto request = script_.front();
    script_.pop_front();
    return request;
  }

  void tell(const std::string&, const AT::Candidate&, const AT::EvaluationResult& result) override {
    told.push_back(result.status);
  }

  AT::BackendSummary finalize() override { return AT::BackendSummary(); }

  std::vector<std::string> told;

 private:
  std::deque<AT::CandidateRequest> script_;
};

AT::CandidateRequest ValidRequest(int value) {
  AT::CandidateRequest r;
  r.hasCandidate            = true;
  r.candidateId             = std::to_string(value);
  r.candidate["max levels"] = value;
  return r;
}

AT::CandidateRequest InvalidRequest() {
  AT::CandidateRequest r;
  r.hasCandidate  = true;
  r.candidateId   = "bad";
  r.invalid       = true;
  r.invalidReason = "Unknown MueLu parameter 'foo'";
  return r;
}

class RecordingEvaluator : public AT::CandidateEvaluator {
 public:
  AT::EvaluationResult evaluate(const AT::Candidate& candidate) override {
    ++evaluated;
    AT::EvaluationResult result;
    auto it          = candidate.find("max levels");
    result.objective = it == candidate.end() ? 0.0 : static_cast<double>(Teuchos::any_cast<int>(it->second));
    return result;
  }

  void recordInvalid(const std::string&, const AT::Candidate&, const AT::EvaluationResult& result) override {
    invalidMessages.push_back(result.message);
  }

  int evaluated = 0;
  std::vector<std::string> invalidMessages;
};

}  // namespace

// ---------------------------------------------------------------------------
// Parsing and mode selection

TEUCHOS_UNIT_TEST(AutotuneOpenMode, NoSearchSpaceSelectsOpenMode) {
  auto params = OpenDeck();
  auto& gt    = params.sublist("autotune");
  gt.set("problem description", "2D Poisson");
  gt.set("allowed parameters", Teuchos::Array<std::string>{"smoother: *", "max levels"});
  gt.set("frozen parameters", Teuchos::Array<std::string>{"problem: type"});
  gt.set("max seconds per candidate", 30.0);

  const auto spec = AT::ParseAndValidateAutotuneList(params);
  TEST_EQUALITY(static_cast<int>(spec.search_mode), static_cast<int>(AT::SearchMode::Open));
  TEST_EQUALITY(spec.problem_description, "2D Poisson");
  TEST_EQUALITY(spec.allowed_parameters.size(), 2);
  TEST_EQUALITY(spec.frozen_parameters.size(), 1);
  TEST_FLOATING_EQUALITY(spec.max_seconds_per_candidate, 30.0, 1e-15);
  TEST_ASSERT(spec.search_parameters.empty());
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, DefaultsAreEmpty) {
  const auto spec = OpenSpec();
  TEST_ASSERT(spec.problem_description.empty());
  TEST_ASSERT(spec.allowed_parameters.empty());
  TEST_ASSERT(spec.frozen_parameters.empty());
  TEST_EQUALITY(spec.max_seconds_per_candidate, 0.0);
  TEST_EQUALITY(spec.max_consecutive_invalid, 3);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, BaselineAndVerificationDefaults) {
  // Worker backend: baseline on.  Fixed backend: off (it starts from a
  // baseline candidate already).  Verification is on for both.
  auto spec = OpenSpec();
  TEST_ASSERT(spec.evaluate_baseline);
  TEST_ASSERT(spec.verify_best_candidate);

  Teuchos::ParameterList fixed;
  auto& gt = fixed.sublist("autotune");
  gt.set("enabled", true);
  auto& sweeps = gt.sublist("search space").sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);
  spec = AT::ParseAndValidateAutotuneList(fixed);
  TEST_ASSERT(!spec.evaluate_baseline);
  TEST_ASSERT(spec.verify_best_candidate);

  auto deck = OpenDeck();
  deck.sublist("autotune").set("evaluate baseline", false);
  deck.sublist("autotune").set("verify best candidate", false);
  spec = AT::ParseAndValidateAutotuneList(deck);
  TEST_ASSERT(!spec.evaluate_baseline);
  TEST_ASSERT(!spec.verify_best_candidate);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, InitMessageCarriesBaseline) {
  const auto deck = OpenDeck();
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  AT::EvaluationResult baseline;
  baseline.objective              = 1.5;
  baseline.metrics.iterationCount = 12;
  const auto init                 = AT::BuildWorkerInitMessage(spec, AT::StripAutotuneSublist(deck), AT::ProblemFacts(), &baseline);
  TEST_ASSERT(Contains(init, "\"baseline\":{\"status\":\"success\",\"objective\":1.5"));
  TEST_ASSERT(Contains(init, "\"iteration_count\":12"));
  TEST_ASSERT(!Contains(AT::BuildWorkerInitMessage(spec, AT::StripAutotuneSublist(deck), AT::ProblemFacts()), "\"baseline\""));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, SearchSpaceWithAllowedOrFrozenThrows) {
  for (const std::string key : {"allowed parameters", "frozen parameters"}) {
    auto params  = OpenDeck();
    auto& gt     = params.sublist("autotune");
    auto& sweeps = gt.sublist("search space").sublist("relaxation: sweeps");
    sweeps.set("type", "integer");
    sweeps.set("min", 1);
    sweeps.set("max", 4);
    gt.set(key, Teuchos::Array<std::string>{"max levels"});
    TEST_THROW(AT::ParseAndValidateAutotuneList(params), std::runtime_error);
  }
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, DeclaredModeStillParses) {
  auto params  = OpenDeck();
  auto& sweeps = params.sublist("autotune").sublist("search space").sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);
  const auto spec = AT::ParseAndValidateAutotuneList(params);
  TEST_EQUALITY(static_cast<int>(spec.search_mode), static_cast<int>(AT::SearchMode::Declared));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, OpenModeRequiresWorker) {
  Teuchos::ParameterList params;
  params.sublist("autotune").set("enabled", true);
  TEST_THROW(AT::ParseAndValidateAutotuneList(params), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, OpenModeRejectsAdvancedSyntax) {
  auto params = OpenDeck();
  params.sublist("Hierarchy");
  TEST_THROW(AT::ParseAndValidateAutotuneList(params), std::runtime_error);

  auto mlDeck = OpenDeck();
  mlDeck.set("parameterlist: syntax", "ml");
  TEST_THROW(AT::ParseAndValidateAutotuneList(mlDeck), std::runtime_error);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, UnknownPatternNameThrows) {
  auto params = OpenDeck();
  params.sublist("autotune").set("allowed parameters", Teuchos::Array<std::string>{"smoothr: type"});
  TEST_THROW(AT::ParseAndValidateAutotuneList(params), std::runtime_error);

  // Ifpack2 leaf names, paths and wildcards are accepted.
  params.sublist("autotune").set("allowed parameters", Teuchos::Array<std::string>{"relaxation: sweeps", "smoother: params||foo", "aggregation: *"});
  TEST_NOTHROW(AT::ParseAndValidateAutotuneList(params));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, NegativeTimeLimitThrows) {
  auto params = OpenDeck();
  params.sublist("autotune").set("max seconds per candidate", -1.0);
  TEST_THROW(AT::ParseAndValidateAutotuneList(params), std::runtime_error);
}

// ---------------------------------------------------------------------------
// Allowed / frozen matching

TEUCHOS_UNIT_TEST(AutotuneOpenMode, PatternMatching) {
  // Exact path and leaf name.
  TEST_ASSERT(AT::MatchesParameterPattern("max levels", "max levels"));
  TEST_ASSERT(AT::MatchesParameterPattern("relaxation: sweeps", "smoother: params||relaxation: sweeps"));
  TEST_ASSERT(AT::MatchesParameterPattern("smoother: params||relaxation: sweeps", "smoother: params||relaxation: sweeps"));
  // A sublist name covers its contents.
  TEST_ASSERT(AT::MatchesParameterPattern("smoother: params", "smoother: params||relaxation: sweeps"));
  // Prefix wildcard, on the full path or on the leaf.
  TEST_ASSERT(AT::MatchesParameterPattern("smoother: *", "smoother: type"));
  TEST_ASSERT(AT::MatchesParameterPattern("smoother: *", "smoother: params||relaxation: sweeps"));
  TEST_ASSERT(AT::MatchesParameterPattern("relaxation: *", "smoother: params||relaxation: sweeps"));
  // Non-matches.
  TEST_ASSERT(!AT::MatchesParameterPattern("max levels", "coarse: max size"));
  TEST_ASSERT(!AT::MatchesParameterPattern("smoother: *", "coarse: type"));
  TEST_ASSERT(!AT::MatchesParameterPattern("smoother: param", "smoother: params||relaxation: sweeps"));
  TEST_ASSERT(!AT::MatchesParameterPattern("relaxation: sweeps", "relaxation: sweeps extra"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, FrozenWinsOverAllowed) {
  auto spec               = OpenSpec();
  spec.allowed_parameters = {"smoother: *"};
  spec.frozen_parameters  = {"smoother: type"};

  AT::Candidate c;
  c["smoother: params||relaxation: sweeps"] = 2;
  TEST_ASSERT(AT::CheckCandidatePermissions(c, spec).empty());

  c["smoother: type"] = std::string("CHEBYSHEV");
  TEST_ASSERT(Contains(AT::CheckCandidatePermissions(c, spec), "frozen"));

  AT::Candidate notAllowed;
  notAllowed["max levels"] = 3;
  TEST_ASSERT(Contains(AT::CheckCandidatePermissions(notAllowed, spec), "allowed parameters"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, AlwaysFrozenKeys) {
  const auto spec = OpenSpec();  // empty allowed list: any valid key
  for (const std::string key : {"verbosity", "user data||Coordinates", "hierarchy label", "parameterlist: syntax",
                                "autotune||max evaluations", "level 1||smoother: type", "aggregation: output file: iter"}) {
    AT::Candidate c;
    c[key] = 1;
    TEST_ASSERT(Contains(AT::CheckCandidatePermissions(c, spec), "frozen"));
  }
  const auto frozen = AT::EffectiveFrozenParameters(spec);
  TEST_ASSERT(std::find(frozen.begin(), frozen.end(), "verbosity") != frozen.end());
}

// ---------------------------------------------------------------------------
// JSON to candidate conversion

TEUCHOS_UNIT_TEST(AutotuneOpenMode, CandidateTypesComeFromSchemas) {
  const auto deck = OpenDeck();
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  const auto base = AT::StripAutotuneSublist(deck);

  // "aggregation: drop tol" is a double in the master list even when written
  // as 0; "relaxation: damping factor" is a double in the base deck.
  const auto m = ParseCandidate(
      "{\"max levels\":3,\"aggregation: drop tol\":0,\"aggregation: type\":\"uncoupled\","
      "\"smoother: params\":{\"relaxation: sweeps\":2,\"relaxation: damping factor\":1}}",
      spec, base);

  TEST_ASSERT(!m.candidateInvalid);
  TEST_EQUALITY(Teuchos::any_cast<int>(m.candidate.at("max levels")), 3);
  TEST_EQUALITY(Teuchos::any_cast<double>(m.candidate.at("aggregation: drop tol")), 0.0);
  TEST_EQUALITY(Teuchos::any_cast<std::string>(m.candidate.at("aggregation: type")), "uncoupled");
  TEST_EQUALITY(Teuchos::any_cast<int>(m.candidate.at("smoother: params||relaxation: sweeps")), 2);
  TEST_EQUALITY(Teuchos::any_cast<double>(m.candidate.at("smoother: params||relaxation: damping factor")), 1.0);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, Ifpack2SchemaTypesNewSublistEntries) {
  Teuchos::ParameterList deck = OpenDeck();
  deck.remove("smoother: params");
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  const auto base = AT::StripAutotuneSublist(deck);

  const auto m = ParseCandidate("{\"smoother: params\":{\"relaxation: damping factor\":1,\"chebyshev: degree\":3}}",
                                spec, base);
  TEST_ASSERT(!m.candidateInvalid);
  TEST_EQUALITY(Teuchos::any_cast<double>(m.candidate.at("smoother: params||relaxation: damping factor")), 1.0);
  TEST_EQUALITY(Teuchos::any_cast<int>(m.candidate.at("smoother: params||chebyshev: degree")), 3);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, MasterListArrayType) {
  const auto deck = OpenDeck();
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  const auto base = AT::StripAutotuneSublist(deck);

  const auto m = ParseCandidate("{\"aggregation: distance laplacian directional weights\":[1,1,0.5]}", spec, base);
  TEST_ASSERT(!m.candidateInvalid);
  const auto weights = Teuchos::any_cast<Teuchos::Array<double>>(m.candidate.at("aggregation: distance laplacian directional weights"));
  TEST_EQUALITY(weights.size(), 3);
  TEST_EQUALITY(weights[2], 0.5);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, InvalidCandidates) {
  const auto deck = OpenDeck();
  auto spec       = AT::ParseAndValidateAutotuneList(deck);
  const auto base = AT::StripAutotuneSublist(deck);

  struct Case {
    std::string json;
    std::string expect;
  };
  const std::vector<Case> cases = {
      {"{\"smoother: tpye\":\"CHEBYSHEV\"}", "did you mean 'smoother: type'"},
      {"{\"not a muelu parameter at all\":1}", "Unknown MueLu parameter"},
      {"{\"verbosity\":\"high\"}", "frozen"},
      {"{\"level 1\":{\"smoother: type\":\"CHEBYSHEV\"}}", "Unknown MueLu parameter 'level 1'"},
      {"{\"max levels\":\"four\"}", "expects type int"},
      {"{\"max levels\":2.5}", "expects type int"},
      {"{\"smoother: type\":{\"a\":1}}", "not a sublist"},
      {"{\"smoother: params\":3}", "is a sublist"},
      {"{}", "does not change any parameter"},
      {"[1,2]", "must be a JSON object"},
  };
  for (const auto& c : cases) {
    const auto m = ParseCandidate(c.json, spec, base);
    out << c.json << " -> " << m.invalidReason << std::endl;
    TEST_ASSERT(m.candidateInvalid);
    TEST_ASSERT(Contains(m.invalidReason, c.expect));
  }

  // Unknown keys are never dropped silently.
  const auto mixed = ParseCandidate("{\"max levels\":3,\"bogus key\":1}", spec, base);
  TEST_ASSERT(mixed.candidateInvalid);

  // A missing 'parameters' object is invalid, not a protocol error.
  const auto missing = AT::ParseWorkerMessage("{\"type\":\"candidate\",\"candidate_id\":\"0\"}", spec, &base);
  TEST_ASSERT(missing.candidateInvalid);

  // User-frozen and not-allowed keys.
  spec.frozen_parameters  = {"problem: type"};
  spec.allowed_parameters = {"smoother: *"};
  TEST_ASSERT(Contains(ParseCandidate("{\"problem: type\":\"Poisson-2D\"}", spec, base).invalidReason, "frozen"));
  TEST_ASSERT(Contains(ParseCandidate("{\"max levels\":3}", spec, base).invalidReason, "allowed parameters"));
  TEST_ASSERT(!ParseCandidate("{\"smoother: params\":{\"relaxation: sweeps\":3}}", spec, base).candidateInvalid);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, NullRemovesAndTypeChangeDropsStaleParams) {
  const auto deck = OpenDeck();
  auto spec       = AT::ParseAndValidateAutotuneList(deck);
  const auto base = AT::StripAutotuneSublist(deck);

  // Explicit null.
  auto m = ParseCandidate("{\"max levels\":null}", spec, base);
  TEST_ASSERT(!m.candidateInvalid);
  TEST_ASSERT(AT::IsRemoval(m.candidate.at("max levels")));

  // Changing the smoother type drops the Jacobi-specific params, and the new
  // params are applied on a clean sublist.
  m = ParseCandidate("{\"smoother: type\":\"CHEBYSHEV\",\"smoother: params\":{\"chebyshev: degree\":3}}", spec, base);
  TEST_ASSERT(!m.candidateInvalid);
  TEST_ASSERT(AT::IsRemoval(m.candidate.at("smoother: params")));
  Teuchos::ParameterList applied(base);
  AT::ApplyCandidateToParameterList(m.candidate, applied);
  TEST_EQUALITY(applied.get<std::string>("smoother: type"), "CHEBYSHEV");
  TEST_EQUALITY(applied.sublist("smoother: params").get<int>("chebyshev: degree"), 3);
  TEST_ASSERT(!applied.sublist("smoother: params").isParameter("relaxation: type"));
  TEST_EQUALITY(applied.get<int>("max levels"), 4);

  // Keeping the same type keeps the base params (merge).
  m = ParseCandidate("{\"smoother: type\":\"RELAXATION\",\"smoother: params\":{\"relaxation: sweeps\":3}}", spec, base);
  TEST_ASSERT(!m.candidateInvalid);
  TEST_ASSERT(m.candidate.find("smoother: params") == m.candidate.end());
  Teuchos::ParameterList merged(base);
  AT::ApplyCandidateToParameterList(m.candidate, merged);
  TEST_EQUALITY(merged.sublist("smoother: params").get<int>("relaxation: sweeps"), 3);
  TEST_EQUALITY(merged.sublist("smoother: params").get<std::string>("relaxation: type"), "Jacobi");

  // The implied removal respects frozen keys and says why.
  spec.frozen_parameters = {"smoother: params"};
  m                      = ParseCandidate("{\"smoother: type\":\"CHEBYSHEV\"}", spec, base);
  TEST_ASSERT(m.candidateInvalid);
  TEST_ASSERT(Contains(m.invalidReason, "discards"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, UnicodeEscapesInStrings) {
  const auto deck = OpenDeck();
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  const auto base = AT::StripAutotuneSublist(deck);
  const auto m    = ParseCandidate("{\"aggregation: type\":\"uncoupled\\u00e9\"}", spec, base);
  TEST_ASSERT(!m.candidateInvalid);
  TEST_EQUALITY(Teuchos::any_cast<std::string>(m.candidate.at("aggregation: type")), "uncoupled\xc3\xa9");
}

// ---------------------------------------------------------------------------
// Protocol messages

TEUCHOS_UNIT_TEST(AutotuneOpenMode, InitMessageContents) {
  auto deck = OpenDeck();
  deck.sublist("autotune").set("problem description", "2D \"Poisson\"");
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  auto base       = AT::StripAutotuneSublist(deck);
  base.sublist("user data").set("Coordinates", Teuchos::rcp(new int(0)));

  AT::ProblemFacts facts;
  facts.available  = true;
  facts.globalRows = 3600;
  facts.userData   = {"Coordinates"};

  const auto init = AT::BuildWorkerInitMessage(spec, base, facts);
  out << init << std::endl;
  TEST_ASSERT(Contains(init, "\"version\":2"));
  TEST_ASSERT(Contains(init, "\"mode\":\"open\""));
  const auto begin = init.find("\"base_parameters\":");
  const auto end   = init.find(",\"allowed\":");
  TEST_ASSERT(begin != std::string::npos && end != std::string::npos && begin < end);
  const auto baseJson = init.substr(begin, end - begin);
  TEST_ASSERT(Contains(baseJson, "\"relaxation: damping factor\":0.69999999999999996"));
  TEST_ASSERT(!Contains(baseJson, "autotune"));
  TEST_ASSERT(!Contains(baseJson, "user data"));
  TEST_ASSERT(Contains(init, "\"frozen\":[\"autotune\""));
  TEST_ASSERT(Contains(init, "\"description\":\"2D \\\"Poisson\\\"\""));
  TEST_ASSERT(Contains(init, "\"global_rows\":3600"));
  TEST_ASSERT(Contains(init, "\"symmetry_estimate\":null"));
  TEST_ASSERT(Contains(init, "\"user_data\":[\"Coordinates\"]"));
  TEST_ASSERT(Contains(init, "\"max_consecutive_invalid\":3"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, DeclaredInitKeepsSearchSpace) {
  auto deck    = OpenDeck();
  auto& sweeps = deck.sublist("autotune").sublist("search space").sublist("relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);
  const auto spec = AT::ParseAndValidateAutotuneList(deck);
  const auto init = AT::BuildWorkerInitMessage(spec);
  TEST_ASSERT(Contains(init, "\"mode\":\"declared\""));
  TEST_ASSERT(Contains(init, "\"search_space\":[{\"name\":\"relaxation: sweeps\""));
  TEST_ASSERT(!Contains(init, "base_parameters"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, TellMessageContents) {
  AT::Candidate c;
  c["smoother: params"]                    = AT::RemoveParameter();
  c["smoother: params||chebyshev: degree"] = 3;
  c["smoother: type"]                      = std::string("CHEBYSHEV");

  AT::EvaluationResult r;
  r.objective                    = 0.5;
  r.hierarchy.available          = true;
  r.hierarchy.levels             = 2;
  r.hierarchy.rowsPerLevel       = {100, 10};
  r.hierarchy.nnzPerLevel        = {300, 30};
  r.hierarchy.operatorComplexity = 1.1;
  r.hierarchy.coarseSolver       = "KLU";

  const auto open = AT::BuildWorkerTellMessage("7", c, r, AT::SearchMode::Open);
  out << open << std::endl;
  TEST_ASSERT(Contains(open, "\"applied_parameters\":{\"smoother: params\":{\"chebyshev: degree\":3},\"smoother: type\":\"CHEBYSHEV\"}"));
  TEST_ASSERT(Contains(open, "\"removed_parameters\":[\"smoother: params\"]"));
  TEST_ASSERT(Contains(open, "\"hierarchy\":{\"levels\":2,\"rows_per_level\":[100,10]"));
  TEST_ASSERT(Contains(open, "\"coarse_solver\":\"KLU\""));
  TEST_ASSERT(!Contains(open, "\"candidate\":"));

  r.status           = "invalid";
  r.message          = "Unknown MueLu parameter 'x'";
  r.hierarchy        = AT::HierarchyStats();
  const auto invalid = AT::BuildWorkerTellMessage("8", c, r, AT::SearchMode::Open);
  TEST_ASSERT(Contains(invalid, "\"status\":\"invalid\""));
  TEST_ASSERT(Contains(invalid, "\"message\":\"Unknown MueLu parameter 'x'\""));
  TEST_ASSERT(!Contains(invalid, "applied_parameters"));
  TEST_ASSERT(!Contains(invalid, "hierarchy"));

  AT::Candidate flat;
  flat["relaxation: sweeps"] = 2;
  const auto declared        = AT::BuildWorkerTellMessage("9", flat, AT::EvaluationResult());
  TEST_ASSERT(Contains(declared, "\"candidate\":{\"relaxation: sweeps\":2}"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, ReadyModesParse) {
  const auto spec = OpenSpec();
  const auto v2   = AT::ParseWorkerMessage("{\"type\":\"ready\",\"version\":2,\"modes\":[\"declared\",\"open\"]}", spec);
  TEST_ASSERT(v2.hasModes);
  TEST_EQUALITY(v2.version, 2);
  TEST_EQUALITY(v2.modes.size(), 2);
  const auto v1 = AT::ParseWorkerMessage("{\"type\":\"ready\",\"version\":1}", spec);
  TEST_ASSERT(!v1.hasModes);
}

// ---------------------------------------------------------------------------
// Loop accounting

TEUCHOS_UNIT_TEST(AutotuneOpenMode, InvalidProposalsDoNotUseBudget) {
  auto spec            = OpenSpec();
  spec.max_evaluations = 2;
  ScriptedBackend backend({ValidRequest(3), InvalidRequest(), InvalidRequest(), ValidRequest(2), ValidRequest(5)});
  RecordingEvaluator evaluator;
  const auto summary = AT::RunTuningLoop(spec, backend, evaluator, Teuchos::ParameterList());

  TEST_EQUALITY(evaluator.evaluated, 2);
  TEST_EQUALITY(evaluator.invalidMessages.size(), 2);
  TEST_EQUALITY(evaluator.invalidMessages[0], "Unknown MueLu parameter 'foo'");
  TEST_EQUALITY(summary.evaluationsPerformed, 2);
  const std::vector<std::string> expected = {"success", "invalid", "invalid", "success"};
  TEST_COMPARE_ARRAYS(backend.told, expected);
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, StopsAfterThreeConsecutiveInvalid) {
  auto spec            = OpenSpec();
  spec.max_evaluations = 10;
  ScriptedBackend backend({ValidRequest(3), InvalidRequest(), InvalidRequest(), InvalidRequest(), ValidRequest(2)});
  RecordingEvaluator evaluator;
  const auto summary = AT::RunTuningLoop(spec, backend, evaluator, Teuchos::ParameterList());

  TEST_EQUALITY(evaluator.evaluated, 1);
  TEST_EQUALITY(backend.told.size(), 4);
  TEST_EQUALITY(summary.evaluationsPerformed, 1);
  TEST_ASSERT(Contains(summary.message, "3 consecutive invalid"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, ValidProposalResetsInvalidStreak) {
  auto spec            = OpenSpec();
  spec.max_evaluations = 10;
  ScriptedBackend backend({InvalidRequest(), InvalidRequest(), ValidRequest(3), InvalidRequest(), InvalidRequest(), ValidRequest(2)});
  RecordingEvaluator evaluator;
  const auto summary = AT::RunTuningLoop(spec, backend, evaluator, Teuchos::ParameterList());
  TEST_EQUALITY(evaluator.evaluated, 2);
  TEST_EQUALITY(backend.told.size(), 6);
  TEST_ASSERT(!Contains(summary.message, "consecutive invalid"));
}

// ---------------------------------------------------------------------------
// Fake worker (newline-delimited JSON over a pipe)

#ifdef HAVE_MUELU_AUTOTUNE_WORKER
TEUCHOS_UNIT_TEST(AutotuneOpenMode, FakeWorkerOpenScript) {
  auto comm = Tpetra::getDefaultComm();
  auto deck = OpenDeck();
  deck.sublist("autotune").set("max evaluations", 2);
  deck.sublist("autotune").sublist("worker").set("argv", Teuchos::Array<std::string>{"python3", MUELU_AUTOTUNE_FAKE_WORKER, "--script", "basic"});
  const auto spec = AT::ParseAndValidateAutotuneList(deck);

  AT::WorkerTuningBackend backend(comm);
  RecordingEvaluator evaluator;
  const auto summary = AT::RunTuningLoop(spec, backend, evaluator, AT::StripAutotuneSublist(deck));

  TEST_EQUALITY(evaluator.evaluated, 2);
  TEST_EQUALITY(evaluator.invalidMessages.size(), 1);
  if (!evaluator.invalidMessages.empty()) TEST_ASSERT(Contains(evaluator.invalidMessages[0], "smoother: tpye"));
  TEST_EQUALITY(summary.evaluationsPerformed, 2);
  TEST_EQUALITY(summary.status, "success");
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, FakeWorkerInvalidStreakStops) {
  auto comm = Tpetra::getDefaultComm();
  auto deck = OpenDeck();
  deck.sublist("autotune").set("max evaluations", 5);
  deck.sublist("autotune").sublist("worker").set("argv", Teuchos::Array<std::string>{"python3", MUELU_AUTOTUNE_FAKE_WORKER, "--script", "invalid-streak"});
  deck.sublist("autotune").set("frozen parameters", Teuchos::Array<std::string>{"problem: type"});
  const auto spec = AT::ParseAndValidateAutotuneList(deck);

  AT::WorkerTuningBackend backend(comm);
  RecordingEvaluator evaluator;
  const auto summary = AT::RunTuningLoop(spec, backend, evaluator, AT::StripAutotuneSublist(deck));

  TEST_EQUALITY(evaluator.evaluated, 0);
  TEST_EQUALITY(evaluator.invalidMessages.size(), 3);
  TEST_ASSERT(Contains(summary.message, "3 consecutive invalid"));
}

TEUCHOS_UNIT_TEST(AutotuneOpenMode, Version1WorkerRejectedInOpenMode) {
  auto comm = Tpetra::getDefaultComm();
  auto deck = OpenDeck();
  deck.sublist("autotune").sublist("worker").set("argv", Teuchos::Array<std::string>{"python3", MUELU_AUTOTUNE_FAKE_WORKER, "--v1"});
  const auto spec = AT::ParseAndValidateAutotuneList(deck);

  AT::WorkerTuningBackend backend(comm);
  RecordingEvaluator evaluator;
  TEST_THROW(AT::RunTuningLoop(spec, backend, evaluator, AT::StripAutotuneSublist(deck)), std::runtime_error);
  backend.shutdown();
}
#endif

}  // namespace MueLuTests
