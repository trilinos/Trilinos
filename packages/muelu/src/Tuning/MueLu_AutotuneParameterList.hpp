// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_AUTOTUNEPARAMETERLIST_HPP
#define MUELU_AUTOTUNEPARAMETERLIST_HPP

#include <map>
#include <ostream>
#include <string>
#include <vector>

#include <Teuchos_ParameterList.hpp>
#include <Teuchos_any.hpp>

namespace MueLu {
namespace Autotune {

enum class Mode {
  TuneAndBuild,
  TuneOnly
};

enum class Backend {
  Fixed,
  Worker
};

//! Declared: the deck lists a typed 'search space'.  Open: no search space;
//! the worker proposes partial MueLu parameter lists, checked against the
//! master list and the allowed/frozen lists.
enum class SearchMode {
  Declared,
  Open
};

enum class Objective {
  SetupTime,
  SolveTime,
  TotalTime,
  IterationCount,
  AmortizedSolveTime
};

enum class ParamType {
  Categorical,
  Integer,
  Real
};

enum class Transform {
  None,
  Log
};

struct ActiveIfClause {
  std::string parameter_name;
  std::string required_value;
};

struct SearchParameter {
  std::string muelu_key;
  ParamType type;
  Transform transform = Transform::None;

  std::vector<std::string> categorical_values;

  bool has_int_bounds = false;
  int int_min         = 0;
  int int_max         = 0;
  int int_step        = 1;

  bool has_real_bounds = false;
  double real_min      = 0.0;
  double real_max      = 0.0;
  double real_step     = 0.0;

  bool has_initial_value = false;
  Teuchos::any initial_value;

  std::vector<ActiveIfClause> active_if;
  std::vector<std::string> depends_on;

  bool required = false;
  std::string description;
};

struct TaskParameterValue {
  enum class Kind {
    String,
    Int,
    Double,
    Auto
  };

  Kind kind = Kind::String;
  std::string string_value;
  int int_value       = 0;
  double double_value = 0.0;
};

struct EvaluationSpec {
  std::string driver = "belos";
  std::string solver = "cg";
  double tolerance   = 1e-10;
  int max_iterations = 200;

  bool measure_setup                                = true;
  bool measure_solve                                = true;
  bool enforce_boundary_conditions_on_initial_guess = true;
  bool scaled_residual_history                      = true;
  bool solve_preconditioned                         = true;

  bool warmup_setup = false;
  bool warmup_solve = false;

  int reruns                        = 1;
  std::string objective_aggregation = "mean";
  bool fail_on_nonconvergence       = true;
};

struct WorkerSpec {
  std::vector<std::string> argv;
  int startup_timeout_seconds = 30;
  int request_timeout_seconds = 300;
};

struct ParsedSpec {
  bool enabled = false;

  Mode mode              = Mode::TuneAndBuild;
  SearchMode search_mode = SearchMode::Declared;
  Backend backend        = Backend::Fixed;
  Objective objective    = Objective::TotalTime;

  int max_evaluations                 = 20;
  bool reuse_history                  = true;
  int seed                            = 0;
  bool verbose                        = false;
  bool set_best_parameters_on_output  = false;
  bool allow_override_of_fixed_params = false;
  std::string write_tuned_deck;

  // Open mode only.
  std::string problem_description;
  std::vector<std::string> allowed_parameters;  // empty = any valid key
  std::vector<std::string> frozen_parameters;   // user-supplied; see EffectiveFrozenParameters

  // Soft limit on setup + solve time per candidate (0 = none).
  double max_seconds_per_candidate = 0.0;

  // Stop after this many consecutive invalid proposals.
  int max_consecutive_invalid = 3;

  // Evaluate the base deck unchanged before the worker's first proposal
  // (default: on for the worker backend).  It does not use the budget and is
  // kept if nothing beats it.
  bool evaluate_baseline = false;

  // Before a candidate becomes the new best, run one untimed solve on a
  // random right-hand side; a breakdown or non-convergence rejects it.
  bool verify_best_candidate = true;

  int reuse_count         = 1;
  double failure_penalty  = 1.0e100;
  std::string time_metric = "teuchos timer";
  std::string history_db_path;
  std::string history_key_policy = "auto";

  std::map<std::string, TaskParameterValue> task_parameters;
  EvaluationSpec evaluation;
  WorkerSpec worker;
  std::vector<SearchParameter> search_parameters;
};

using Candidate = std::map<std::string, Teuchos::any>;

//! Candidate value meaning "remove this key (or sublist) from the base deck".
//! Open mode uses it for JSON null and for type-specific sublists that a
//! changed type makes stale (e.g. 'smoother: params' when 'smoother: type'
//! changes).
struct RemoveParameter {
  bool operator==(const RemoveParameter&) const { return true; }
};
std::ostream& operator<<(std::ostream& os, const RemoveParameter&);

inline bool IsRemoval(const Teuchos::any& value) {
  return value.type() == typeid(RemoveParameter);
}

struct TuningRunSummary;

ParsedSpec ParseAndValidateAutotuneList(const Teuchos::ParameterList& fullList);

Teuchos::ParameterList StripAutotuneSublist(const Teuchos::ParameterList& fullList);

std::vector<std::string> SplitParameterPath(const std::string& key,
                                            const std::string& delimiter = "||");

bool GetAnyParameterByPath(const Teuchos::ParameterList& params,
                           const std::string& key,
                           Teuchos::any& value);

void SetAnyParameterByPath(Teuchos::ParameterList& params,
                           const std::string& key,
                           const Teuchos::any& value);

//! Removals are applied first, then values, so a candidate can replace a
//! sublist by removing it and setting new entries under it.
void ApplyCandidateToParameterList(const Candidate& candidate,
                                   Teuchos::ParameterList& params);

//! Keys that open mode never lets a worker change.
const std::vector<std::string>& AlwaysFrozenParameters();

//! Always-frozen keys followed by the user's 'frozen parameters'.
std::vector<std::string> EffectiveFrozenParameters(const ParsedSpec& spec);

//! Matching rule for 'allowed parameters' and 'frozen parameters'.  A pattern
//! matches a '||' path if it equals the full path or its leaf name, if it
//! names a sublist that contains the path, or, with a trailing '*', if the
//! path or its leaf starts with the text before the '*'.
bool MatchesParameterPattern(const std::string& pattern, const std::string& path);

//! Returns an empty string if every key in an open-mode candidate may be
//! changed, otherwise a message naming the first offending key.
std::string CheckCandidatePermissions(const Candidate& candidate,
                                      const ParsedSpec& spec);

//! Value types open mode can put into a candidate.
enum class OpenValueType {
  Unknown,  // not described by any schema; infer from the JSON value
  String,
  Int,
  Double,
  Bool,
  ArrayInt,
  ArrayDouble,
  ArrayString,
  Sublist
};

//! Resolve the type of an open-mode key.  Top-level keys come from MueLu's
//! master list ('found' is false for unknown names).  Keys inside a sublist
//! take the type of the same entry in the base deck, then of Ifpack2's valid
//! parameters, otherwise Unknown.
OpenValueType ResolveOpenParameterType(const std::string& path,
                                       const Teuchos::ParameterList& baseParams,
                                       bool& found);

//! Closest top-level MueLu parameter name, or empty if nothing is close.
std::string SuggestMueLuParameter(const std::string& name);

//! Removals implied by changing a type key: returns the type-specific params
//! sublist that should be dropped from the base deck, or empty.
std::string StaleParamsSublistForTypeKey(const std::string& key);

bool IsActive(const SearchParameter& param,
              const Candidate& candidate);

void WriteResultsToParameterList(Teuchos::ParameterList& fullList,
                                 const Candidate& best,
                                 double bestObjective,
                                 int evaluationsPerformed,
                                 const std::string& status,
                                 const std::string& message);

//! Write the tuned parameter list as plain MueLu XML, without the autotune
//! sublist or non-serializable entries. Throws on failure.
void WriteTunedDeck(const Teuchos::ParameterList& bestParameterList,
                    const std::string& filename);

void WriteResultsToParameterList(Teuchos::ParameterList& fullList,
                                 const TuningRunSummary& summary,
                                 bool writeHistory = true);

}  // namespace Autotune
}  // namespace MueLu

#endif  // MUELU_AUTOTUNEPARAMETERLIST_HPP
