// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "MueLu_AutotuneParameterList.hpp"
#include "MueLu_TuningTypes.hpp"

#include <algorithm>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include <Teuchos_Array.hpp>
#include <Teuchos_ParameterEntry.hpp>
#include <Teuchos_TestForException.hpp>
#include <Teuchos_XMLParameterListHelpers.hpp>

#include <Ifpack2_Parameters.hpp>

#include "MueLu_MasterList.hpp"

namespace MueLu {
namespace Autotune {

namespace {

Mode parseMode(const std::string& s) {
  if (s == "tune-and-build") return Mode::TuneAndBuild;
  if (s == "tune-only") return Mode::TuneOnly;
  throw std::runtime_error("Invalid autotune.mode: '" + s + "'");
}

Backend parseBackend(const std::string& s) {
  if (s == "fixed") return Backend::Fixed;
  if (s == "worker") return Backend::Worker;
  throw std::runtime_error("Invalid autotune.backend: '" + s + "'");
}

Objective parseObjective(const std::string& s) {
  if (s == "setup time") return Objective::SetupTime;
  if (s == "solve time") return Objective::SolveTime;
  if (s == "total time") return Objective::TotalTime;
  if (s == "iteration count") return Objective::IterationCount;
  if (s == "amortized solve time") return Objective::AmortizedSolveTime;
  throw std::runtime_error("Invalid autotune.objective: '" + s + "'");
}

ParamType parseParamType(const std::string& s) {
  if (s == "categorical") return ParamType::Categorical;
  if (s == "integer") return ParamType::Integer;
  if (s == "real") return ParamType::Real;
  throw std::runtime_error("Invalid autotune search-space type: '" + s + "'");
}

Transform parseTransform(const std::string& s) {
  if (s == "none") return Transform::None;
  if (s == "log") return Transform::Log;
  throw std::runtime_error("Invalid autotune search-space transform: '" + s + "'");
}

TaskParameterValue parseTaskValue(const Teuchos::ParameterEntry& entry) {
  TaskParameterValue out;

  if (entry.isType<std::string>()) {
    const std::string s = Teuchos::getValue<std::string>(entry);
    if (s == "auto" || s == "operator" || s == "comm" || s == "parameterlist") {
      out.kind         = TaskParameterValue::Kind::Auto;
      out.string_value = s;
    } else {
      out.kind         = TaskParameterValue::Kind::String;
      out.string_value = s;
    }
  } else if (entry.isType<int>()) {
    out.kind      = TaskParameterValue::Kind::Int;
    out.int_value = Teuchos::getValue<int>(entry);
  } else if (entry.isType<double>()) {
    out.kind         = TaskParameterValue::Kind::Double;
    out.double_value = Teuchos::getValue<double>(entry);
  } else {
    throw std::runtime_error("Unsupported autotune task-parameter value type");
  }

  return out;
}

SearchParameter parseSearchParameter(const std::string& key,
                                     const Teuchos::ParameterList& pl) {
  SearchParameter p;
  p.muelu_key = key;
  p.type      = parseParamType(pl.get<std::string>("type"));

  if (pl.isParameter("transform")) {
    p.transform = parseTransform(pl.get<std::string>("transform"));
  }

  auto getIntOrDefault = [&pl](const std::string& name, int value) {
    return pl.isParameter(name) ? pl.get<int>(name) : value;
  };

  auto getDoubleOrDefault = [&pl](const std::string& name, double value) {
    return pl.isParameter(name) ? pl.get<double>(name) : value;
  };

  auto getBoolOrDefault = [&pl](const std::string& name, bool value) {
    return pl.isParameter(name) ? pl.get<bool>(name) : value;
  };

  auto getStringOrDefault = [&pl](const std::string& name, const std::string& value) {
    return pl.isParameter(name) ? pl.get<std::string>(name) : value;
  };

  if (p.type == ParamType::Categorical) {
    TEUCHOS_TEST_FOR_EXCEPTION(!pl.isParameter("values"), std::runtime_error,
                               "Categorical parameter '" + key + "' is missing 'values'");

    const auto& valuesEntry = pl.getEntry("values");
    if (valuesEntry.isType<Teuchos::Array<std::string>>()) {
      auto vals = pl.get<Teuchos::Array<std::string>>("values");
      p.categorical_values.assign(vals.begin(), vals.end());
    } else if (valuesEntry.isType<Teuchos::Array<int>>()) {
      auto vals = pl.get<Teuchos::Array<int>>("values");
      for (const auto& v : vals) p.categorical_values.push_back(std::to_string(v));
    } else if (valuesEntry.isType<Teuchos::Array<double>>()) {
      auto vals = pl.get<Teuchos::Array<double>>("values");
      for (const auto& v : vals) {
        std::ostringstream os;
        os << v;
        p.categorical_values.push_back(os.str());
      }
    } else {
      throw std::runtime_error("Categorical parameter '" + key + "' has unsupported values type");
    }

    TEUCHOS_TEST_FOR_EXCEPTION(p.categorical_values.empty(), std::runtime_error,
                               "Categorical parameter '" + key + "' has empty 'values'");
  } else if (p.type == ParamType::Integer) {
    p.has_int_bounds = true;
    p.int_min        = pl.get<int>("min");
    p.int_max        = pl.get<int>("max");
    p.int_step       = getIntOrDefault("step", 1);

    TEUCHOS_TEST_FOR_EXCEPTION(p.int_min > p.int_max, std::runtime_error,
                               "Integer parameter '" + key + "' has min > max");
    TEUCHOS_TEST_FOR_EXCEPTION(p.int_step < 1, std::runtime_error,
                               "Integer parameter '" + key + "' must have step >= 1");
  } else {
    p.has_real_bounds = true;
    p.real_min        = pl.get<double>("min");
    p.real_max        = pl.get<double>("max");
    p.real_step       = getDoubleOrDefault("step", 0.0);

    TEUCHOS_TEST_FOR_EXCEPTION(p.real_min > p.real_max, std::runtime_error,
                               "Real parameter '" + key + "' has min > max");
    if (p.transform == Transform::Log) {
      TEUCHOS_TEST_FOR_EXCEPTION(p.real_min <= 0.0 || p.real_max <= 0.0, std::runtime_error,
                                 "Log-transformed parameter '" + key + "' must have positive bounds");
    }
  }

  if (pl.isSublist("active if")) {
    const auto& active = pl.sublist("active if");
    for (auto it = active.begin(); it != active.end(); ++it) {
      ActiveIfClause c;
      c.parameter_name = active.name(it);

      const auto& entry = active.entry(it);
      if (entry.isType<std::string>()) {
        c.required_value = Teuchos::getValue<std::string>(entry);
      } else if (entry.isType<int>()) {
        c.required_value = std::to_string(Teuchos::getValue<int>(entry));
      } else if (entry.isType<double>()) {
        std::ostringstream os;
        os << Teuchos::getValue<double>(entry);
        c.required_value = os.str();
      } else if (entry.isType<bool>()) {
        c.required_value = Teuchos::getValue<bool>(entry) ? "true" : "false";
      } else {
        throw std::runtime_error("Unsupported active-if value type for '" + key + "'");
      }

      p.active_if.push_back(c);
    }
  }

  if (pl.isParameter("depends on")) {
    auto deps = pl.get<Teuchos::Array<std::string>>("depends on");
    p.depends_on.assign(deps.begin(), deps.end());
  }

  p.required    = getBoolOrDefault("required", false);
  p.description = getStringOrDefault("description", std::string(""));

  if (pl.isParameter("initial value")) {
    p.has_initial_value = true;
    const auto& entry   = pl.getEntry("initial value");
    if (entry.isType<std::string>()) {
      p.initial_value = pl.get<std::string>("initial value");
    } else if (entry.isType<int>()) {
      p.initial_value = pl.get<int>("initial value");
    } else if (entry.isType<double>()) {
      p.initial_value = pl.get<double>("initial value");
    } else if (entry.isType<bool>()) {
      p.initial_value = pl.get<bool>("initial value");
    } else {
      throw std::runtime_error("Unsupported initial value type for '" + key + "'");
    }
  }

  return p;
}

std::string anyToString(const Teuchos::any& value) {
  if (value.type() == typeid(std::string))
    return Teuchos::any_cast<std::string>(value);
  if (value.type() == typeid(int))
    return std::to_string(Teuchos::any_cast<int>(value));
  if (value.type() == typeid(double)) {
    std::ostringstream os;
    os << Teuchos::any_cast<double>(value);
    return os.str();
  }
  if (value.type() == typeid(bool))
    return Teuchos::any_cast<bool>(value) ? "true" : "false";
  throw std::runtime_error("Unsupported candidate value type");
}

std::string leafParameterName(const std::string& key) {
  const std::string delimiter = "||";
  const auto pos              = key.rfind(delimiter);
  if (pos == std::string::npos) return key;
  return key.substr(pos + delimiter.size());
}

bool isKnownMueLuKey(const std::string& key) {
  static const std::set<std::string> supportedTunableKeys = {
      "smoother: type",
      "relaxation: type",
      "relaxation: sweeps",
      "relaxation: damping factor",
      "chebyshev: degree",
      "chebyshev: ratio eigenvalue",
      "aggregation: drop tol",
      "coarse: max size",
      "max levels"};

  const auto leafKey = leafParameterName(key);
  if (supportedTunableKeys.find(leafKey) != supportedTunableKeys.end()) return true;

  try {
    (void)MueLu::MasterList::getEntry(leafKey);
    return true;
  } catch (...) {
    return false;
  }
}

bool startsWith(const std::string& s, const std::string& prefix) {
  return s.compare(0, prefix.size(), prefix) == 0;
}

// Set or read the value types a candidate may hold.
bool setSupportedValue(Teuchos::ParameterList& list, const std::string& name, const Teuchos::any& value) {
  if (value.type() == typeid(std::string)) {
    list.set(name, Teuchos::any_cast<std::string>(value));
  } else if (value.type() == typeid(int)) {
    list.set(name, Teuchos::any_cast<int>(value));
  } else if (value.type() == typeid(double)) {
    list.set(name, Teuchos::any_cast<double>(value));
  } else if (value.type() == typeid(bool)) {
    list.set(name, Teuchos::any_cast<bool>(value));
  } else if (value.type() == typeid(Teuchos::Array<int>)) {
    list.set(name, Teuchos::any_cast<Teuchos::Array<int>>(value));
  } else if (value.type() == typeid(Teuchos::Array<double>)) {
    list.set(name, Teuchos::any_cast<Teuchos::Array<double>>(value));
  } else if (value.type() == typeid(Teuchos::Array<std::string>)) {
    list.set(name, Teuchos::any_cast<Teuchos::Array<std::string>>(value));
  } else {
    return false;
  }
  return true;
}

bool getSupportedValue(const Teuchos::ParameterEntry& entry, Teuchos::any& value) {
  if (entry.isType<std::string>()) {
    value = Teuchos::getValue<std::string>(entry);
  } else if (entry.isType<int>()) {
    value = Teuchos::getValue<int>(entry);
  } else if (entry.isType<double>()) {
    value = Teuchos::getValue<double>(entry);
  } else if (entry.isType<bool>()) {
    value = Teuchos::getValue<bool>(entry);
  } else if (entry.isType<Teuchos::Array<int>>()) {
    value = Teuchos::getValue<Teuchos::Array<int>>(entry);
  } else if (entry.isType<Teuchos::Array<double>>()) {
    value = Teuchos::getValue<Teuchos::Array<double>>(entry);
  } else if (entry.isType<Teuchos::Array<std::string>>()) {
    value = Teuchos::getValue<Teuchos::Array<std::string>>(entry);
  } else {
    return false;
  }
  return true;
}

OpenValueType entryType(const Teuchos::ParameterEntry& entry) {
  if (entry.isList()) return OpenValueType::Sublist;
  if (entry.isType<std::string>()) return OpenValueType::String;
  if (entry.isType<int>()) return OpenValueType::Int;
  if (entry.isType<double>()) return OpenValueType::Double;
  if (entry.isType<bool>()) return OpenValueType::Bool;
  if (entry.isType<Teuchos::Array<int>>()) return OpenValueType::ArrayInt;
  if (entry.isType<Teuchos::Array<double>>()) return OpenValueType::ArrayDouble;
  if (entry.isType<Teuchos::Array<std::string>>()) return OpenValueType::ArrayString;
  return OpenValueType::Unknown;
}

const Teuchos::ParameterList& ifpack2ValidParameters() {
  static const Teuchos::ParameterList list = []() {
    Teuchos::ParameterList l;
    Ifpack2::getValidParameters(l);
    return l;
  }();
  return list;
}

const Teuchos::ParameterEntry* findEntryByPath(const Teuchos::ParameterList& params,
                                               const std::vector<std::string>& parts) {
  const Teuchos::ParameterList* activeList = &params;
  for (std::size_t i = 0; i + 1 < parts.size(); ++i) {
    if (!activeList->isSublist(parts[i])) return nullptr;
    activeList = &activeList->sublist(parts[i]);
  }
  return activeList->getEntryPtr(parts.back());
}

bool isKnownOpenModeName(const std::string& name) {
  return MueLu::MasterList::List()->isParameter(name) ||
         ifpack2ValidParameters().isParameter(name);
}

std::size_t levenshtein(const std::string& a, const std::string& b) {
  std::vector<std::size_t> prev(b.size() + 1), cur(b.size() + 1);
  for (std::size_t j = 0; j <= b.size(); ++j) prev[j] = j;
  for (std::size_t i = 1; i <= a.size(); ++i) {
    cur[0] = i;
    for (std::size_t j = 1; j <= b.size(); ++j) {
      const std::size_t sub = prev[j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1);
      cur[j]                = std::min({prev[j] + 1, cur[j - 1] + 1, sub});
    }
    std::swap(prev, cur);
  }
  return prev[b.size()];
}

std::vector<std::string> parsePatternList(const Teuchos::ParameterList& gt, const std::string& name) {
  std::vector<std::string> out;
  if (!gt.isParameter(name)) return out;
  const auto values = gt.get<Teuchos::Array<std::string>>(name);
  for (const auto& v : values) {
    TEUCHOS_TEST_FOR_EXCEPTION(v.empty() || v == "*", std::runtime_error,
                               "autotune." + name + " entries must be non-empty and not just '*'");
    // A plain name (no wildcard, no path) must be a real parameter name;
    // otherwise a typo would silently match nothing.
    const bool plain = v.back() != '*' && v.find("||") == std::string::npos;
    if (plain && !isKnownOpenModeName(v)) {
      const auto suggestion = SuggestMueLuParameter(v);
      TEUCHOS_TEST_FOR_EXCEPTION(true, std::runtime_error,
                                 "Unknown parameter '" + v + "' in autotune." + name +
                                     (suggestion.empty() ? std::string() : "; did you mean '" + suggestion + "'?"));
    }
    out.push_back(v);
  }
  return out;
}

}  // namespace

std::ostream& operator<<(std::ostream& os, const RemoveParameter&) {
  return os << "<remove>";
}

ParsedSpec ParseAndValidateAutotuneList(const Teuchos::ParameterList& fullList) {
  TEUCHOS_TEST_FOR_EXCEPTION(!fullList.isSublist("autotune"), std::runtime_error,
                             "Missing required sublist 'autotune'");

  const auto& gt = fullList.sublist("autotune");

  ParsedSpec spec;

  auto getIntOrDefault = [&gt](const std::string& name, int value) {
    return gt.isParameter(name) ? gt.get<int>(name) : value;
  };

  auto getDoubleOrDefault = [&gt](const std::string& name, double value) {
    return gt.isParameter(name) ? gt.get<double>(name) : value;
  };

  auto getBoolOrDefault = [&gt](const std::string& name, bool value) {
    return gt.isParameter(name) ? gt.get<bool>(name) : value;
  };

  auto getStringOrDefault = [&gt](const std::string& name, const std::string& value) {
    return gt.isParameter(name) ? gt.get<std::string>(name) : value;
  };

  spec.enabled = getBoolOrDefault("enabled", false);
  if (!spec.enabled) return spec;

  spec.mode      = parseMode(getStringOrDefault("mode", std::string("tune-and-build")));
  spec.objective = parseObjective(getStringOrDefault("objective", std::string("total time")));

  spec.max_evaluations                = getIntOrDefault("max evaluations", 20);
  spec.reuse_history                  = getBoolOrDefault("reuse history", true);
  spec.seed                           = getIntOrDefault("seed", 0);
  spec.verbose                        = getBoolOrDefault("verbose", false);
  spec.set_best_parameters_on_output  = getBoolOrDefault("set best parameters on output", false);
  spec.allow_override_of_fixed_params = getBoolOrDefault("allow override of fixed params", false);

  spec.reuse_count        = getIntOrDefault("reuse count", 1);
  spec.failure_penalty    = getDoubleOrDefault("failure penalty", 1.0e100);
  spec.time_metric        = getStringOrDefault("time metric", std::string("teuchos timer"));
  spec.history_db_path    = getStringOrDefault("history db path", std::string(""));
  spec.history_key_policy = getStringOrDefault("history key policy", std::string("auto"));
  spec.write_tuned_deck   = getStringOrDefault("write tuned deck", std::string(""));

  TEUCHOS_TEST_FOR_EXCEPTION(spec.max_evaluations < 1, std::runtime_error,
                             "autotune.max evaluations must be >= 1");
  TEUCHOS_TEST_FOR_EXCEPTION(spec.reuse_count < 1, std::runtime_error,
                             "autotune.reuse count must be >= 1");
  TEUCHOS_TEST_FOR_EXCEPTION(spec.failure_penalty <= 0.0, std::runtime_error,
                             "autotune.failure penalty must be > 0");

  if (gt.isSublist("task parameters")) {
    const auto& tp = gt.sublist("task parameters");
    for (auto it = tp.begin(); it != tp.end(); ++it) {
      spec.task_parameters[tp.name(it)] = parseTaskValue(tp.entry(it));
    }
  }

  if (gt.isSublist("evaluation")) {
    const auto& ev = gt.sublist("evaluation");

    auto getEvalIntOrDefault = [&ev](const std::string& name, int value) {
      return ev.isParameter(name) ? ev.get<int>(name) : value;
    };

    auto getEvalDoubleOrDefault = [&ev](const std::string& name, double value) {
      return ev.isParameter(name) ? ev.get<double>(name) : value;
    };

    auto getEvalBoolOrDefault = [&ev](const std::string& name, bool value) {
      return ev.isParameter(name) ? ev.get<bool>(name) : value;
    };

    auto getEvalStringOrDefault = [&ev](const std::string& name, const std::string& value) {
      return ev.isParameter(name) ? ev.get<std::string>(name) : value;
    };

    spec.evaluation.driver         = getEvalStringOrDefault("driver", std::string("belos"));
    spec.evaluation.solver         = getEvalStringOrDefault("solver", std::string("cg"));
    spec.evaluation.tolerance      = getEvalDoubleOrDefault("tolerance", 1e-10);
    spec.evaluation.max_iterations = getEvalIntOrDefault("max iterations", 200);
    spec.evaluation.measure_setup  = getEvalBoolOrDefault("measure setup", true);
    spec.evaluation.measure_solve  = getEvalBoolOrDefault("measure solve", true);
    spec.evaluation.enforce_boundary_conditions_on_initial_guess =
        getEvalBoolOrDefault("enforce boundary conditions on initial guess", true);
    spec.evaluation.scaled_residual_history =
        getEvalBoolOrDefault("scaled residual history", true);
    spec.evaluation.solve_preconditioned =
        getEvalBoolOrDefault("solve preconditioned", true);
    spec.evaluation.warmup_setup = getEvalBoolOrDefault("warmup setup", false);
    spec.evaluation.warmup_solve = getEvalBoolOrDefault("warmup solve", false);
    spec.evaluation.reruns       = getEvalIntOrDefault("reruns", 1);
    spec.evaluation.objective_aggregation =
        getEvalStringOrDefault("objective aggregation", std::string("mean"));
    spec.evaluation.fail_on_nonconvergence =
        getEvalBoolOrDefault("fail on nonconvergence", true);

    TEUCHOS_TEST_FOR_EXCEPTION(spec.evaluation.tolerance <= 0.0, std::runtime_error,
                               "autotune.evaluation.tolerance must be > 0");
    TEUCHOS_TEST_FOR_EXCEPTION(spec.evaluation.max_iterations < 1, std::runtime_error,
                               "autotune.evaluation.max iterations must be >= 1");
    TEUCHOS_TEST_FOR_EXCEPTION(spec.evaluation.reruns < 1, std::runtime_error,
                               "autotune.evaluation.reruns must be >= 1");
  }

  if (gt.isSublist("worker")) {
    const auto& worker = gt.sublist("worker");
    if (worker.isParameter("argv")) {
      const auto argv = worker.get<Teuchos::Array<std::string>>("argv");
      spec.worker.argv.assign(argv.begin(), argv.end());
    }
    if (worker.isParameter("startup timeout seconds")) {
      spec.worker.startup_timeout_seconds = worker.get<int>("startup timeout seconds");
    }
    if (worker.isParameter("request timeout seconds")) {
      spec.worker.request_timeout_seconds = worker.get<int>("request timeout seconds");
    }

    TEUCHOS_TEST_FOR_EXCEPTION(spec.worker.startup_timeout_seconds < 1, std::runtime_error,
                               "autotune.worker.startup timeout seconds must be >= 1");
    TEUCHOS_TEST_FOR_EXCEPTION(spec.worker.request_timeout_seconds < 1, std::runtime_error,
                               "autotune.worker.request timeout seconds must be >= 1");
  }

  // Default to the worker backend when a worker command is given.
  spec.backend = parseBackend(getStringOrDefault("backend", spec.worker.argv.empty() ? std::string("fixed") : std::string("worker")));

  spec.evaluate_baseline     = getBoolOrDefault("evaluate baseline", spec.backend == Backend::Worker);
  spec.verify_best_candidate = getBoolOrDefault("verify best candidate", true);

  spec.max_seconds_per_candidate = getDoubleOrDefault("max seconds per candidate", 0.0);
  TEUCHOS_TEST_FOR_EXCEPTION(spec.max_seconds_per_candidate < 0.0, std::runtime_error,
                             "autotune.max seconds per candidate must be >= 0 (0 = no limit)");

  // Mode selection: a declared search space means declared mode; otherwise
  // the worker proposes parameters itself (open mode).  One mode per deck.
  const bool hasSearchSpace = gt.isSublist("search space");
  const bool hasOpenKeys    = gt.isParameter("allowed parameters") ||
                           gt.isParameter("frozen parameters") ||
                           gt.isParameter("problem description");
  TEUCHOS_TEST_FOR_EXCEPTION(hasSearchSpace && hasOpenKeys, std::runtime_error,
                             "autotune: 'search space' (declared mode) cannot be combined with "
                             "'allowed parameters', 'frozen parameters' or 'problem description' "
                             "(open mode). Use one mode per deck.");
  spec.search_mode = hasSearchSpace ? SearchMode::Declared : SearchMode::Open;

  if (spec.search_mode == SearchMode::Open) {
    TEUCHOS_TEST_FOR_EXCEPTION(spec.backend != Backend::Worker, std::runtime_error,
                               "autotune without a 'search space' runs in open mode, which needs a "
                               "worker (set autotune.worker.argv)");
    TEUCHOS_TEST_FOR_EXCEPTION(fullList.isSublist("Hierarchy") || fullList.isSublist("Factories") ||
                                   fullList.isParameter("MueLu preconditioner") ||
                                   fullList.isParameter("xml parameter file"),
                               std::runtime_error,
                               "autotune open mode supports only MueLu's simple parameter-list syntax; "
                               "this deck uses the advanced factory syntax, a facade or an external XML file. "
                               "Declare a 'search space' instead.");
    TEUCHOS_TEST_FOR_EXCEPTION(fullList.isParameter("parameterlist: syntax") &&
                                   fullList.isType<std::string>("parameterlist: syntax") &&
                                   fullList.get<std::string>("parameterlist: syntax") == "ml",
                               std::runtime_error,
                               "autotune open mode does not support 'parameterlist: syntax' = 'ml'");

    spec.problem_description = getStringOrDefault("problem description", std::string(""));
    spec.allowed_parameters  = parsePatternList(gt, "allowed parameters");
    spec.frozen_parameters   = parsePatternList(gt, "frozen parameters");
  }

  if (spec.search_mode == SearchMode::Declared) {
    const auto& ss = gt.sublist("search space");
    std::set<std::string> seen;

    for (auto it = ss.begin(); it != ss.end(); ++it) {
      const std::string key = ss.name(it);

      TEUCHOS_TEST_FOR_EXCEPTION(!ss.isSublist(key), std::runtime_error,
                                 "Each autotune.search space entry must be a sublist: '" + key + "'");
      TEUCHOS_TEST_FOR_EXCEPTION(!seen.insert(key).second, std::runtime_error,
                                 "Duplicate search-space key '" + key + "'");
      TEUCHOS_TEST_FOR_EXCEPTION(!isKnownMueLuKey(key), std::runtime_error,
                                 "Unknown MueLu parameter in autotune.search space: '" + key + "'");

      spec.search_parameters.push_back(parseSearchParameter(key, ss.sublist(key)));
    }

    TEUCHOS_TEST_FOR_EXCEPTION(spec.search_parameters.empty(), std::runtime_error,
                               "autotune.search space must contain at least one parameter");

    std::set<std::string> tunedNames;
    for (const auto& p : spec.search_parameters)
      tunedNames.insert(p.muelu_key);

    for (const auto& p : spec.search_parameters) {
      for (const auto& c : p.active_if) {
        TEUCHOS_TEST_FOR_EXCEPTION(!tunedNames.count(c.parameter_name), std::runtime_error,
                                   "Parameter '" + p.muelu_key +
                                       "' has active-if reference to unknown tuned parameter '" +
                                       c.parameter_name + "'");
      }
    }
  }

  if (spec.objective == Objective::SolveTime ||
      spec.objective == Objective::TotalTime ||
      spec.objective == Objective::IterationCount ||
      spec.objective == Objective::AmortizedSolveTime) {
    TEUCHOS_TEST_FOR_EXCEPTION(!spec.evaluation.measure_solve, std::runtime_error,
                               "Selected autotune.objective requires evaluation.measure solve = true");
  }

  if (spec.objective == Objective::AmortizedSolveTime) {
    TEUCHOS_TEST_FOR_EXCEPTION(!(spec.evaluation.measure_setup && spec.evaluation.measure_solve),
                               std::runtime_error,
                               "Objective 'amortized solve time' requires both setup and solve measurement");
  }

  return spec;
}

Teuchos::ParameterList StripAutotuneSublist(const Teuchos::ParameterList& fullList) {
  Teuchos::ParameterList out(fullList);
  if (out.isSublist("autotune")) {
    out.remove("autotune");
  }
  return out;
}

std::vector<std::string> SplitParameterPath(const std::string& key,
                                            const std::string& delimiter) {
  std::vector<std::string> parts;
  std::string::size_type begin = 0;
  while (true) {
    const auto end = key.find(delimiter, begin);
    if (end == std::string::npos) {
      parts.push_back(key.substr(begin));
      break;
    }
    parts.push_back(key.substr(begin, end - begin));
    begin = end + delimiter.size();
  }
  return parts;
}

bool GetAnyParameterByPath(const Teuchos::ParameterList& params,
                           const std::string& key,
                           Teuchos::any& value) {
  const auto parts = SplitParameterPath(key);
  if (parts.empty()) return false;

  const Teuchos::ParameterList* activeList = &params;
  for (std::size_t i = 0; i + 1 < parts.size(); ++i) {
    if (!activeList->isSublist(parts[i])) return false;
    activeList = &activeList->sublist(parts[i]);
  }

  const auto& leaf = parts.back();
  if (!activeList->isParameter(leaf)) return false;

  if (!getSupportedValue(activeList->getEntry(leaf), value)) {
    throw std::runtime_error("Unsupported base ParameterList type for autotune key '" + key + "'");
  }
  return true;
}

void SetAnyParameterByPath(Teuchos::ParameterList& params,
                           const std::string& key,
                           const Teuchos::any& value) {
  const auto parts = SplitParameterPath(key);
  TEUCHOS_TEST_FOR_EXCEPTION(parts.empty(), std::runtime_error,
                             "Empty autotune candidate parameter key");

  Teuchos::ParameterList* activeList = &params;
  for (std::size_t i = 0; i + 1 < parts.size(); ++i) {
    activeList = &activeList->sublist(parts[i]);
  }

  const auto& leaf = parts.back();
  if (IsRemoval(value)) {
    if (activeList->isParameter(leaf)) activeList->remove(leaf);
    return;
  }
  if (!setSupportedValue(*activeList, leaf, value)) {
    throw std::runtime_error("Unsupported candidate value type for '" + key + "'");
  }
}

namespace {

void removeParameterByPath(Teuchos::ParameterList& params, const std::string& key) {
  const auto parts                   = SplitParameterPath(key);
  Teuchos::ParameterList* activeList = &params;
  for (std::size_t i = 0; i + 1 < parts.size(); ++i) {
    if (!activeList->isSublist(parts[i])) return;
    activeList = &activeList->sublist(parts[i]);
  }
  if (activeList->isParameter(parts.back())) activeList->remove(parts.back());
}

}  // namespace

void ApplyCandidateToParameterList(const Candidate& candidate,
                                   Teuchos::ParameterList& params) {
  for (const auto& kv : candidate) {
    if (IsRemoval(kv.second)) removeParameterByPath(params, kv.first);
  }
  for (const auto& kv : candidate) {
    if (!IsRemoval(kv.second)) SetAnyParameterByPath(params, kv.first, kv.second);
  }
}

const std::vector<std::string>& AlwaysFrozenParameters() {
  // Output, diagnostics, problem properties and syntax switches.  None of
  // these changes the preconditioner in a way worth tuning, and several write
  // files or change how the rest of the deck is read.
  static const std::vector<std::string> keys = {
      "autotune",
      "user data",
      "verbosity",
      "output filename",
      "print initial parameters",
      "print unused parameters",
      "export data",
      "xml parameter file",
      "parameterlist: syntax",
      "hierarchy label",
      "number of equations",
      "use external multigrid package",
      "amgx:params",
      "Hierarchy",
      "Factories",
      "MueLu preconditioner",
      "level *",
      "aggregation: export visualization data",
      "aggregation: output filename",
      "aggregation: output file: *",
      "aggregate qualities: file output",
      "aggregate qualities: file base",
      "repartition: print partition distribution",
      "maxwell1: dump matrices",
      "refmaxwell: dump matrices",
      "debug: graph level",
      "synchronize factory timers",
      "kokkos tuning: muelu parameter mapping"};
  return keys;
}

std::vector<std::string> EffectiveFrozenParameters(const ParsedSpec& spec) {
  std::vector<std::string> out = AlwaysFrozenParameters();
  for (const auto& p : spec.frozen_parameters) {
    if (std::find(out.begin(), out.end(), p) == out.end()) out.push_back(p);
  }
  return out;
}

bool MatchesParameterPattern(const std::string& pattern, const std::string& path) {
  if (pattern.empty()) return false;
  const std::string leaf = leafParameterName(path);
  if (pattern.back() == '*') {
    const std::string prefix = pattern.substr(0, pattern.size() - 1);
    return startsWith(path, prefix) || startsWith(leaf, prefix);
  }
  return path == pattern || leaf == pattern || startsWith(path, pattern + "||");
}

std::string CheckCandidatePermissions(const Candidate& candidate,
                                      const ParsedSpec& spec) {
  const auto frozen = EffectiveFrozenParameters(spec);
  for (const auto& kv : candidate) {
    const auto& path = kv.first;
    for (const auto& pattern : frozen) {
      if (MatchesParameterPattern(pattern, path)) {
        return "Parameter '" + path + "' is frozen (matches frozen entry '" + pattern + "')";
      }
    }
    if (!spec.allowed_parameters.empty()) {
      const bool allowed = std::any_of(spec.allowed_parameters.begin(), spec.allowed_parameters.end(),
                                       [&path](const std::string& pattern) { return MatchesParameterPattern(pattern, path); });
      if (!allowed) {
        return "Parameter '" + path + "' is not in 'allowed parameters'";
      }
    }
  }
  return std::string();
}

OpenValueType ResolveOpenParameterType(const std::string& path,
                                       const Teuchos::ParameterList& baseParams,
                                       bool& found) {
  const auto parts = SplitParameterPath(path);
  found            = false;
  if (parts.empty() || parts.front().empty()) return OpenValueType::Unknown;

  // The first component is always a MueLu parameter.
  const auto* masterEntry = MueLu::MasterList::List()->getEntryPtr(parts.front());
  if (masterEntry == nullptr) return OpenValueType::Unknown;
  found = true;
  if (parts.size() == 1) return entryType(*masterEntry);
  if (!masterEntry->isList()) return entryType(*masterEntry);

  // Inside a sublist (smoother/coarse params etc.) MueLu does not validate;
  // the contents belong to Ifpack2, Amesos2 and friends.
  if (const auto* baseEntry = findEntryByPath(baseParams, parts)) {
    const auto t = entryType(*baseEntry);
    if (t != OpenValueType::Unknown) return t;
  }
  if (const auto* ifpackEntry = ifpack2ValidParameters().getEntryPtr(parts.back())) {
    return entryType(*ifpackEntry);
  }
  return OpenValueType::Unknown;
}

std::string SuggestMueLuParameter(const std::string& name) {
  const auto& master = *MueLu::MasterList::List();
  std::string best;
  std::size_t bestScore = std::string::npos;
  for (auto it = master.begin(); it != master.end(); ++it) {
    const auto score = levenshtein(name, master.name(it));
    if (score < bestScore) {
      bestScore = score;
      best      = master.name(it);
    }
  }
  const std::size_t limit = std::max<std::size_t>(3, name.size() / 4);
  return bestScore <= limit ? best : std::string();
}

std::string StaleParamsSublistForTypeKey(const std::string& key) {
  if (key == "smoother: type") return "smoother: params";
  if (key == "smoother: pre type") return "smoother: pre params";
  if (key == "smoother: post type") return "smoother: post params";
  if (key == "coarse: type") return "coarse: params";
  return std::string();
}

bool IsActive(const SearchParameter& param,
              const Candidate& candidate) {
  for (const auto& clause : param.active_if) {
    auto it = candidate.find(clause.parameter_name);
    if (it == candidate.end()) return false;
    if (anyToString(it->second) != clause.required_value) return false;
  }
  return true;
}

void WriteCandidateToParameterList(const Candidate& candidate,
                                   Teuchos::ParameterList& out) {
  for (const auto& kv : candidate) {
    if (IsRemoval(kv.second)) {
      out.set(kv.first, std::string("<removed>"));
    } else {
      setSupportedValue(out, kv.first, kv.second);
    }
  }
}

void WriteResultsToParameterList(Teuchos::ParameterList& fullList,
                                 const Candidate& best,
                                 double bestObjective,
                                 int evaluationsPerformed,
                                 const std::string& status,
                                 const std::string& message) {
  auto& gt      = fullList.sublist("autotune");
  auto& results = gt.sublist("results");

  results.set("status", status);
  results.set("message", message);
  results.set("best objective", bestObjective);
  results.set("evaluations performed", evaluationsPerformed);

  WriteCandidateToParameterList(best, results.sublist("best parameters"));

  if (gt.get("set best parameters on output", false)) {
    ApplyCandidateToParameterList(best, fullList);
  }
}

void WriteTunedDeck(const Teuchos::ParameterList& bestParameterList,
                    const std::string& filename) {
  // bestParameterList is the base deck (non-serializable data already
  // extracted, autotune stripped) plus the best candidate; strip again
  // defensively so the file is always a plain MueLu deck.
  Teuchos::ParameterList deck(bestParameterList);
  if (deck.isSublist("autotune")) deck.remove("autotune");
  if (deck.isSublist("user data")) deck.remove("user data");
  Teuchos::writeParameterListToXmlFile(deck, filename);
}

void WriteResultsToParameterList(Teuchos::ParameterList& fullList,
                                 const TuningRunSummary& summary,
                                 bool writeHistory) {
  WriteResultsToParameterList(fullList,
                              summary.bestCandidate,
                              summary.bestObjective,
                              summary.evaluationsPerformed,
                              summary.status,
                              summary.message);

  auto& results = fullList.sublist("autotune").sublist("results");
  results.set("has best candidate", summary.hasBestCandidate);
  results.set("retained best hierarchy", summary.hasRetainedHierarchy);
  results.set("returned retained hierarchy", summary.returnedRetainedHierarchy);
  results.set("base deck was best", summary.baselineWasBest);

  if (!summary.bestParameterList.name().empty() || summary.bestParameterList.numParams() > 0) {
    results.sublist("best parameter list") = summary.bestParameterList;
  }

  if (writeHistory) {
    auto& history = results.sublist("history");
    int index     = 0;
    for (const auto& record : summary.history) {
      auto& entry = history.sublist(std::to_string(index));
      entry.set("evaluation index", record.evaluationIndex);
      entry.set("candidate id", record.candidateId);
      entry.set("objective", record.result.objective);
      entry.set("status", record.result.status);
      entry.set("message", record.result.message);
      entry.set("retained as best", record.retainedAsBest);
      entry.set("baseline", record.baseline);

      auto& metrics = entry.sublist("metrics");
      metrics.set("setup time", record.result.metrics.setupTime);
      metrics.set("solve time", record.result.metrics.solveTime);
      metrics.set("total time", record.result.metrics.totalTime);
      metrics.set("iteration count", record.result.metrics.iterationCount);
      metrics.set("converged", record.result.metrics.converged);

      WriteCandidateToParameterList(record.candidate, entry.sublist("candidate"));
      ++index;
    }
  }
}

}  // namespace Autotune
}  // namespace MueLu
