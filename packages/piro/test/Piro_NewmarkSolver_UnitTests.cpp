// @HEADER
// *****************************************************************************
//        Piro: Strategy package for embedded analysis capabilitites
//
// Copyright 2010 NTESS and the Piro contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

// Unit tests of Piro::NewmarkSolver on the oscillator u_tt + k u + p = 0
// (MockModelEval_C_Tpetra with "Stiffness" k, p = 1, u(0) = 0, u_t(0) = 1).

#include <string>
#include <vector>

#include "Piro_ConfigDefs.hpp"

#include "Tpetra_Core.hpp"

#include "MockModelEval_C_Tpetra.hpp"

#include "Piro_NewmarkSolver.hpp"
#include "Piro_ObserverBase.hpp"
#include "Piro_PerformSolve.hpp"
#include "Piro_SolverFactory.hpp"
#include "Piro_StratimikosUtils.hpp"
#include "Piro_TrapezoidRuleSolver.hpp"

#include "Stratimikos_DefaultLinearSolverBuilder.hpp"
#include "Thyra_DefaultModelEvaluatorWithSolveFactory.hpp"
#include "Thyra_VectorStdOps.hpp"

#include "Teuchos_UnitTestHarness.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"

namespace {

// Records time, displacement and velocity at every observed step.
class HistoryObserver : public Piro::ObserverBase<double> {
public:
  using Piro::ObserverBase<double>::observeSolution;

  void observeSolution(const Thyra::MultiVectorBase<double> &solution, double time) override
  {
    t.push_back(time);
    x.push_back(Thyra::get_ele(*solution.col(0), 0));
    v.push_back(Thyra::get_ele(*solution.col(1), 0));
  }

  std::vector<double> t, x, v;
};

constexpr double stiffness = 1.0e6;  // omega dt = 1e3 * 0.2 = 200

// Solves the oscillator with the given solver type. beta and gamma are set in
// the solver sublist only when positive.
Teuchos::RCP<HistoryObserver>
solveOscillator(const std::string &solverType, double beta = -1.0, double gamma = -1.0)
{
  using Teuchos::RCP;
  using Teuchos::rcp;

  // Time stepping and NOX settings of the trapezoid-rule test: 9 steps to t = 1.8.
  RCP<Teuchos::ParameterList> piroParams = Teuchos::getParametersFromXmlFile("input_Solve_TR_Thyra.xml");
  piroParams->set("Solver Type", solverType);
  if (solverType != "Trapezoid Rule") {
    piroParams->sublist(solverType) = piroParams->sublist("Trapezoid Rule");
    piroParams->remove("Trapezoid Rule");
  }
  if (beta > 0.0) piroParams->sublist(solverType).set("Beta", beta);
  if (gamma > 0.0) piroParams->sublist(solverType).set("Gamma", gamma);

  auto problemList = rcp(new Teuchos::ParameterList("Problem"));
  problemList->set("Stiffness", stiffness);
  auto model = rcp(new MockModelEval_C_Tpetra(Tpetra::getDefaultComm(), false, problemList));

  auto stratParams = Piro::extractStratimikosParams(piroParams);
  Stratimikos::DefaultLinearSolverBuilder linearSolverBuilder;
  linearSolverBuilder.setParameterList(stratParams);
  auto lowsFactory = createLinearSolveStrategy(linearSolverBuilder);
  auto modelWithSolve = rcp(new Thyra::DefaultModelEvaluatorWithSolveFactory<double>(model, lowsFactory));

  auto observer = rcp(new HistoryObserver());
  Piro::SolverFactory solverFactory;
  auto solver = solverFactory.createSolver<double>(piroParams, modelWithSolve, Teuchos::null, observer);

  Teuchos::ParameterList emptyList;
  Teuchos::Array<RCP<Thyra::VectorBase<double>>> responses;
  Teuchos::Array<Teuchos::Array<RCP<Thyra::MultiVectorBase<double>>>> sensitivities;
  Piro::PerformSolve(*solver, emptyList, responses, sensitivities);
  return observer;
}

// Discrete energy v^2 + k (x - x_static)^2 after each time step (the first
// record is the initial condition).
std::vector<double> stepEnergies(const HistoryObserver &h)
{
  const double x_static = -1.0 / stiffness;  // k x + p = 0 with p = 1
  std::vector<double> e;
  for (std::size_t n = 1; n < h.x.size(); ++n) {
    const double dx = h.x[n] - x_static;
    e.push_back(h.v[n] * h.v[n] + stiffness * dx * dx);
  }
  return e;
}

} // namespace

TEUCHOS_UNIT_TEST(Piro_NewmarkSolver, DefaultParametersAreTrapezoidRule)
{
  const auto tr   = solveOscillator("Trapezoid Rule");
  const auto nm   = solveOscillator("Newmark");
  const auto nm_e = solveOscillator("Newmark", 0.25, 0.5);

  TEST_EQUALITY(tr->x.size(), 10u);
  // Same floating-point results, not just close ones.
  TEST_COMPARE_ARRAYS(tr->t, nm->t);
  TEST_COMPARE_ARRAYS(tr->x, nm->x);
  TEST_COMPARE_ARRAYS(tr->v, nm->v);
  TEST_COMPARE_ARRAYS(tr->x, nm_e->x);
  TEST_COMPARE_ARRAYS(tr->v, nm_e->v);
}

TEUCHOS_UNIT_TEST(Piro_NewmarkSolver, TrapezoidRuleConservesEnergy)
{
  const auto e = stepEnergies(*solveOscillator("Trapezoid Rule"));
  TEST_EQUALITY(e.size(), 9u);
  for (std::size_t n = 1; n < e.size(); ++n) {
    TEST_FLOATING_EQUALITY(e[n], e[0], 1.0e-8);
  }
}

TEUCHOS_UNIT_TEST(Piro_NewmarkSolver, DissipatesModesWithLargeOmegaDt)
{
  // gamma = 0.7, beta = (gamma + 1/2)^2 / 4: spectral radius 2/3 as omega dt -> infinity.
  // The energy of the exact recurrence after step 9 is 1.72e-2 of that after step 1.
  const auto e = stepEnergies(*solveOscillator("Newmark", 0.36, 0.7));
  TEST_EQUALITY(e.size(), 9u);
  for (std::size_t n = 1; n < e.size(); ++n) {
    TEST_COMPARE(e[n], <, e[n - 1]);
  }
  TEST_COMPARE(e.back() / e.front(), <, 0.05);
  TEST_COMPARE(e.back() / e.front(), >, 0.005);
}

TEUCHOS_UNIT_TEST(Piro_NewmarkSolver, RejectsInvalidParameters)
{
  // gamma < 1/2
  TEST_THROW(solveOscillator("Newmark", 0.25, 0.4), Teuchos::Exceptions::InvalidParameter);
  // beta < (gamma + 1/2)^2 / 4
  TEST_THROW(solveOscillator("Newmark", 0.30, 0.7), Teuchos::Exceptions::InvalidParameter);
  // The trapezoid rule fixes beta and gamma.
  TEST_THROW(solveOscillator("Trapezoid Rule", 0.36, 0.7), Teuchos::Exceptions::InvalidParameter);
}
