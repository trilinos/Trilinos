// @HEADER
// *****************************************************************************
//        Piro: Strategy package for embedded analysis capabilitites
//
// Copyright 2010 NTESS and the Piro contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef PIRO_NEWMARKSOLVER_H
#define PIRO_NEWMARKSOLVER_H

#include <iostream>
#include <string>

#include "Thyra_DefaultModelEvaluatorWithSolveFactory.hpp"
#include "Thyra_ResponseOnlyModelEvaluatorBase.hpp"
#include "Thyra_ModelEvaluatorDelegatorBase.hpp"
#include "Teuchos_ParameterList.hpp"
#include "Teuchos_RCP.hpp"
#include "Piro_ObserverBase.hpp"

#include "Piro_NOXSolver.hpp"
#include "Thyra_AdaptiveSolutionManager.hpp"

namespace Piro {

/** \brief Decorator that lets NOX solve one implicit Newmark step as a
    steady problem in the displacement x.

    Given the predictors x_pred_a, x_pred_v and the coefficients fdt2, tdt set
    by injectData(), it forms

      xdotdot = fdt2 (x - x_pred_a),  xdot = tdt (x - x_pred_v),

    and evaluates the underlying second-order model with alpha = tdt,
    beta = 1 and omega = fdt2. */
template <typename Scalar>
class NewmarkDecorator
    : public Thyra::ModelEvaluatorDelegatorBase<Scalar> {

  public:

  /** \name Constructors/initializers */
  //@{

  NewmarkDecorator(
                const Teuchos::RCP<Thyra::ModelEvaluator<Scalar> > &modelEvaluator
                );

  //@}

  /** \brief . */
  Teuchos::RCP<const Thyra::VectorBase<Scalar> > get_x() const;
  /** \brief . */
  Teuchos::RCP<const Thyra::VectorBase<Scalar> > get_x_dot() const;
  /** \brief . */
  Teuchos::RCP<const Thyra::VectorBase<Scalar> > get_x_dotdot() const;

   void reportFinalPoint(const Thyra::ModelEvaluatorBase::InArgs<Scalar>& finalPoint, const bool wasSolved);



  //! Method to give info to compute xDotDot(x), so that the
  // NOX solver can treat the time dep problem as steady
  void injectData(const Teuchos::RCP<Thyra::VectorBase<Scalar> >& x_,
                  const Teuchos::RCP<Thyra::VectorBase<Scalar> >& x_pred_a_, Scalar fdt2_,
                  const Teuchos::RCP<Thyra::VectorBase<Scalar> >& x_pred_v_, Scalar tdt_,
                  Scalar time_ );

  // Resize internal arrays when mesh is adapted
  void resize(const Teuchos::RCP<Thyra::VectorBase<Scalar> >& x_);

  /** \brief . */
  void evalModelImpl(
      const Thyra::ModelEvaluatorBase::InArgs<Scalar>& inArgs,
      const Thyra::ModelEvaluatorBase::OutArgs<Scalar>& outArgs) const;

  private:

   //These are set in the constructor and used in evalModel
   Teuchos::RCP<Thyra::DefaultModelEvaluatorWithSolveFactory<Scalar> > DMEWSF;
   Teuchos::RCP<Thyra::VectorBase<Scalar> > xDotDot;
   Teuchos::RCP<Thyra::VectorBase<Scalar> > xDot;
   Teuchos::RCP<Thyra::VectorBase<Scalar> > x_pred_a;
   Teuchos::RCP<Thyra::VectorBase<Scalar> > x_pred_v;
   Teuchos::RCP<Thyra::VectorBase<Scalar> > x_save;
   Scalar fdt2;
   Scalar tdt;
   Scalar time;

   Teuchos::RCP<Teuchos::FancyOStream> out;

};

/** \brief Implicit Newmark integrator for second-order transient problems.

    Integrates M xdotdot + f(xdot, x, t) = 0 with the Newmark scheme

      x_{n+1} = x_n + dt v_n + dt^2 ((1/2 - beta) a_n + beta a_{n+1}),
      v_{n+1} = v_n + dt ((1 - gamma) a_n + gamma a_{n+1}),

    solving for x_{n+1} with NOX at every step. Parameters are read from the
    "Newmark" sublist of the Piro parameter list ("Solver Type" = "Newmark"):
    "Beta" and "Gamma" (defaults 1/4 and 1/2, the trapezoid rule), plus the
    same keys as the "Trapezoid Rule" sublist.

    Only unconditionally stable parameters are accepted: gamma >= 1/2 and
    beta >= (gamma + 1/2)^2 / 4. Gamma = 1/2 gives a second-order, non-dissipative
    scheme. Gamma > 1/2 with beta = (gamma + 1/2)^2 / 4 is first-order and damps
    modes with large omega dt: the spectral radius tends to
    |1 - 2 / (gamma + 1/2)| as omega dt goes to infinity (2/3 for gamma = 0.7),
    where omega is the angular frequency of a mode. This is algorithmic
    dissipation only; no viscous term is added to the model.

    Piro::TrapezoidRuleSolver is this solver with beta = 1/4 and gamma = 1/2
    fixed. */
template <typename Scalar>
class NewmarkSolver
    : public Thyra::ResponseOnlyModelEvaluatorBase<Scalar> {


  public:

  /** \name Constructors/initializers */
  //@{

  /** \brief Reads the "Newmark" sublist of appParams, including Beta and Gamma. */
  NewmarkSolver(const Teuchos::RCP<Teuchos::ParameterList> &appParams,
                const Teuchos::RCP<Thyra::ModelEvaluator<Scalar> > &model,
                const Teuchos::RCP<Thyra::AdaptiveSolutionManager> &solMgr,
                const Teuchos::RCP<Piro::ObserverBase<Scalar> > &observer = Teuchos::null
                );

  //@}

/** \name Overridden from Thyra::ModelEvaluatorBase. */
  //@{
  /** \brief . */
  Thyra::ModelEvaluatorBase::InArgs<Scalar> getNominalValues() const;
  /** \brief . */
  Thyra::ModelEvaluatorBase::InArgs<Scalar> createInArgs() const;
  /** \brief . */
  Teuchos::RCP<const Thyra::VectorSpaceBase<Scalar> > get_p_space(int l) const;
  /** \brief . */
  Teuchos::RCP<const Thyra::VectorSpaceBase<Scalar> > get_g_space(int j) const;
  /** \brief . */
  Teuchos::RCP<Piro::NOXSolver<Scalar> > getNOXSolver() const;
  /** \brief . */
  Teuchos::RCP<Piro::NewmarkDecorator<Scalar> > getDecorator() const;
  /** \brief . */
  Teuchos::RCP<Thyra::AdaptiveSolutionManager> getSolutionManager() const;
  /** \brief Newmark beta. */
  Scalar getBeta() const { return beta_; }
  /** \brief Newmark gamma. */
  Scalar getGamma() const { return gamma_; }
  /** \brief .*/
  void disableCalcInitAccel() { calc_init_accel_ = false; };
  /** \brief .*/
  void enableCalcInitAccel() { calc_init_accel_ = true; };
  /** \brief Start from static equilibrium: solve K x = f (no inertia) once
      before the time loop, then set v = a = 0. Takes precedence over the
      initial-acceleration heuristic (calc_init_accel_), whose perturbation
      parameter 4e6/dt^2 degenerates to a near-static solve anyway when dt
      is large relative to the structural time scale, yielding a spurious
      a_init = pert*x_static instead of a physical acceleration. */
  void enableStaticInitSolve() { static_init_solve_ = true; };
  /** \brief .*/
  void disableStaticInitSolve() { static_init_solve_ = false; };

  /** \brief Set the start time of the integration window.

      By default the window (Initial Time, Final Time) is fixed at construction
      from the solver parameter list. These setters let a driver --
      e.g. a coupling loop that advances the solver one outer step at a time --
      retarget the window to successive segments of global simulation time
      before each evalModel call, mirroring Piro::TempusSolver's
      setStartTime/setFinalTime. The model then sees true simulation time
      through InArgs::set_t (a time-dependent boundary condition, body force, or
      material lookup gets the correct time instead of the fixed window's).
      The internal time step delta_t = (Final - Initial) / Num Time Steps is
      recomputed; the dynamics depend only on delta_t, so shifting the window's
      origin leaves the integration unchanged. */
  void setStartTime(const Scalar start_time) { t_init = start_time; delta_t = (t_final - t_init) / numTimeSteps; }
  /** \brief Set the final time of the integration window (recomputes delta_t). */
  void setFinalTime(const Scalar final_time) { t_final = final_time; delta_t = (t_final - t_init) / numTimeSteps; }
  /** \brief Start time of the current integration window. */
  Scalar getStartTime() const { return t_init; }
  /** \brief Final time of the current integration window. */
  Scalar getFinalTime() const { return t_final; }
  //@}

protected:

  /** \brief For integrators of the Newmark family with fixed parameters.

      Reads the sublist sublistName of appParams, which must not contain Beta
      or Gamma, and uses the given beta and gamma. */
  NewmarkSolver(const Teuchos::RCP<Teuchos::ParameterList> &appParams,
                const Teuchos::RCP<Thyra::ModelEvaluator<Scalar> > &model,
                const Teuchos::RCP<Thyra::AdaptiveSolutionManager> &solMgr,
                const Teuchos::RCP<Piro::ObserverBase<Scalar> > &observer,
                const std::string &sublistName,
                Scalar beta,
                Scalar gamma
                );

private:

  /** \brief Common construction. Reads Beta and Gamma from the sublist when
      paramsInList is true, otherwise uses beta and gamma. */
  NewmarkSolver(const Teuchos::RCP<Teuchos::ParameterList> &appParams,
                const Teuchos::RCP<Thyra::ModelEvaluator<Scalar> > &model,
                const Teuchos::RCP<Thyra::AdaptiveSolutionManager> &solMgr,
                const Teuchos::RCP<Piro::ObserverBase<Scalar> > &observer,
                const std::string &sublistName,
                bool paramsInList,
                Scalar beta,
                Scalar gamma
                );

  /** \name Overridden from Thyra::ModelEvaluatorDefaultBase. */
  //@{
  /** \brief . */
  Thyra::ModelEvaluatorBase::OutArgs<Scalar> createOutArgsImpl() const;

  /** \brief . */
  void evalModelImpl(
      const Thyra::ModelEvaluatorBase::InArgs<Scalar>& inArgs,
      const Thyra::ModelEvaluatorBase::OutArgs<Scalar>& outArgs) const;
  //@}

  /** \brief . */
  Teuchos::RCP<const Teuchos::ParameterList>
    getValidParameters(bool paramsInList) const;

   //These are set in the constructor and used in evalModel
   mutable Teuchos::RCP<Teuchos::ParameterList> appParams;
   Teuchos::RCP<Piro::NewmarkDecorator<Scalar> > model;
   Teuchos::RCP<Piro::ObserverBase<Scalar> > observer;
   Teuchos::RCP<Thyra::AdaptiveSolutionManager> solMgr;
   Teuchos::RCP<Teuchos::FancyOStream> out;
   Teuchos::EVerbosityLevel solnVerbLevel;

   Teuchos::RCP<Piro::NOXSolver<Scalar> > noxSolver;

   std::string solverName;

   int num_p;
   int num_g;

   int numTimeSteps;
   Scalar t_init, t_final, delta_t;

   // Newmark parameters; beta = 1/4, gamma = 1/2 is the trapezoid rule.
   Scalar beta_{0.25}, gamma_{0.5};

   mutable bool calc_init_accel_{true};
   mutable bool static_init_solve_{false};
};

}

#include "Piro_NewmarkSolver_Def.hpp"

#endif
