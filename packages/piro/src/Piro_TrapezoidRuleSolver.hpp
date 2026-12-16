// @HEADER
// *****************************************************************************
//        Piro: Strategy package for embedded analysis capabilitites
//
// Copyright 2010 NTESS and the Piro contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef PIRO_TRAPEZOIDRULESOLVER_H
#define PIRO_TRAPEZOIDRULESOLVER_H

#include "Piro_NewmarkSolver.hpp"

namespace Piro {

/** \brief The decorator of the trapezoid rule is the Newmark decorator. */
template <typename Scalar>
using TrapezoidDecorator = NewmarkDecorator<Scalar>;

/** \brief Trapezoid rule (average-acceleration Newmark, beta = 1/4, gamma = 1/2).

    Reads the "Trapezoid Rule" sublist of the Piro parameter list
    ("Solver Type" = "Trapezoid Rule"), which does not accept Beta or Gamma;
    use Piro::NewmarkSolver ("Solver Type" = "Newmark") for other values. */
template <typename Scalar>
class TrapezoidRuleSolver
    : public NewmarkSolver<Scalar> {

  public:

  /** \name Constructors/initializers */
  //@{

  /** \brief . */
  TrapezoidRuleSolver(const Teuchos::RCP<Teuchos::ParameterList> &appParams_,
                      const Teuchos::RCP<Thyra::ModelEvaluator<Scalar> > &model_,
                      const Teuchos::RCP<Thyra::AdaptiveSolutionManager> &solMgr_,
                      const Teuchos::RCP<Piro::ObserverBase<Scalar> > &observer_ = Teuchos::null
                      ) :
    NewmarkSolver<Scalar>(appParams_, model_, solMgr_, observer_, "Trapezoid Rule", 0.25, 0.5)
  {
  }

  //@}
};

}

#endif
