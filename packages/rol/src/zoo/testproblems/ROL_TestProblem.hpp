// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/** \file
    \brief  Contains definitions of test objective functions.
    \author Created by D. Ridzal and D. Kouri.
 */

#ifndef ROL_TESTPROBLEMS_HPP
#define ROL_TESTPROBLEMS_HPP

#include "ROL_Problem.hpp"
#include "ROL_Bounds.hpp"
#include "ROL_RandomVector.hpp"

namespace ROL {

template<class Real>
class TestProblem {
public:
  virtual ~TestProblem(void) {}
  TestProblem(void) {}
  virtual Ptr<Objective<Real>>           getObjective(void) const = 0;
  virtual Ptr<Vector<Real>>              getInitialGuess(void) const = 0;
  virtual Ptr<Vector<Real>>              getSolution(const int i = 0) const = 0;
  virtual int                            getNumSolutions(void) const {
    return 1;
  }
  virtual Ptr<BoundConstraint<Real>>     getBoundConstraint(void) const {
    return nullPtr;
  }
  virtual Ptr<Constraint<Real>>          getEqualityConstraint(void) const {
    return nullPtr;
  }
  virtual Ptr<Vector<Real>>              getEqualityMultiplier(void) const {
    return nullPtr;
  }
  virtual Ptr<Constraint<Real>>          getInequalityConstraint(void) const {
    return nullPtr;
  }
  virtual Ptr<Vector<Real>>              getInequalityMultiplier(void) const {
    return nullPtr;
  }
  virtual Ptr<BoundConstraint<Real>>     getInequalityBoundConstraint(void) const {
    return nullPtr;
  }
  virtual Ptr<Constraint<Real>>          getLinearEqualityConstraint(void) const {
    return nullPtr;
  }
  virtual Ptr<Vector<Real>>              getLinearEqualityMultiplier(void) const {
    return nullPtr;
  }
  virtual Ptr<Constraint<Real>>          getLinearInequalityConstraint(void) const {
    return nullPtr;
  }
  virtual Ptr<Vector<Real>>              getLinearInequalityMultiplier(void) const {
    return nullPtr;
  }
  virtual Ptr<BoundConstraint<Real>>     getLinearInequalityBoundConstraint(void) const {
    return nullPtr;
  }

  void get(Ptr<Problem<Real>> &problem,
           Ptr<Vector<Real>>  &x0,
           std::vector<Ptr<Vector<Real>>> &x) const {
    x0 = getInitialGuess()->clone();
    x0->set(*getInitialGuess());
    x.resize(getNumSolutions());
    for (int i = 0; i < getNumSolutions(); ++i) {
      x[i] = getSolution(i)->clone();
      x[i]->set(*getSolution(i));
    }

    const auto obj = getObjective();
    const auto bnd = getBoundConstraint();
    const auto econ = getEqualityConstraint();
    const auto emul = getEqualityMultiplier();
    const auto icon = getInequalityConstraint();
    const auto imul = getInequalityMultiplier();
    const auto ibnd = getInequalityBoundConstraint();
    const auto lecon = getLinearEqualityConstraint();
    const auto lemul = getLinearEqualityMultiplier();
    const auto licon = getLinearInequalityConstraint();
    const auto limul = getLinearInequalityMultiplier();
    const auto libnd = getLinearInequalityBoundConstraint();
    
    problem = makePtr<Problem<Real>>(obj,x0);
    if (bnd!=nullPtr)
      problem->addBoundConstraint(bnd);
    if (econ!=nullPtr && emul!=nullPtr)
      problem->addConstraint("Nonlinear Equality",econ,emul);
    if (icon!=nullPtr && imul!=nullPtr && ibnd!=nullPtr)
      problem->addConstraint("Nonlinear Inequality",icon,imul,ibnd);
    if (lecon!=nullPtr && lemul!=nullPtr)
      problem->addLinearConstraint("Linear Equality",lecon,lemul);
    if (licon!=nullPtr && limul!=nullPtr && libnd!=nullPtr)
      problem->addLinearConstraint("Linear Inequality",licon,limul,libnd);
  }
};
} // namespace ROL

#endif
