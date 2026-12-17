// @HEADER
// *****************************************************************************
//                 Belos: Block Linear Solvers Package
//
// Copyright 2004-2016 NTESS and the Belos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef BELOS_CURRENT_SOLUTION_PROVIDER_HPP
#define BELOS_CURRENT_SOLUTION_PROVIDER_HPP

/*! \file BelosCurrentSolutionProvider.hpp
    \brief Optional interface for iterations that can provide a current solution estimate.
*/

#include "BelosConfigDefs.hpp"
#include "BelosIteration.hpp"
#include "BelosLinearProblem.hpp"
#include "BelosTypes.hpp"

#include "Teuchos_RCP.hpp"

namespace Belos {

template<class ScalarType, class MV, class OP, class DM = DefaultDenseMatrix<int,ScalarType>>
class CurrentSolutionProvider : virtual public Iteration<ScalarType,MV,OP,DM> {
public:
  virtual ~CurrentSolutionProvider() {}

  /// \brief Whether this iteration can currently provide a solution estimate.
  ///
  /// The default is false, so callers fall back to the standard
  /// getCurrentUpdate() / LinearProblem::updateSolution() path, which
  /// avoids copying the solution for iterations that update it in place.
  /// Iterations that provide their own solution estimate should
  /// override this method.
  virtual bool hasCurrentSolution() const {
    return false;
  }

  //! Get the current update in solution space, if available separately.
  virtual Teuchos::RCP<const MV> getCurrentSolutionUpdate() const {
    return Teuchos::null;
  }

  /// \brief Get the current solution estimate in solution space.
  ///
  /// The default uses the standard getCurrentUpdate() /
  /// LinearProblem::updateSolution() path, without updating the
  /// LinearProblem.  If the iteration has no separate update, this returns
  /// the LinearProblem's current solution vector rather than a copy.
  virtual Teuchos::RCP<MV> getCurrentSolution() const {
    return this->getProblem().updateSolution(this->getCurrentUpdate());
  }
};

} // end Belos namespace

#endif /* BELOS_CURRENT_SOLUTION_PROVIDER_HPP */
