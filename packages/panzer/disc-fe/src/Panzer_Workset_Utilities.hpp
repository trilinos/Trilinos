// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef PANZER_WORKSET_UTILITIES_HPP
#define PANZER_WORKSET_UTILITIES_HPP

#include "Panzer_Traits.hpp"
#include "Panzer_Workset.hpp"
#include <iostream>

namespace panzer {

  /** \brief Set whether Panzer evaluators use lazy workset evaluation by default.
   *
   * This process-local switch lets examples and tests compare the lazy
   * BasisValues2/IntegrationValues2 path with the classic eager path without
   * changing every evaluator call site.
   */
  void setUseLazyWorksetEvaluation(bool use_lazy_workset_evaluation);

  /** \brief Return whether Panzer evaluators use lazy workset evaluation by default. */
  bool useLazyWorksetEvaluation();

  void printWorkset(std::ostream& os, const panzer::Workset & workset, WorksetDetailsAccessor& wda);
  void printWorkset(std::ostream& os, const panzer::Workset & workset);
}

#endif
