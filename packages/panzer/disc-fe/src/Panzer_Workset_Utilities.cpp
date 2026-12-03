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

namespace panzer {

  namespace {
    bool use_lazy_workset_evaluation = true;
  }

  void setUseLazyWorksetEvaluation(bool use_lazy_workset_evaluation_in)
  { use_lazy_workset_evaluation = use_lazy_workset_evaluation_in; }

  bool useLazyWorksetEvaluation()
  { return use_lazy_workset_evaluation; }

  void printWorkset(std::ostream& os, const panzer::Workset & workset, WorksetDetailsAccessor& /* wda */)
  { os << workset; }

  void printWorkset(std::ostream& os, const panzer::Workset & workset)
  { os << workset; }
}

#endif
