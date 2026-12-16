// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "Panzer_EvaluationPolicy.hpp"

namespace panzer {

  namespace {
    CacheDependencies default_cache_dependencies = CacheDependencies::Yes;
  }

  void setDefaultCacheDependencies(const CacheDependencies cache_dependencies)
  { default_cache_dependencies = cache_dependencies; }

  CacheDependencies getDefaultCacheDependencies()
  { return default_cache_dependencies; }

}
