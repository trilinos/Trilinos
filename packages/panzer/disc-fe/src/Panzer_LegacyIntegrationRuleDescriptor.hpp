// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef PANZER_LEGACY_INTEGRATION_RULE_DESCRIPTOR_HPP
#define PANZER_LEGACY_INTEGRATION_RULE_DESCRIPTOR_HPP

#include "Panzer_IntegrationRule.hpp"

namespace panzer {
namespace impl {

inline panzer::IntegrationDescriptor
legacyIntegrationRuleToWorksetDescriptor(const panzer::IntegrationRule & ir,
                                         const bool is_side_workset,
                                         const int side_index)
{
  const panzer::IntegrationDescriptor descriptor(ir);

  if(not is_side_workset)
    return descriptor;

  // Side worksets key their cached values by the local side they represent.
  // Legacy side-assembly paths only support SIDE and CV_BOUNDARY descriptors,
  // so preserve the distinct CV boundary case while rebuilding the standard
  // side-local rule identity for the others they can consume.
  switch(descriptor.getType()) {
  case panzer::IntegrationDescriptor::VOLUME:
  case panzer::IntegrationDescriptor::SIDE:
  case panzer::IntegrationDescriptor::SURFACE:
    return panzer::IntegrationDescriptor(descriptor.getOrder(),
                                         panzer::IntegrationDescriptor::SIDE,
                                         side_index);
  case panzer::IntegrationDescriptor::CV_BOUNDARY:
    return panzer::IntegrationDescriptor(descriptor.getOrder(),
                                         panzer::IntegrationDescriptor::CV_BOUNDARY,
                                         side_index);
  case panzer::IntegrationDescriptor::CV_VOLUME:
  case panzer::IntegrationDescriptor::CV_SIDE:
  case panzer::IntegrationDescriptor::NONE:
  default:
    return descriptor;
  }
}

} // namespace impl
} // namespace panzer

#endif
