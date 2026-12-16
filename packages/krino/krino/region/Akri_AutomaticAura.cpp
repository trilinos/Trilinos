// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_AutomaticAura.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CurvatureErrorEstimator.hpp>
#include <Akri_InitialMeshSmoothing.hpp>

namespace krino {

bool does_region_need_automatic_aura(const CDFEM_Support & cdfemSupport,
    const InitialMeshSmoothing & initialMeshSmoothing,
    const RefinementSupport & refinementSupport)
{
  const bool isSnapping = cdfemSupport.get_cdfem_edge_degeneracy_handling() == SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE;
  // Keeping the boundary nodes fixed doesn't need the sides of the shared nodes.
  const bool isSmoothingWithSlidingBoundaryNodes = initialMeshSmoothing.smooth && initialMeshSmoothing.boundaryNodesSlide;
  return isSnapping || isSmoothingWithSlidingBoundaryNodes || does_interface_refinement_error_estimator_need_aura(refinementSupport);
}

}
