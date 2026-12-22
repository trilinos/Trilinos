// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_THINFEATUREMERGE_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_THINFEATUREMERGE_HPP_

#include <cstddef>
#include <optional>
#include <vector>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_DomainInfo.hpp>
#include <Akri_LocalGeometryOfPoint.hpp>

#include <stk_math/StkVector.hpp>

namespace krino {

// Geometry near a location: the domains it is on, the geometry linearized at a point on it, and the distance from the
// actual geometry (for the midpoint test of CaptureTolerance::is_near_geometry).
struct GeometryOfDomains
{
  DomainsOfPoint domains;
  LocalGeometryOfPoint local;
  CaptureTolerance::DistanceFromGeometry distanceFrom;
};

// What becomes of a point (an intersection point, or a crossing about to be cut) beside geometry closer than the
// capture tolerance, so that a thin gap or layer closes instead of being resolved by slivers:
// - ABSORB_INTO_NODE: a node nearby already on other geometry takes the point's domains, without moving, and
//   the point is not cut or snapped to;
// - DROP_FOR_NEARBY_GEOMETRY: geometry of higher priority is nearby (within the tolerance), represents the point, and
//   the point is dropped (not moved onto it);
// - KEEP: the point is captured, snapped to or cut as without thin features.
enum class ThinFeatureMergeAction
{
  KEEP,
  ABSORB_INTO_NODE,
  DROP_FOR_NEARBY_GEOMETRY
};

struct ThinFeatureMerge
{
  ThinFeatureMergeAction action{ThinFeatureMergeAction::KEEP};
  size_t node{0}; // the candidate node that absorbs the point (ABSORB_INTO_NODE)
};

// The merge of a point with the geometry near it (morph's agglomeration, and dropping where morph would project, by
// DomainInfo's priority):
// - A candidate node absorbs it (candidates: nodes on the point's stencil entity, such as the stencil's nodes, or the
//   nodes cut on it; candidateNodesCoords and candidateNodesDomains, empty for a node on none) if the node is on
//   domains that do not meet the point's (do_any_domains_meet: the same domain, or domains that meet, are left to the capture
//   and sharp-feature rules), whose highest-priority domain has priority over the point's, and the node is near the
//   point's geometry (CaptureTolerance::is_near_geometry).  Of several, the one of highest priority, then nearest the
//   point's linearized geometry, then with the lowest coordinates (x, then y, then z), so that the choice does not
//   depend on the order of the candidates.
// - Otherwise, the point is dropped for nearby geometry of higher priority that a query found
//   (nearbyHigherPriorityGeometry), if that geometry's domains do not meet the point's, its highest-priority domain
//   has priority over the point's, and the point is near it.
// The tolerance's reference is the stencil (stencilCoords), so every processor with the stencil decides the same.
ThinFeatureMerge decide_thin_feature_merge(const DomainInfo & domainInfo,
    const CaptureTolerance & tolerance,
    const GeometryOfDomains & point,
    const CaptureStencil & stencil,
    const std::vector<stk::math::Vector3d> & candidateNodesCoords,
    const std::vector<const DomainsOfPoint *> & candidateNodesDomains,
    const std::optional<GeometryOfDomains> & nearbyHigherPriorityGeometry);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_THINFEATUREMERGE_HPP_ */
