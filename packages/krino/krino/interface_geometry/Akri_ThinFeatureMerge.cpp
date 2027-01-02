// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_ThinFeatureMerge.hpp>

#include <stk_util/util/ReportHandler.hpp>

namespace krino {

namespace {

// Whether geometry on these domains may take a point on those: geometry of other topology, with priority.
bool can_geometry_take_point(const DomainInfo & domainInfo,
    const DomainsOfPoint & geometryDomains,
    const DomainsOfPoint & pointDomains)
{
  if (geometryDomains.is_empty() || pointDomains.is_empty()) return false;
  if (do_any_domains_meet(domainInfo, geometryDomains, pointDomains)) return false;
  return domainInfo.does_have_priority_over(
      domainInfo.highest_priority_domain(geometryDomains), domainInfo.highest_priority_domain(pointDomains));
}

bool are_coordinates_lower(const stk::math::Vector3d & a, const stk::math::Vector3d & b)
{
  for (int i = 0; i < 3; ++i)
    if (a[i] != b[i]) return a[i] < b[i];
  return false;
}

struct AbsorbingCandidate
{
  size_t node;
  int priorityRank;
  double distance;
};

bool is_better_absorbing_candidate(const AbsorbingCandidate & candidate,
    const AbsorbingCandidate & best,
    const std::vector<stk::math::Vector3d> & candidateNodesCoords)
{
  if (candidate.priorityRank != best.priorityRank) return candidate.priorityRank < best.priorityRank;
  if (candidate.distance != best.distance) return candidate.distance < best.distance;
  return are_coordinates_lower(candidateNodesCoords[candidate.node], candidateNodesCoords[best.node]);
}

}

ThinFeatureMerge decide_thin_feature_merge(const DomainInfo & domainInfo,
    const CaptureTolerance & tolerance,
    const GeometryOfDomains & point,
    const CaptureStencil & stencil,
    const std::vector<stk::math::Vector3d> & candidateNodesCoords,
    const std::vector<const DomainsOfPoint *> & candidateNodesDomains,
    const std::optional<GeometryOfDomains> & nearbyHigherPriorityGeometry)
{
  STK_ThrowAssert(candidateNodesCoords.size() == candidateNodesDomains.size());

  std::optional<AbsorbingCandidate> best;
  for (size_t node = 0; node < candidateNodesCoords.size(); ++node)
  {
    const DomainsOfPoint & nodeDomains = *candidateNodesDomains[node];
    if (!can_geometry_take_point(domainInfo, nodeDomains, point.domains)) continue;
    if (!tolerance.is_near_geometry(candidateNodesCoords[node], point.local, point.distanceFrom, stencil)) continue;
    const AbsorbingCandidate candidate{node,
        domainInfo.priority_rank(domainInfo.highest_priority_domain(nodeDomains)),
        point.local.distance_to(candidateNodesCoords[node])};
    if (!best || is_better_absorbing_candidate(candidate, *best, candidateNodesCoords)) best = candidate;
  }
  if (best) return {ThinFeatureMergeAction::ABSORB_INTO_NODE, best->node};

  if (nearbyHigherPriorityGeometry &&
      can_geometry_take_point(domainInfo, nearbyHigherPriorityGeometry->domains, point.domains) &&
      tolerance.is_near_geometry(point.local.location(),
          nearbyHigherPriorityGeometry->local,
          nearbyHigherPriorityGeometry->distanceFrom,
          stencil))
    return {ThinFeatureMergeAction::DROP_FOR_NEARBY_GEOMETRY, 0};

  return {};
}

}
