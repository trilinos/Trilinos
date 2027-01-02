// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_INCLUDE_AKRI_INTERSECTION_POINTS_H_
#define KRINO_INCLUDE_AKRI_INTERSECTION_POINTS_H_

#include <Akri_InterfaceID.hpp>
#include <Akri_NodeToCapturedDomains.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <vector>

namespace krino {

class CDFEM_Support;
class Phase_Support;
class CDFEM_Parent_Edge;
class InterfaceGeometry;

// A point, and the domains it is on.  A point that a coarser tolerance than the capture tolerance moved onto a node
// (as the multiple-crossing end tolerance does) is absorbed: the node stands for its domains, but is farther from them
// than the capture tolerance, so the node is on them only in its domains, not in its domains within the capture
// tolerance (SubElementNode::get_node_domains_within_capture_tolerance).
// Whether an end of an edge is on an interface by its domains (as a node captured on it), which then has no side: the
// signs at the ends show none of the edge's crossings of it.
enum class EndsOnInterface
{
  NONE,
  SOME
};

// Whether the domains of a point (or added to a node) are within the capture tolerance of it, or absorbed from beyond it
// (as the multiple-crossing end tolerance moves a crossing onto an end farther than the capture tolerance).
enum class DomainsWithin
{
  CAPTURE_TOLERANCE,
  ABSORBED_FROM_BEYOND
};

class IntersectionPoint
{
public:
  IntersectionPoint(const bool owned,
      const std::vector<stk::mesh::Entity> & nodes,
      const std::vector<double> & weights,
      const DomainsOfPoint & domains,
      const DomainsWithin domainsWithin = DomainsWithin::CAPTURE_TOLERANCE)
  : mOwned(owned), mNodes(nodes), mWeights(weights), mDomains(domains),
    mDomainsWithin(domainsWithin) {STK_ThrowAssert(mNodes.size() == mWeights.size());}
  bool is_owned() const { return mOwned; }
  const std::vector<stk::mesh::Entity> & get_nodes() const { return mNodes; }
  const std::vector<double> & get_weights() const { return mWeights; }
  const DomainsOfPoint & get_domains() const { return mDomains; }
  DomainsWithin domains_within() const { return mDomainsWithin; }
  bool is_absorbed_from_beyond_capture_tolerance() const { return mDomainsWithin == DomainsWithin::ABSORBED_FROM_BEYOND; }
private:
  bool mOwned;
  std::vector<stk::mesh::Entity> mNodes;
  std::vector<double> mWeights;
  DomainsOfPoint mDomains;
  DomainsWithin mDomainsWithin;
};

class InterpolationPoint
{
public:
  InterpolationPoint(const std::vector<stk::mesh::Entity> & nodes, const std::vector<double> & weights)
  : mNodes(nodes), mWeights(weights) {STK_ThrowAssert(mNodes.size() == mWeights.size());}
  const std::vector<stk::mesh::Entity> & get_nodes() const { return mNodes; }
  const std::vector<double> & get_weights() const { return mWeights; }
private:
  std::vector<stk::mesh::Entity> mNodes;
  std::vector<double> mWeights;
};

struct EdgeIntersection
{
  EdgeIntersection(const DomainInfo & domainInfo, const IntersectionPoint & intersectionPt);
  std::array<stk::mesh::Entity,2> nodes;
  double crossingLocation;
  InterfaceID interface;
};

template <typename T>
bool any_entity_in_first_vector_is_contained_in_second_sorted_vector(const std::vector<T> & firstVec, const std::vector<T> & secondVec)
{
  for (auto && first : firstVec)
    if (std::binary_search(secondVec.begin(), secondVec.end(), first))
      return true;
  return false;
}

typedef std::function<bool(const std::vector<stk::mesh::Entity> &, const DomainsOfPoint &)> IntersectionPointFilter;

bool domains_already_snapped_to_node_are_also_at_intersection_point(const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    stk::mesh::Entity node,
    const DomainsOfPoint & intersectionPointDomains);
std::string debug_output(const stk::mesh::BulkData & mesh, const IntersectionPoint & intersectionPoint);

IntersectionPointFilter keep_all_intersection_points_filter();

std::vector<IntersectionPoint> build_all_intersection_points(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const InterfaceGeometry & geometry,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains);

std::vector<IntersectionPoint> build_uncaptured_intersection_points(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const InterfaceGeometry & geometry,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains);

std::vector<size_t> update_intersection_points_after_snap_iteration(const stk::mesh::BulkData & mesh,
  const stk::mesh::Selector & elementSelector,
  const InterfaceGeometry & geometry,
  const std::vector<stk::mesh::Entity> & iterationSortedSnapNodes,
  const NodeToCapturedDomainsMap & nodesToCapturedDomains,
  std::vector<IntersectionPoint> & intersectionPoints);

}

#endif /* KRINO_INCLUDE_AKRI_INTERSECTION_POINTS_H_ */
