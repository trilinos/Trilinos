// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_SHARPFEATUREINTERSECTIONPOINTS_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_SHARPFEATUREINTERSECTIONPOINTS_HPP_

#include <functional>
#include <vector>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_Intersection_Points.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>

namespace krino {

// The face and interior points of sharp features, by rank, in which a point within the snap
// tolerance of a lower-dimensional entity is moved onto it.

// Drop the nodes of the stencil of an intersection point (with these coordinates) whose weights are
// negligible (CaptureTolerance::is_near_facet_of_simplex, the stencil its own mesh entity), keeping
// the node with the largest weight if all are, and renormalize the weights of the rest.  This moves
// a point that is within the tolerance of a lower-dimensional entity onto it: an interior point near
// a face becomes a face point, a face point near an edge an edge point, and a point near a node is
// left with that node alone.
void reduce_intersection_point_stencil(const std::vector<stk::math::Vector3d> & nodeCoords,
    std::vector<stk::mesh::Entity> & nodes,
    std::vector<double> & weights,
    const CaptureTolerance & tolerance);

inline bool is_corner_intersection_point(const IntersectionPoint & intersectionPoint)
{
  return 3 == intersectionPoint.get_domains().get_codimension();
}
inline bool is_sharp_edge_intersection_point(const IntersectionPoint & intersectionPoint)
{
  return 2 == intersectionPoint.get_domains().get_codimension();
}

// Whether the points have the same domains and the same stencil nodes, in any order, with the
// weights of each node within tol.
bool is_same_intersection_point(
    const IntersectionPoint & a, const IntersectionPoint & b, const double tol);

// The coordinates of a stencil node, for the closeness of points with the same stencil.
using CoordinatesOfNode = std::function<stk::math::Vector3d(stk::mesh::Entity)>;
CoordinatesOfNode coordinates_of_mesh_node(const stk::mesh::BulkData & mesh);

// Whether point is at capturing, as the same point or one of its lower multiplicity: the same
// stencil nodes, in any order, at the same place within the tolerance (with the stencil as its own
// mesh entity), and domains that capturing's contain (as a multiset).  So a corner of a surface,
// with domains {0,0,0}, captures the crossings of its edges ({0,0}) as near it.
bool is_captured_by_intersection_point(const DomainInfo & domainInfo,
    const IntersectionPoint & capturing,
    const IntersectionPoint & point,
    const CaptureTolerance & tolerance,
    const CoordinatesOfNode & coordinatesOfNode);

// The point with its stencil reduced by the tolerance and its stencil nodes sorted by global id.
IntersectionPoint reduced_intersection_point_in_canonical_form(
    const stk::mesh::BulkData & mesh, const IntersectionPoint & intersectionPoint, const CaptureTolerance & tolerance);

// Sort points in canonical form into an order that depends only on the model coordinates of their
// stencil nodes, their weights and domains, the same on every build and for any parallel
// decomposition: interior points, then face, edge, and single-node (captured) points; each by its
// stencil nodes' coordinates (in single precision), then by more domains first (so a point comes
// before the ones it can capture), then domains, then weights.  Global ids, which refinement assigns
// differently for different decompositions and builds, only break exact ties.
void sort_intersection_points_in_canonical_order(
    const stk::mesh::BulkData & mesh, const DomainInfo & domainInfo, std::vector<IntersectionPoint> & intersectionPoints);

// Remove the points that an earlier one captures (is_captured_by_intersection_point).  The points
// must be in canonical order, so that a point comes before the ones it can capture.
void remove_repeated_intersection_points(const DomainInfo & domainInfo,
    std::vector<IntersectionPoint> & intersectionPoints,
    const CaptureTolerance & tolerance,
    const CoordinatesOfNode & coordinatesOfNode);

// The intersection points of one codimension (3: corners; 2: sharp-edge crossings; 1: crossings
// of a surface), each reduced by tol to the entity it is within tol of, in canonical order, without
// repeats of the same point (to roundoff): distinct points within tol of each other are all kept.
// The points must be in the stencil of the parent element, so that tol is measured on it.
std::vector<IntersectionPoint>
reduced_intersection_points_of_codimension(const stk::mesh::BulkData & mesh,
    const DomainInfo & domainInfo,
    const std::vector<IntersectionPoint> & intersectionPoints,
    const int codimension,
    const CaptureTolerance & tolerance);
}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_SHARPFEATUREINTERSECTIONPOINTS_HPP_ */
