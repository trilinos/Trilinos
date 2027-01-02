// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CrossingAtEdgeEnd.hpp>

#include <Akri_EntityOrder.hpp>
#include <Akri_ThinFeatureGeometry.hpp>

#include <stk_util/util/ReportHandler.hpp>

#include <vector>

namespace krino {

bool are_edge_ends_in_decreasing_coordinate_order(const CaptureStencil & edge)
{
  STK_ThrowAssert(edge.coords.size() == 2);
  return less_by_coordinates_because_it_impacts_structure(edge.coords[1], edge.coords[0]);
}

std::optional<int> captured_end_of_edge_in_coordinate_order(const CaptureTolerance & tolerance,
    const CaptureStencil & edge,
    const double position,
    const std::optional<CaptureStencil> & meshEntity)
{
  if (!are_edge_ends_in_decreasing_coordinate_order(edge)) return tolerance.captured_end_of_edge(edge, position, meshEntity);
  const std::vector<stk::math::Vector3d> coords{edge.coords[1], edge.coords[0]};
  std::vector<stk::mesh::Entity> nodes;
  if (!edge.nodes.empty()) nodes = {edge.nodes[1], edge.nodes[0]};
  const std::optional<int> end = tolerance.captured_end_of_edge(
      nodes.empty() ? CaptureStencil(coords) : CaptureStencil(coords, nodes), 1. - position, meshEntity);
  if (!end) return std::nullopt;
  return 1 - *end;
}

std::optional<int> end_capturing_single_edge_crossing(const CaptureTolerance & tolerance,
    const CaptureStencil & edge,
    const double position,
    const std::optional<CaptureStencil> & meshEntity,
    const std::optional<ThinGapsOfCrossing> & thinGaps)
{
  const std::optional<int> end = captured_end_of_edge_in_coordinate_order(tolerance, edge, position, meshEntity);
  if (!end || !thinGaps) return end;
  const CaptureStencil reference = meshEntity ? *meshEntity : edge;
  if (can_node_be_on_domains_beside_nearest_geometry(thinGaps->geometry,
          thinGaps->crossingDomains(),
          edge.coords[*end],
          tolerance.farthest_distance_near_geometry(reference)))
    return end;
  return std::nullopt;
}

}
