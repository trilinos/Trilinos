// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MultipleEdgeCrossings.hpp>

#include <Akri_CrossingAtEdgeEnd.hpp>

#include <tuple>
#include <algorithm>
#include <array>
#include <stk_util/util/ReportHandler.hpp>


namespace krino {

// The edge with the end at 0 the one with the smaller coordinates (are_edge_ends_in_decreasing_coordinate_order; its
// nodes kept with them), so that every element with the edge decides the same; whether that reverses it.
struct OrderedEdge
{
  std::vector<stk::math::Vector3d> coords;
  std::vector<stk::mesh::Entity> nodes;
  bool reversed;
  CaptureStencil stencil() const { return nodes.empty() ? CaptureStencil(coords) : CaptureStencil(coords, nodes); }
};

static OrderedEdge ordered_edge(const CaptureStencil & edge)
{
  STK_ThrowAssert(edge.coords.size() == 2);
  const stk::math::Vector3d & x0 = edge.coords[0];
  const stk::math::Vector3d & x1 = edge.coords[1];
  OrderedEdge ordered;
  ordered.reversed = are_edge_ends_in_decreasing_coordinate_order(edge);
  ordered.coords = ordered.reversed ? std::vector<stk::math::Vector3d>{x1, x0} : std::vector<stk::math::Vector3d>{x0, x1};
  if (!edge.nodes.empty())
    ordered.nodes = ordered.reversed ? std::vector<stk::mesh::Entity>{edge.nodes[1], edge.nodes[0]} :
        std::vector<stk::mesh::Entity>{edge.nodes[0], edge.nodes[1]};
  return ordered;
}

// Remove the close crossings of the edge (positions along it): each two neighboring crossings at the
// same place within the tolerance (CaptureTolerance::are_at_same_place_in_simplex, relative to the
// mesh entity holding the edge), where the edge crosses the surface and back within the tolerance, as
// beside a sharp feature moved within the tolerance onto the edge.  Removing them in pairs keeps what
// the signs at the ends show.
static void remove_close_crossings(std::vector<double> & positions,
    const CaptureStencil & edge,
    const CaptureTolerance & tolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  std::sort(positions.begin(), positions.end());
  std::vector<double> kept;
  for (size_t i = 0; i < positions.size(); ++i)
  {
    if (i + 1 < positions.size() &&
        tolerance.are_at_same_place_in_simplex(edge,
            {1. - positions[i], positions[i]},
            {1. - positions[i + 1], positions[i + 1]},
            meshEntity))
      ++i;
    else
      kept.push_back(positions[i]);
  }
  positions.swap(kept);
}

static std::optional<int> end_of_ordered_edge_at_crossing(const double position,
    const CaptureStencil & orderedEdge,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  return atEndTolerance ? atEndTolerance->captured_end_of_edge(orderedEdge, position, meshEntity) :
      std::optional<int>((position <= 0.5) ? 0 : 1);
}

std::optional<int> end_of_edge_at_crossing(const double positionFromNode0,
    const CaptureStencil & edge,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  const OrderedEdge ordered = ordered_edge(edge);
  const std::optional<int> end = end_of_ordered_edge_at_crossing(
      ordered.reversed ? 1. - positionFromNode0 : positionFromNode0, ordered.stencil(), atEndTolerance, meshEntity);
  if (!end) return std::nullopt;
  return ordered.reversed ? 1 - *end : *end;
}

std::vector<double> ordinary_crossings_beside_captured_ends(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const std::array<bool, 2> & isEndCaptured,
    const std::optional<CaptureTolerance> & endTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  std::vector<double> kept;
  for (const double position : positionsFromNode0)
  {
    const std::optional<int> end = end_of_edge_at_crossing(position, edge, endTolerance, meshEntity);
    if (!end || !isEndCaptured[*end]) kept.push_back(position);
  }
  return kept;
}

std::vector<MultipleCrossingToCut> multiple_crossings_to_cut(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  // The crossings are paired from the end with the smaller coordinates, so that
  // every element with the edge, on any processor, removes the same close crossings.
  const OrderedEdge ordered = ordered_edge(edge);
  const CaptureStencil orderedEdge = ordered.stencil();

  std::vector<double> positions;
  positions.reserve(positionsFromNode0.size());
  for (const double position : positionsFromNode0)
    positions.push_back(ordered.reversed ? 1. - position : position);
  remove_close_crossings(positions, orderedEdge, captureTolerance, meshEntity);

  std::vector<MultipleCrossingToCut> crossings;
  crossings.reserve(positions.size());
  for (const double found : positions)
  {
    const std::optional<int> capturedEnd = end_of_ordered_edge_at_crossing(found, orderedEdge, atEndTolerance, meshEntity);
    const double position = capturedEnd ? double(*capturedEnd) : found;
    const bool isAtEndFromBeyondCaptureTolerance =
        capturedEnd && captureTolerance.captured_end_of_edge(orderedEdge, found, meshEntity) != capturedEnd;
    crossings.push_back(ordered.reversed ? MultipleCrossingToCut{1. - position, 1. - found, isAtEndFromBeyondCaptureTolerance} :
                                           MultipleCrossingToCut{position, found, isAtEndFromBeyondCaptureTolerance});
  }
  std::sort(crossings.begin(), crossings.end(),
      [](const MultipleCrossingToCut & a, const MultipleCrossingToCut & b)
      { return std::tie(a.position, a.foundPosition) < std::tie(b.position, b.foundPosition); });
  return crossings;
}

std::vector<double> multiple_crossing_positions_to_cut(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  std::vector<double> positions;
  for (const MultipleCrossingToCut & crossing :
      multiple_crossings_to_cut(positionsFromNode0, edge, captureTolerance, atEndTolerance, meshEntity))
    positions.push_back(crossing.position);
  return positions;
}

std::optional<CaptureTolerance> multiple_crossing_end_tolerance(const bool areSharpFeaturesIdentifiedAndCut,
    const MultipleCrossingEndTolerance chosen,
    const CaptureTolerance & captureTolerance)
{
  constexpr double coarseEndTolerance = 0.33;
  if (areSharpFeaturesIdentifiedAndCut) return captureTolerance;
  switch (chosen)
  {
    case MultipleCrossingEndTolerance::CAPTURE_TOLERANCE: return captureTolerance;
    case MultipleCrossingEndTolerance::NEAREST_END: return std::nullopt;
    case MultipleCrossingEndTolerance::THIRD_OF_EDGE: break;
  }
  return CaptureTolerance::relative(coarseEndTolerance);
}

static bool is_on_every_surface(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const std::vector<int> & surfaces)
{
  return std::all_of(surfaces.begin(), surfaces.end(),
      [&](const int surface) { return is_on_surface(domainInfo, domains, surface); });
}

bool edge_is_chord_of_interface(const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces)
{
  return is_on_every_surface(domainInfo, end0Domains, interfaceSurfaces) &&
      is_on_every_surface(domainInfo, end1Domains, interfaceSurfaces);
}

std::vector<MultipleCrossingToCut> multiple_crossings_to_insert(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  std::vector<MultipleCrossingToCut> crossings =
      multiple_crossings_to_cut(positionsFromNode0, edge, captureTolerance, atEndTolerance, meshEntity);
  std::erase_if(crossings,
      [&](const MultipleCrossingToCut & crossing)
      {
        return (crossing.position == 0. && is_on_every_surface(domainInfo, end0Domains, interfaceSurfaces)) ||
            (crossing.position == 1. && is_on_every_surface(domainInfo, end1Domains, interfaceSurfaces));
      });
  return crossings;
}

std::vector<double> multiple_crossing_positions_to_insert(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity)
{
  std::vector<double> positions;
  for (const MultipleCrossingToCut & crossing : multiple_crossings_to_insert(positionsFromNode0,
           edge, domainInfo, end0Domains, end1Domains, interfaceSurfaces, captureTolerance, atEndTolerance, meshEntity))
    positions.push_back(crossing.position);
  return positions;
}

}
