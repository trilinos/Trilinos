// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MultipleEdgeCrossings.hpp>
#include <algorithm>
#include <array>


namespace krino {

// Remove the close crossings of the edge (positions along it): each two neighboring crossings at the
// same place within the tolerance (CaptureTolerance::are_at_same_place_in_simplex, relative to the
// mesh entity holding the edge), where the edge crosses the surface and back within the tolerance, as
// beside a sharp feature moved within the tolerance onto the edge.  Removing them in pairs keeps what
// the signs at the ends show.
static void remove_close_crossings(std::vector<double> & positions,
    const std::vector<stk::math::Vector3d> & edgeCoords,
    const CaptureTolerance & tolerance,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords)
{
  std::sort(positions.begin(), positions.end());
  std::vector<double> kept;
  for (size_t i = 0; i < positions.size(); ++i)
  {
    if (i + 1 < positions.size() &&
        tolerance.are_at_same_place_in_simplex(edgeCoords,
            {1. - positions[i], positions[i]},
            {1. - positions[i + 1], positions[i + 1]},
            meshEntityCoords))
      ++i;
    else
      kept.push_back(positions[i]);
  }
  positions.swap(kept);
}

std::vector<double> multiple_crossing_positions_to_cut(const std::vector<double> & positionsFromNode0,
    const stk::math::Vector3d & x0,
    const stk::math::Vector3d & x1,
    const CaptureTolerance & closeCrossingTolerance,
    const CaptureTolerance & atEndTolerance,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords)
{
  // The crossings are paired from the end with the lexicographically smaller coordinates, so that
  // every element with the edge, on any processor, removes the same close crossings.
  const bool reversed =
      std::lexicographical_compare(x1.data(), x1.data() + 3, x0.data(), x0.data() + 3);
  const std::vector<stk::math::Vector3d> edgeCoords = reversed ? std::vector<stk::math::Vector3d>{x1, x0} :
      std::vector<stk::math::Vector3d>{x0, x1};

  std::vector<double> positions;
  positions.reserve(positionsFromNode0.size());
  for (const double position : positionsFromNode0)
    positions.push_back(reversed ? 1. - position : position);
  remove_close_crossings(positions, edgeCoords, closeCrossingTolerance, meshEntityCoords);

  const std::array<stk::math::Vector3d, 2> edgeEnds{{edgeCoords[0], edgeCoords[1]}};
  for (auto & position : positions)
  {
    const std::optional<int> capturedEnd =
        atEndTolerance.captured_end_of_edge_in_mesh_entity(edgeEnds, position, meshEntityCoords);
    if (capturedEnd) position = *capturedEnd;
    if (reversed) position = 1. - position;
  }
  std::sort(positions.begin(), positions.end());
  return positions;
}

CaptureTolerance multiple_crossing_end_tolerance(
    const bool areSharpFeaturesIdentifiedAndCut, const CaptureTolerance & captureTolerance)
{
  constexpr double endTolWithoutCutSharpFeatures = 0.33;
  return areSharpFeaturesIdentifiedAndCut ? captureTolerance : CaptureTolerance::relative(endTolWithoutCutSharpFeatures);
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

std::vector<double> multiple_crossing_positions_to_insert(const std::vector<double> & positionsFromNode0,
    const stk::math::Vector3d & x0,
    const stk::math::Vector3d & x1,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces,
    const CaptureTolerance & closeCrossingTolerance,
    const CaptureTolerance & atEndTolerance,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords)
{
  std::vector<double> positions = multiple_crossing_positions_to_cut(
      positionsFromNode0, x0, x1, closeCrossingTolerance, atEndTolerance, meshEntityCoords);
  std::erase_if(positions,
      [&](const double position)
      {
        return (position == 0. && is_on_every_surface(domainInfo, end0Domains, interfaceSurfaces)) ||
            (position == 1. && is_on_every_surface(domainInfo, end1Domains, interfaceSurfaces));
      });
  return positions;
}

}
