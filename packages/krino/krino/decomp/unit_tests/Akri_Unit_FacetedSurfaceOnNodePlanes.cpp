// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <memory>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_Unit_MatingFacetedSurfaces.hpp>

namespace krino
{

namespace
{

// A box whose faces are planes of nodes of the flat-walled BCC mesh of matingDomain with a mesh size of 0.2
// (its corners are nodes too), moved out by offset, as faceted surface.  The mesh's coordinates and these
// decimals differ by roundoff of either sign, so the nodes on the faces are on the surface only to roundoff.
const stk::math::Vector3d boxOnNodePlanesMin(-0.6, -0.4, -0.2);
const stk::math::Vector3d boxOnNodePlanesMax(0.4, 0.6, 0.4);

std::unique_ptr<MeshFacetedSurface> faceted_box_on_node_planes(const double offset)
{
  const stk::math::Vector3d lo = boxOnNodePlanesMin - stk::math::Vector3d(offset, offset, offset);
  const stk::math::Vector3d hi = boxOnNodePlanesMax + stk::math::Vector3d(offset, offset, offset);
  const std::vector<stk::math::Vector3d> vertices{{lo[0], lo[1], lo[2]},
      {hi[0], lo[1], lo[2]},
      {hi[0], hi[1], lo[2]},
      {lo[0], hi[1], lo[2]},
      {lo[0], lo[1], hi[2]},
      {hi[0], lo[1], hi[2]},
      {hi[0], hi[1], hi[2]},
      {lo[0], hi[1], hi[2]}};
  const bool ownsFacets = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  return std::make_unique<MeshFacetedSurface>(
      MPI_COMM_WORLD, 3, vertices, ownsFacets ? mating_box_facets() : std::vector<std::array<unsigned, 3>>{});
}

void expect_box_on_node_planes(const Edge_Degeneracy_Handling edgeDegeneracyHandling)
{
  const stk::math::Vector3d d = boxOnNodePlanesMax - boxOnNodePlanesMin;
  const double boxVolume = d[0] * d[1] * d[2];
  const double boxArea = 2. * (d[0] * d[1] + d[0] * d[2] + d[1] * d[2]);
  const double domainVolume = 8.;
  constexpr double relTol = 1.e-6;
  for (const double offset : {0., 1.e-12, -1.e-12, 1.e-9, -1.e-9})
  {
    const std::unique_ptr<MeshFacetedSurface> box = faceted_box_on_node_planes(offset);
    MatingSurfacesDecomposition decomposition(matingDomain, 0.2, 1, edgeDegeneracyHandling);
    const MatingDecompositionMeasures measures = decomposition.decompose_and_measure({box.get()});
    EXPECT_NEAR(boxVolume, measures.phaseVolumes[0], relTol * boxVolume) << "offset " << offset;
    EXPECT_NEAR(boxArea, measures.phaseInterfaceAreas[0], relTol * boxArea) << "offset " << offset;
    EXPECT_NEAR(domainVolume - boxVolume, measures.elsewhereVolume, relTol * domainVolume) << "offset " << offset;
    EXPECT_NEAR(boxArea, measures.allInterfacesArea, relTol * boxArea) << "offset " << offset;
    EXPECT_LT(0., measures.worstQuality) << "offset " << offset;
  }
}

} // namespace

// A node the faceted surface puts on it (distance 0, within roundoff of a facet) is on its positive side for
// the node signs, and every edge from it to a node on the negative side crosses the surface, though that
// other node can be just beyond an edge length from the facets, so the node signs filled from the crossings
// are consistent: neither side fills the other.
TEST(HeavyFacetedSurfaceOnNodePlanes, boxWithFacesOnNodePlanes_cuttingOnly_exactVolumeAndArea)
{
  expect_box_on_node_planes(SNAP_TO_NODE);
}

TEST(HeavyFacetedSurfaceOnNodePlanes, boxWithFacesOnNodePlanes_snapping_exactVolumeAndArea)
{
  expect_box_on_node_planes(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
}

} // namespace krino
