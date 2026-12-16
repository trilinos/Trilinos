// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <array>
#include <memory>
#include <optional>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_AllReduce.hpp>
#include <Akri_AnalyticSurf.hpp>
#include <Akri_AnalyticSurfaceInterfaceGeometry.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh.hpp>
#include <Akri_LevelSetPolicy.hpp>
#include <Akri_MeshBlockSkinSurface.hpp>
#include <Akri_MeshDiagnostics.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_MeshQuality.hpp>
#include <Akri_Phase_Support.hpp>
#include <Akri_QualityMetric.hpp>
#include <Akri_ScopedTestFile.hpp>
#include <Akri_UnitMeshUtils.hpp>
#include <Akri_Unit_MatingFacetedSurfaces.hpp>
#include <Akri_Unit_MultiBlockMesh.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

namespace krino
{

namespace
{

// The halves of the cuboid (or of the rectangle in 2D), with sharp features at 135 degrees.
std::array<std::unique_ptr<MeshFacetedSurface>, 2> mating_halves_with_sharp_features(const bool is2D, const bool matchingMiddle)
{
  auto halves = is2D ?
      mating_halves_of_rectangle(matingRectangleCenter, matingRectangleDimensions, matingRectangleAngle, matchingMiddle) :
      mating_halves_of_cuboid(matingCuboid, matchingMiddle);
  for (auto & half : halves)
    half->set_sharp_feature_angle(135.);
  return halves;
}

MatingDecompositionMeasures decompose_halves_of_cuboid(const Edge_Degeneracy_Handling edgeDegeneracyHandling, const bool matchingMiddleFaces)
{
  const auto halves = mating_halves_with_sharp_features(false, matchingMiddleFaces);
  MatingSurfacesDecomposition decomposition(matingDomain, 0.2, 2, edgeDegeneracyHandling);
  return decomposition.decompose_and_measure({halves[0].get(), halves[1].get()});
}

MatingDecompositionMeasures decompose_halves_of_rectangle(const Edge_Degeneracy_Handling edgeDegeneracyHandling, const bool matchingMiddleSegments)
{
  const auto halves = mating_halves_with_sharp_features(true, matchingMiddleSegments);
  MatingSurfacesDecomposition decomposition(matingSquareDomain, 0.2, 2, edgeDegeneracyHandling, stk::topology::TRIANGLE_3_2D);
  return decomposition.decompose_and_measure({halves[0].get(), halves[1].get()});
}

// The halves of the cuboid as two hexes, block_1 the bottom half and block_2 the top, sharing the middle face.
MultiBlockMesh hex_halves_of_cuboid(const Cuboid & cuboid, const stk::ParallelMachine comm)
{
  std::vector<stk::math::Vector3d> nodeLocs;
  for (unsigned i = 0; i < 4; ++i)
    nodeLocs.push_back(cuboid.vertex_location(i));
  for (unsigned i = 0; i < 4; ++i)
    nodeLocs.push_back(0.5 * (cuboid.vertex_location(i) + cuboid.vertex_location(4 + i)));
  for (unsigned i = 0; i < 4; ++i)
    nodeLocs.push_back(cuboid.vertex_location(4 + i));
  return MultiBlockMesh(stk::topology::HEXAHEDRON_8, nodeLocs, {{1, 2, 3, 4, 5, 6, 7, 8}, {5, 6, 7, 8, 9, 10, 11, 12}}, comm);
}

// The halves of the cuboid as the skins of the two hex blocks of a mesh file, with sharp features at 135
// degrees.
MatingDecompositionMeasures decompose_block_skin_halves_of_cuboid(const Edge_Degeneracy_Handling edgeDegeneracyHandling)
{
  const ScopedTestFile file("MatingHalvesOfRotatedCuboidBlocks.e");
  write_mesh_file_on_processor_0(file.name(),
      [](const stk::ParallelMachine comm) { return hex_halves_of_cuboid(matingCuboid, comm); });
  const auto meshFile = get_block_skin_mesh_file(MPI_COMM_WORLD, file.name());
  MeshBlockSkinSurface bottom(3, meshFile, {"block_1"}, 1);
  MeshBlockSkinSurface top(3, meshFile, {"block_2"}, 1);
  for (auto * half : {&bottom, &top})
    half->set_sharp_feature_angle(135.);
  MatingSurfacesDecomposition decomposition(matingDomain, 0.2, 2, edgeDegeneracyHandling);
  return decomposition.decompose_and_measure({&bottom, &top});
}

// After decomposing the mesh for the halves, whether it would be decomposed again for them unchanged.
bool does_decomposition_of_halves_need_update(const bool is2D, const Edge_Degeneracy_Handling edgeDegeneracyHandling)
{
  const auto halves = mating_halves_with_sharp_features(is2D, true);
  const std::vector<const Surface *> surfaces{halves[0].get(), halves[1].get()};
  MatingSurfacesDecomposition decomposition(is2D ? matingSquareDomain : matingDomain,
      0.2,
      2,
      edgeDegeneracyHandling,
      is2D ? stk::topology::TRIANGLE_3_2D : stk::topology::TETRAHEDRON_4);
  decomposition.decompose_and_measure(surfaces);
  return decomposition.does_decomposition_need_update(surfaces);
}

} // namespace

// Each half of the cuboid with sharp features at 135 degrees, which include the edges of the middle
// face where the halves and the elsewhere phase meet.  Where the halves mate, the crossings of the two
// surfaces are one point on both, so a node snapped there is on both: each half's volume and areas are
// exact, as for the whole cuboid.
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboid_snapping_exactVolumesAndAreas)
{
  expect_halves_of_cuboid(decompose_halves_of_cuboid(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true), 1.e-10);
}

// The same, with the halves read as the skins of two hex blocks of a mesh file (mesh_block_skin), which
// share the middle face.
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboidAsBlockSkinsOfMeshFile_snapping_exactVolumesAndAreas)
{
  expect_halves_of_cuboid(decompose_block_skin_halves_of_cuboid(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE), 1.e-10);
}

TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboidAsBlockSkinsOfMeshFile_cuttingOnly_volumesAndAreasAsForOneSurface)
{
  expect_halves_of_cuboid(decompose_block_skin_halves_of_cuboid(SNAP_TO_NODE), 1.e-5);
}

// The same, with the middle face split along different diagonals by the two halves: the surfaces
// coincide there without matching facets.
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboidWithoutMatchingFacets_snapping_exactVolumesAndAreas)
{
  expect_halves_of_cuboid(decompose_halves_of_cuboid(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, false), 1.e-10);
}

// Only cutting, with the sharp features cut first: as accurate as cutting only each half alone (or the
// rotated cuboid, HeavyRotatedCuboidDecomposition), with no element of a half given the elsewhere phase.
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboid_cuttingOnly_volumesAndAreasAsForOneSurface)
{
  expect_halves_of_cuboid(decompose_halves_of_cuboid(SNAP_TO_NODE, true), 1.e-5);
}

// In 2D, the halves of a rotated rectangle meeting along the middle segment: exact areas and lengths
// with snapping, with matching middle segments and with the top half splitting it in two.
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedRectangle_snapping_exactAreasAndLengths)
{
  expect_halves_of_rectangle(decompose_halves_of_rectangle(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true), 1.e-10);
}

TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedRectangleWithoutMatchingSegments_snapping_exactAreasAndLengths)
{
  expect_halves_of_rectangle(decompose_halves_of_rectangle(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, false), 1.e-10);
}

TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedRectangle_cuttingOnly_areasAndLengthsAsForOneSurface)
{
  expect_halves_of_rectangle(decompose_halves_of_rectangle(SNAP_TO_NODE, true), 1.e-5);
}

// Mating halves that have not moved do not need the mesh decomposed again: a node where the halves
// mate is on both surfaces, though the phase of each half has a sign only for its own surface.
TEST(HeavyMatingFacetedSurfacesDecomposition, unchangedHalvesOfRotatedCuboid_noUpdateNeeded)
{
  EXPECT_FALSE(does_decomposition_of_halves_need_update(false, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE));
  EXPECT_FALSE(does_decomposition_of_halves_need_update(false, SNAP_TO_NODE));
}

TEST(HeavyMatingFacetedSurfacesDecomposition, unchangedHalvesOfRotatedRectangle_noUpdateNeeded)
{
  EXPECT_FALSE(does_decomposition_of_halves_need_update(true, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE));
  EXPECT_FALSE(does_decomposition_of_halves_need_update(true, SNAP_TO_NODE));
}

namespace
{
// The halves of the cuboid with a feature angle, or none.
MatingDecompositionMeasures decompose_halves_of_cuboid_with_feature_angle(
    const std::optional<double> featureAngle, const Edge_Degeneracy_Handling edgeDegeneracyHandling)
{
  const auto halves = mating_halves_of_cuboid(matingCuboid, true);
  if (featureAngle)
    for (auto & half : halves)
      half->set_sharp_feature_angle(*featureAngle);
  MatingSurfacesDecomposition decomposition(matingDomain, 0.2, 2, edgeDegeneracyHandling);
  return decomposition.decompose_and_measure({halves[0].get(), halves[1].get()});
}

void expect_same_measures(const MatingDecompositionMeasures & expected, const MatingDecompositionMeasures & actual)
{
  constexpr double relTol = 1.e-12;
  for (unsigned i = 0; i < 2; ++i)
  {
    EXPECT_NEAR(expected.phaseVolumes[i], actual.phaseVolumes[i], relTol * expected.phaseVolumes[i]) << "half " << i;
    EXPECT_NEAR(expected.phaseInterfaceAreas[i], actual.phaseInterfaceAreas[i], relTol * expected.phaseInterfaceAreas[i])
        << "half " << i;
  }
  EXPECT_NEAR(expected.elsewhereVolume, actual.elsewhereVolume, relTol * expected.elsewhereVolume);
  EXPECT_NEAR(expected.allInterfacesArea, actual.allInterfacesArea, relTol * expected.allInterfacesArea);
  EXPECT_LT(0., actual.worstQuality);
}
} // namespace

// Halves with a feature angle sharper than their edges have no sharp features identified, so none is
// cut, and their multiple crossings are cut as for surfaces without sharp features: they decompose as
// with no feature angle.  With the end tolerance of surfaces with sharp features, the cuts beside the
// uncaptured line where the halves meet the elsewhere phase would cross the halves in turn, each
// closer to the line, until the leaves were flat.
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboidWithFeatureAngleThatFindsNothing_snapping_asWithoutFeatureAngle)
{
  expect_same_measures(
      decompose_halves_of_cuboid_with_feature_angle(std::nullopt, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE),
      decompose_halves_of_cuboid_with_feature_angle(60., SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE));
}

TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfRotatedCuboidWithFeatureAngleThatFindsNothing_cuttingOnly_asWithoutFeatureAngle)
{
  expect_same_measures(decompose_halves_of_cuboid_with_feature_angle(std::nullopt, SNAP_TO_NODE),
      decompose_halves_of_cuboid_with_feature_angle(60., SNAP_TO_NODE));
}

namespace
{
// The halves of an axis-aligned cube of side 0.8 at the origin, split at z = 0: every face, the middle one too, lies on
// a plane of nodes of the BCC mesh of size 0.2 (and the nodes made on one half's faces lie on the other's), as for
// labels made from voxels.
MatingDecompositionMeasures decompose_halves_of_cube_on_node_planes(
    const FacetedSurfaceSignMethod signMethod, const Edge_Degeneracy_Handling edgeDegeneracyHandling)
{
  const Cuboid cube(stk::math::Vector3d::ZERO, stk::math::Vector3d(0.8, 0.8, 0.8));
  const auto halves = mating_halves_of_cuboid(cube, true);
  for (auto & half : halves)
    half->set_sign_method(signMethod);
  MatingSurfacesDecomposition decomposition(matingDomain, 0.2, 2, edgeDegeneracyHandling);
  return decomposition.decompose_and_measure({halves[0].get(), halves[1].get()});
}

void expect_halves_of_cube_on_node_planes(const MatingDecompositionMeasures & measures)
{
  for (unsigned i = 0; i < 2; ++i)
  {
    EXPECT_NEAR(0.256, measures.phaseVolumes[i], 1.e-12 * 8.) << "half " << i;
  }
  EXPECT_NEAR(8. - 0.512, measures.elsewhereVolume, 1.e-12 * 8.);
}
} // namespace

// The halves of a cube with faces on planes of mesh nodes are exact with either sign method: the nodes on a face are
// on the surface, whatever the winding number there (about 0 or 1 on a facet, which adds no solid angle).
TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfCubeOnNodePlanes_pseudoNormal_exactVolumes)
{
  for (auto edgeDegeneracyHandling : {SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, SNAP_TO_NODE})
    expect_halves_of_cube_on_node_planes(
        decompose_halves_of_cube_on_node_planes(FacetedSurfaceSignMethod::PSEUDO_NORMAL, edgeDegeneracyHandling));
}

TEST(HeavyMatingFacetedSurfacesDecomposition, halvesOfCubeOnNodePlanes_windingNumber_exactVolumes)
{
  for (auto edgeDegeneracyHandling : {SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, SNAP_TO_NODE})
    expect_halves_of_cube_on_node_planes(
        decompose_halves_of_cube_on_node_planes(FacetedSurfaceSignMethod::WINDING_NUMBER, edgeDegeneracyHandling));
}

} // namespace krino
