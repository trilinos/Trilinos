// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_MeshFacetedSurface.hpp>

#include <stk_util/parallel/Parallel.hpp>

namespace krino
{

namespace
{

constexpr double thinGapMeshSize = 0.2;
constexpr double thinGapCaptureTolerance = 0.1 * thinGapMeshSize; // cdfem_edge_tolerance 0.1, capture_length_scale h
constexpr double thinGapThickness = 0.08 * thinGapMeshSize;        // below the tolerance
constexpr double thinGapSlabThickness = 0.5;
constexpr double thinGapFootprint = 1.;

// The rotation of the slabs off the lattice, so that the mesh's edges cross the gap obliquely, and its inverse.
stk::math::Vector3d rotated_off_lattice(const stk::math::Vector3d & x)
{
  const double ax = 17. * std::numbers::pi / 180.;
  const double ay = 23. * std::numbers::pi / 180.;
  const stk::math::Vector3d rx(x[0], std::cos(ax) * x[1] - std::sin(ax) * x[2], std::sin(ax) * x[1] + std::cos(ax) * x[2]);
  return stk::math::Vector3d(std::cos(ay) * rx[0] + std::sin(ay) * rx[2], rx[1], -std::sin(ay) * rx[0] + std::cos(ay) * rx[2]);
}

stk::math::Vector3d in_slab_coordinates(const stk::math::Vector3d & x)
{
  const stk::math::Vector3d ex = rotated_off_lattice({1., 0., 0.});
  const stk::math::Vector3d ey = rotated_off_lattice({0., 1., 0.});
  const stk::math::Vector3d ez = rotated_off_lattice({0., 0., 1.});
  return stk::math::Vector3d(Dot(x, ex), Dot(x, ey), Dot(x, ez));
}

// The 8 vertices of the box from lo to hi (before rotation), in the order of its 12 outward triangles below.
void append_rotated_box(const stk::math::Vector3d & lo,
    const stk::math::Vector3d & hi,
    std::vector<stk::math::Vector3d> & vertices,
    std::vector<std::array<unsigned, 3>> & facets)
{
  const unsigned first = vertices.size();
  for (unsigned v = 0; v < 8; ++v)
  {
    const unsigned i = ((v + 1) / 2) % 2; // 0, 1, 1, 0 around the bottom, then the top
    const unsigned j = (v % 4) / 2;
    vertices.push_back(rotated_off_lattice(
        stk::math::Vector3d(i ? hi[0] : lo[0], j ? hi[1] : lo[1], (v < 4) ? lo[2] : hi[2])));
  }
  if (0 != stk::parallel_machine_rank(MPI_COMM_WORLD)) return;
  const std::vector<std::array<unsigned, 3>> boxFacets{{{0, 4, 7}}, {{0, 7, 3}}, {{1, 2, 6}}, {{1, 6, 5}}, {{0, 1, 5}},
      {{0, 5, 4}}, {{2, 3, 7}}, {{2, 7, 6}}, {{0, 3, 2}}, {{0, 2, 1}}, {{4, 5, 6}}, {{4, 6, 7}}};
  for (const auto & facet : boxFacets)
    facets.push_back({{first + facet[0], first + facet[1], first + facet[2]}});
}

// One of the two slabs, as its own faceted surface with sharp features, beside a gap (by default thinGapThickness).
std::unique_ptr<MeshFacetedSurface> slab_beside_thin_gap(const bool isUpper, const double gapThickness = thinGapThickness)
{
  const double w = 0.5 * thinGapFootprint;
  const double g = 0.5 * gapThickness;
  std::vector<stk::math::Vector3d> vertices;
  std::vector<std::array<unsigned, 3>> facets;
  if (isUpper)
    append_rotated_box({-w, -w, g}, {w, w, g + thinGapSlabThickness}, vertices, facets);
  else
    append_rotated_box({-w, -w, -g - thinGapSlabThickness}, {w, w, -g}, vertices, facets);
  auto slab = std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, vertices, facets);
  slab->set_sharp_feature_angle(140.);
  return slab;
}

// Two slabs as one faceted surface with sharp features, rotated off the lattice, with a gap between them (by default
// thinGapThickness, as in the thin-gap study).
std::unique_ptr<MeshFacetedSurface> two_slabs_with_thin_gap(const double gapThickness = thinGapThickness)
{
  const double w = 0.5 * thinGapFootprint;
  const double g = 0.5 * gapThickness;
  std::vector<stk::math::Vector3d> vertices;
  std::vector<std::array<unsigned, 3>> facets;
  append_rotated_box({-w, -w, -g - thinGapSlabThickness}, {w, w, -g}, vertices, facets);
  append_rotated_box({-w, -w, g}, {w, w, g + thinGapSlabThickness}, vertices, facets);
  auto slabs = std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, vertices, facets);
  slabs->set_sharp_feature_angle(140.);
  return slabs;
}

// The void volume, and the worst element, of the decomposition of the two slabs: the void in the inner part of the gap
// (within 0.4 of the middle of the footprint and a mesh size of the gap), and the worst mean ratio of the whole mesh.
// With numNodesTouchingBothSlabs, the nodes where the phases inside the two surfaces touch (two surfaces only).
struct ThinGapMeasures
{
  double voidInGap;
  double worstQuality;
};

// The capture tolerance is 0.1 of the mesh size, or of the edge RMS at the nodes (0.93 of the mesh size inside the BCC
// mesh, with its 6 lattice edges and 8 diagonals at each node).
enum class ThinGapLengthScale { MESH_SIZE, NODAL_EDGE_RMS };

ThinGapMeasures decompose_slabs_with_thin_gap(const std::vector<const Surface *> & surfaces,
    const Edge_Degeneracy_Handling edgeDegeneracyHandling,
    const bool doMergeThinFeatures,
    std::vector<double> * phaseVolumes = nullptr,
    const ThinGapLengthScale lengthScale = ThinGapLengthScale::MESH_SIZE,
    size_t * numNodesTouchingBothSlabs = nullptr)
{
  MatingSurfacesDecomposition decomposition(matingDomain, thinGapMeshSize, surfaces.size(), edgeDegeneracyHandling,
      stk::topology::TETRAHEDRON_4, lengthScale == ThinGapLengthScale::NODAL_EDGE_RMS);
  decomposition.cdfem_support().set_capture_tolerance(CaptureTolerance::relative_to_length_scale(0.1, thinGapMeshSize));
  decomposition.cdfem_support().set_max_edge_snap(0.66);
  decomposition.cdfem_support().set_merge_thin_features(doMergeThinFeatures);
  const MatingDecompositionMeasures measures = decomposition.decompose_and_measure(surfaces);
  if (phaseVolumes) *phaseVolumes = measures.phaseVolumes;
  if (numNodesTouchingBothSlabs)
    *numNodesTouchingBothSlabs = decomposition.num_nodes_touching_phases_of_both_surfaces(0, 1);
  const double voidInGap = decomposition.elsewhere_volume_where(
      [](const stk::math::Vector3d & x)
      {
        const stk::math::Vector3d inSlab = in_slab_coordinates(x);
        return std::abs(inSlab[0]) < 0.4 && std::abs(inSlab[1]) < 0.4 && std::abs(inSlab[2]) < thinGapMeshSize;
      });
  return {voidInGap, measures.worstQuality};
}

ThinGapMeasures decompose_two_slabs_with_thin_gap(const Edge_Degeneracy_Handling edgeDegeneracyHandling,
    const bool doMergeThinFeatures,
    const ThinGapLengthScale lengthScale = ThinGapLengthScale::MESH_SIZE,
    const double gapThickness = thinGapThickness)
{
  const std::unique_ptr<MeshFacetedSurface> slabs = two_slabs_with_thin_gap(gapThickness);
  return decompose_slabs_with_thin_gap({slabs.get()}, edgeDegeneracyHandling, doMergeThinFeatures, nullptr, lengthScale);
}

constexpr double innerGapVolume = 0.8 * 0.8 * thinGapThickness;
constexpr double thinGapVolume = thinGapFootprint * thinGapFootprint * thinGapThickness;

} // namespace

// Snapping without merging thin features, the gap is resolved, partly, by small elements: much of it is void (0.37 of
// its inner part), with slivers (worst mean ratio 0.023).
TEST(ThinGapDecomposition, rotatedSlabsWithGapBelowTheTolerance_snappingWithoutMerging_gapPartlyVoidWithSlivers)
{
  static_assert(thinGapThickness < thinGapCaptureTolerance);
  const ThinGapMeasures measures = decompose_two_slabs_with_thin_gap(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, false);
  EXPECT_LT(0.2 * innerGapVolume, measures.voidInGap);
  EXPECT_GT(0.03, measures.worstQuality);
}

// Snapping and merging thin features, the gap closes (no void in its inner part), and the worst element is far from
// a sliver (0.085).
TEST(ThinGapDecomposition, rotatedSlabsWithGapBelowTheTolerance_snappingAndMerging_gapClosed)
{
  const ThinGapMeasures measures = decompose_two_slabs_with_thin_gap(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true);
  EXPECT_GT(0.01 * innerGapVolume, measures.voidInGap);
  EXPECT_LT(0.06, measures.worstQuality);
}

// With the edge RMS as the capture length scale, the gap (0.08 of the mesh size, below 0.1 of the edge RMS) closes too.
TEST(ThinGapDecomposition, rotatedSlabsWithGapBelowTheTolerance_snappingAndMergingWithNodalEdgeRms_gapClosed)
{
  const ThinGapMeasures measures = decompose_two_slabs_with_thin_gap(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true, ThinGapLengthScale::NODAL_EDGE_RMS);
  EXPECT_GT(0.01 * innerGapVolume, measures.voidInGap);
  EXPECT_LT(0.06, measures.worstQuality);
}

// A gap above the tolerance (0.15 of the mesh size) stays: merging with the edge RMS closes only what is thinner than
// 0.1 of it.
TEST(ThinGapDecomposition, rotatedSlabsWithGapAboveTheTolerance_snappingAndMergingWithNodalEdgeRms_gapStays)
{
  const double gapThickness = 0.15 * thinGapMeshSize;
  const ThinGapMeasures measures = decompose_two_slabs_with_thin_gap(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true, ThinGapLengthScale::NODAL_EDGE_RMS, gapThickness);
  EXPECT_NEAR(0.8 * 0.8 * gapThickness, measures.voidInGap, 0.1 * 0.8 * 0.8 * gapThickness);
}

// Cutting only, without merging, the gap is partly void (0.20 of its inner part); merging, it closes.  (The quality is
// not checked: cutting only leaves elements of quality below 0.01 there.)
TEST(ThinGapDecomposition, rotatedSlabsWithGapBelowTheTolerance_cuttingOnly_gapClosedOnlyMerging)
{
  EXPECT_LT(0.1 * innerGapVolume, decompose_two_slabs_with_thin_gap(SNAP_TO_NODE, false).voidInGap);
  EXPECT_GT(0.01 * innerGapVolume, decompose_two_slabs_with_thin_gap(SNAP_TO_NODE, true).voidInGap);
}

// The slabs as two surfaces (two phases and the void), snapping and merging: the gap closes, the slab of higher
// priority (surface 0, the lower one) keeps its volume, and the other reaches it across the gap.  A node captured
// beside both faces is on both, so the worst element (0.064) is better than without merging (0.059).
TEST(ThinGapDecomposition, rotatedSlabsAsTwoSurfacesWithGapBelowTheTolerance_snappingAndMerging_gapClosedTowardTheSlabWithPriority)
{
  const std::unique_ptr<MeshFacetedSurface> lower = slab_beside_thin_gap(false);
  const std::unique_ptr<MeshFacetedSurface> upper = slab_beside_thin_gap(true);
  std::vector<double> phaseVolumes;
  const ThinGapMeasures measures = decompose_slabs_with_thin_gap(
      {lower.get(), upper.get()}, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true, &phaseVolumes);
  const double slabVolume = thinGapFootprint * thinGapFootprint * thinGapSlabThickness;
  EXPECT_GT(0.02 * innerGapVolume, measures.voidInGap);
  EXPECT_NEAR(slabVolume, phaseVolumes[0], 1.e-3 * slabVolume);
  EXPECT_NEAR(slabVolume + thinGapVolume, phaseVolumes[1], 0.1 * thinGapVolume);
  EXPECT_LT(0.06, measures.worstQuality);
}

// The slabs as two surfaces, cutting only and merging: the faces' crossings are single crossings of two interfaces.  The
// nodes cut for the lower slab's interface are captured beside the upper slab too, before its node signs, and a
// crossing of the upper slab with the lower one nearby goes to the end of its edge that represents the lower one: the
// gap closes.
TEST(ThinGapDecomposition, rotatedSlabsAsTwoSurfacesWithGapBelowTheTolerance_cuttingOnlyAndMerging_gapClosedTowardTheSlabWithPriority)
{
  const std::unique_ptr<MeshFacetedSurface> lower = slab_beside_thin_gap(false);
  const std::unique_ptr<MeshFacetedSurface> upper = slab_beside_thin_gap(true);
  std::vector<double> phaseVolumes;
  const ThinGapMeasures measures =
      decompose_slabs_with_thin_gap({lower.get(), upper.get()}, SNAP_TO_NODE, true, &phaseVolumes);
  EXPECT_GT(0.02 * innerGapVolume, measures.voidInGap);
}

// The slabs as two surfaces, cutting only and merging, with a gap above the tolerance (1.1 times it): the gap stays open,
// the slabs touching at no node, also at its mouth.  There the slabs' edges, sharp features 1.1 tolerances apart, are
// both within the tolerance of some mesh edges, at the same place on each: the point of the farther edge is not put
// there, as it is nearer the other slab, across a gap wider than the tolerance.
TEST(ThinGapDecomposition, rotatedSlabsAsTwoSurfacesWithGapAboveTheTolerance_cuttingOnlyAndMerging_slabsDoNotTouch)
{
  const double gapThickness = 1.1 * thinGapCaptureTolerance;
  const std::unique_ptr<MeshFacetedSurface> lower = slab_beside_thin_gap(false, gapThickness);
  const std::unique_ptr<MeshFacetedSurface> upper = slab_beside_thin_gap(true, gapThickness);
  size_t numNodesTouchingBoth = 0;
  decompose_slabs_with_thin_gap(
      {lower.get(), upper.get()}, SNAP_TO_NODE, true, nullptr, ThinGapLengthScale::MESH_SIZE, &numNodesTouchingBoth);
  EXPECT_EQ(0u, numNodesTouchingBoth);
}

namespace {

// The rotation of the rectangles off the lattice, and its inverse.
stk::math::Vector3d rotated_off_lattice_2d(const stk::math::Vector3d & x)
{
  const double a = 23. * std::numbers::pi / 180.;
  return stk::math::Vector3d(std::cos(a) * x[0] - std::sin(a) * x[1], std::sin(a) * x[0] + std::cos(a) * x[1], 0.);
}

stk::math::Vector3d in_slab_coordinates_2d(const stk::math::Vector3d & x)
{
  const stk::math::Vector3d ex = rotated_off_lattice_2d({1., 0., 0.});
  const stk::math::Vector3d ey = rotated_off_lattice_2d({0., 1., 0.});
  return stk::math::Vector3d(Dot(x, ex), Dot(x, ey), 0.);
}

// The rectangle from lo to hi (before rotation), counterclockwise, as segments of a surface.
void append_rotated_rectangle(const std::array<double, 2> & lo,
    const std::array<double, 2> & hi,
    std::vector<stk::math::Vector3d> & vertices,
    std::vector<std::array<unsigned, 3>> & segments)
{
  const unsigned first = vertices.size();
  for (const auto & [x, y] : {std::array<double, 2>{{lo[0], lo[1]}}, std::array<double, 2>{{hi[0], lo[1]}},
           std::array<double, 2>{{hi[0], hi[1]}}, std::array<double, 2>{{lo[0], hi[1]}}})
    vertices.push_back(rotated_off_lattice_2d(stk::math::Vector3d(x, y, 0.)));
  if (0 != stk::parallel_machine_rank(MPI_COMM_WORLD)) return;
  for (unsigned i = 0; i < 4; ++i)
    segments.push_back({{first + i, first + (i + 1) % 4, 0}});
}

std::unique_ptr<MeshFacetedSurface> rectangles_2d(const std::vector<bool> & whichRectangles, const double gapThickness = thinGapThickness)
{
  const double w = 0.5 * thinGapFootprint;
  const double g = 0.5 * gapThickness;
  std::vector<stk::math::Vector3d> vertices;
  std::vector<std::array<unsigned, 3>> segments;
  if (whichRectangles[0]) append_rotated_rectangle({{-w, -g - thinGapSlabThickness}}, {{w, -g}}, vertices, segments);
  if (whichRectangles[1]) append_rotated_rectangle({{-w, g}}, {{w, g + thinGapSlabThickness}}, vertices, segments);
  auto surface = std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 2, vertices, segments);
  surface->set_sharp_feature_angle(140.);
  return surface;
}

// With numNodesTouchingBothRectangles, the nodes where the phases inside the two surfaces touch (two surfaces only).
ThinGapMeasures decompose_rectangles_with_thin_gap_2d(const std::vector<const Surface *> & surfaces,
    const Edge_Degeneracy_Handling edgeDegeneracyHandling,
    const bool doMergeThinFeatures,
    size_t * numNodesTouchingBothRectangles = nullptr)
{
  MatingSurfacesDecomposition decomposition(
      matingSquareDomain, thinGapMeshSize, surfaces.size(), edgeDegeneracyHandling, stk::topology::TRIANGLE_3_2D);
  decomposition.cdfem_support().set_capture_tolerance(CaptureTolerance::relative_to_length_scale(0.1, thinGapMeshSize));
  decomposition.cdfem_support().set_max_edge_snap(0.66);
  decomposition.cdfem_support().set_merge_thin_features(doMergeThinFeatures);
  const MatingDecompositionMeasures measures = decomposition.decompose_and_measure(surfaces);
  if (numNodesTouchingBothRectangles)
    *numNodesTouchingBothRectangles = decomposition.num_nodes_touching_phases_of_both_surfaces(0, 1);
  const double voidInGap = decomposition.elsewhere_volume_where(
      [](const stk::math::Vector3d & x)
      {
        const stk::math::Vector3d inSlab = in_slab_coordinates_2d(x);
        return std::abs(inSlab[0]) < 0.4 && std::abs(inSlab[1]) < thinGapMeshSize;
      });
  return {voidInGap, measures.worstQuality};
}

constexpr double innerGapArea2d = 0.8 * thinGapThickness;

}

// 2D, the slabs as two rectangles: cutting only, as one surface or two, the gap is partly void without merging and
// closes with it.
TEST(ThinGapDecomposition, rotatedRectanglesWithGapBelowTheTolerance2d_cuttingOnly_gapClosedOnlyMerging)
{
  for (const bool twoSurfaces : {false, true})
  {
    std::vector<std::unique_ptr<MeshFacetedSurface>> owned;
    if (twoSurfaces)
    {
      owned.push_back(rectangles_2d({true, false}));
      owned.push_back(rectangles_2d({false, true}));
    }
    else
      owned.push_back(rectangles_2d({true, true}));
    std::vector<const Surface *> surfaces;
    for (auto & surface : owned)
      surfaces.push_back(surface.get());
    EXPECT_LT(0.1 * innerGapArea2d, decompose_rectangles_with_thin_gap_2d(surfaces, SNAP_TO_NODE, false).voidInGap)
        << (twoSurfaces ? "two surfaces" : "one surface");
    EXPECT_GT(0.01 * innerGapArea2d, decompose_rectangles_with_thin_gap_2d(surfaces, SNAP_TO_NODE, true).voidInGap)
        << (twoSurfaces ? "two surfaces" : "one surface");
  }
}

// 2D, the slabs as one surface, snapping: without merging, a quarter of the gap is void; merging, it closes, and the
// worst element is better (0.38 for 0.19).
TEST(ThinGapDecomposition, rotatedRectanglesAsOneSurfaceWithGapBelowTheTolerance2d_snappingAndMerging_gapClosed)
{
  const auto rectangles = rectangles_2d({true, true});
  const ThinGapMeasures withoutMerging =
      decompose_rectangles_with_thin_gap_2d({rectangles.get()}, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, false);
  const ThinGapMeasures merging =
      decompose_rectangles_with_thin_gap_2d({rectangles.get()}, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true);
  EXPECT_LT(0.1 * innerGapArea2d, withoutMerging.voidInGap);
  EXPECT_GT(0.01 * innerGapArea2d, merging.voidInGap);
  EXPECT_LT(withoutMerging.worstQuality, merging.worstQuality);
}

// 2D, the slabs as two rectangles of two surfaces, cutting only and merging: a gap above the tolerance (1.1, 1.5 and 1.9
// times it) stays open, the rectangles touching at no node.  A node in the gap within the tolerance of both is on the
// nearer only, so that a gap closes by its width, not by whether a node is in it.
TEST(ThinGapDecomposition, rotatedRectanglesAsTwoSurfacesWithGapAboveTheTolerance2d_cuttingOnlyAndMerging_rectanglesDoNotTouch)
{
  for (const double gapInTolerances : {1.1, 1.5, 1.9})
  {
    const double gapThickness = gapInTolerances * thinGapCaptureTolerance;
    const auto lower = rectangles_2d({true, false}, gapThickness);
    const auto upper = rectangles_2d({false, true}, gapThickness);
    size_t numNodesTouchingBoth = 0;
    decompose_rectangles_with_thin_gap_2d({lower.get(), upper.get()}, SNAP_TO_NODE, true, &numNodesTouchingBoth);
    EXPECT_EQ(0u, numNodesTouchingBoth) << "gap of " << gapInTolerances << " tolerances";
  }
}

// 2D, two rectangles of two surfaces, cutting only: after decomposing, the unchanged surfaces need no new decomposition,
// merging or not, with gaps below and above the tolerance (0.8, 1.1 and 1.5 times it).  The check decides the crossings
// at the edges' ends as the cutting does (end_capturing_single_edge_crossing): with merging, not across a gap wider than
// the tolerance.
TEST(ThinGapDecomposition, rotatedRectanglesAsTwoSurfacesWithGapsNearTheTolerance2d_cuttingOnly_unchangedSurfacesNeedNoNewDecomposition)
{
  for (const bool doMergeThinFeatures : {false, true})
  {
    for (const double gapInTolerances : {0.8, 1.1, 1.5})
    {
      const auto lower = rectangles_2d({true, false}, gapInTolerances * thinGapCaptureTolerance);
      const auto upper = rectangles_2d({false, true}, gapInTolerances * thinGapCaptureTolerance);
      const std::vector<const Surface *> surfaces{lower.get(), upper.get()};
      MatingSurfacesDecomposition decomposition(matingSquareDomain, thinGapMeshSize, 2, SNAP_TO_NODE, stk::topology::TRIANGLE_3_2D);
      decomposition.cdfem_support().set_capture_tolerance(CaptureTolerance::relative_to_length_scale(0.1, thinGapMeshSize));
      decomposition.cdfem_support().set_max_edge_snap(0.66);
      decomposition.cdfem_support().set_merge_thin_features(doMergeThinFeatures);
      decomposition.decompose_and_measure(surfaces);
      EXPECT_FALSE(decomposition.does_decomposition_need_update(surfaces))
          << (doMergeThinFeatures ? "merging" : "not merging") << ", gap of " << gapInTolerances << " tolerances";
    }
  }
}

}
