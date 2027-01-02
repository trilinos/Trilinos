// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_AnalyticSurf.hpp>
#include <Akri_BoundingBox.hpp>
#include <Akri_MeshFacetedSurface.hpp>

#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <array>
#include <vector>

namespace krino
{

namespace
{

// The facets with index i such that i % numProcs == rank, so every facet is owned by one processor.
std::vector<std::array<unsigned, 3>>
facets_owned_by_this_processor(const std::vector<std::array<unsigned, 3>> & allFacets)
{
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<std::array<unsigned, 3>> myFacets;
  for (size_t i = 0; i < allFacets.size(); ++i)
    if (int(i % numProcs) == me) myFacets.push_back(allFacets[i]);
  return myFacets;
}

// The 12 triangles of the box with these 8 vertices, ordered as Cuboid::vertex_location orders
// them (the bottom 4 counterclockwise, then the top 4).
std::vector<std::array<unsigned, 3>> box_facets()
{
  std::vector<std::array<unsigned, 3>> facets{{{0, 2, 1}}, {{0, 3, 2}}, {{4, 5, 6}}, {{4, 6, 7}}};
  for (unsigned i = 0; i < 4; ++i)
  {
    const unsigned j = (i + 1) % 4;
    facets.push_back({{i, j, 4 + j}});
    facets.push_back({{i, 4 + j, 4 + i}});
  }
  return facets;
}

// The tets of a lattice of n^3 cells over the box, each cell cut into 6 tets around its diagonal.
// The lattice is offset by irrational fractions so that no tet edge or face is on the cuboid's
// edges or corners.
std::vector<std::array<stk::math::Vector3d, 4>>
lattice_tets(const BoundingBox & box, const unsigned n)
{
  const stk::math::Vector3d lo(box.get_min()[0], box.get_min()[1], box.get_min()[2]);
  const stk::math::Vector3d hi(box.get_max()[0], box.get_max()[1], box.get_max()[2]);
  auto lattice_point = [&](const unsigned i, const unsigned j, const unsigned k)
  {
    // Within the box: the offsets are less than the 0.1 cells it is shrunk by.
    const double cells = n + 0.1;
    return stk::math::Vector3d(lo[0] + (i + 0.0381966) * (hi[0] - lo[0]) / cells,
        lo[1] + (j + 0.0236068) * (hi[1] - lo[1]) / cells,
        lo[2] + (k + 0.0618034) * (hi[2] - lo[2]) / cells);
  };
  std::vector<std::array<stk::math::Vector3d, 4>> tets;
  for (unsigned i = 0; i < n; ++i)
    for (unsigned j = 0; j < n; ++j)
      for (unsigned k = 0; k < n; ++k)
      {
        auto v = [&](const unsigned a, const unsigned b, const unsigned c)
        { return lattice_point(i + a, j + b, k + c); };
        tets.push_back({{v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(1, 1, 1)}});
        tets.push_back({{v(0, 0, 0), v(1, 0, 0), v(1, 0, 1), v(1, 1, 1)}});
        tets.push_back({{v(0, 0, 0), v(0, 1, 0), v(1, 1, 0), v(1, 1, 1)}});
        tets.push_back({{v(0, 0, 0), v(0, 1, 0), v(0, 1, 1), v(1, 1, 1)}});
        tets.push_back({{v(0, 0, 0), v(0, 0, 1), v(1, 0, 1), v(1, 1, 1)}});
        tets.push_back({{v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(1, 1, 1)}});
      }
  return tets;
}

std::string to_string(const std::vector<stk::math::Vector3d> & points)
{
  std::ostringstream os;
  for (auto & point : points)
    os << " (" << point[0] << ", " << point[1] << ", " << point[2] << ")";
  return os.str();
}

template <size_t N>
void expect_same_parametric_coordinates(const std::vector<stk::math::Vector3d> & expected,
    const std::vector<stk::math::Vector3d> & actual,
    const std::array<stk::math::Vector3d, N> & simplex)
{
  // Each expected point matches a different actual one (in any order: points can differ in the last
  // bits, so sorting them is not reliable).
  bool isSame = expected.size() == actual.size();
  std::vector<bool> isMatched(actual.size(), false);
  for (size_t i = 0; isSame && i < expected.size(); ++i)
  {
    isSame = false;
    for (size_t j = 0; !isSame && j < actual.size(); ++j)
      if (!isMatched[j] && (expected[i] - actual[j]).length() < 1.e-12)
        isSame = isMatched[j] = true;
  }
  EXPECT_TRUE(isSame) << "expected" << to_string(expected) << ", actual" << to_string(actual)
                      << ", for the simplex"
                      << to_string(
                             std::vector<stk::math::Vector3d>(simplex.begin(), simplex.end()));
}

size_t sum_over_processors(const size_t local)
{
  size_t global = 0;
  stk::all_reduce_sum(MPI_COMM_WORLD, &local, &global, 1);
  return global;
}

// For each lattice tet in queryBox, the facet box gives the same corners in the tet and feature
// edges crossing its faces as the analytic cuboid.  Returns the numbers of intersections found.
std::array<size_t, 2> expect_same_intersections_as_cuboid(const Cuboid & cuboid,
    const MeshFacetedSurface & surface,
    const std::vector<std::array<stk::math::Vector3d, 4>> & tets,
    const BoundingBox & queryBox)
{
  std::array<size_t, 2> numIntersections{{0, 0}};
  std::vector<stk::math::Vector3d> expected, actual;
  for (auto & tet : tets)
  {
    if (!std::all_of(tet.begin(),
            tet.end(),
            [&](const stk::math::Vector3d & x) { return queryBox.contains(x); }))
      continue;
    cuboid.fill_tetrahedon_intersection_parametric_coordinates(tet, expected);
    surface.fill_tetrahedon_intersection_parametric_coordinates(tet, actual);
    expect_same_parametric_coordinates(expected, actual, tet);
    numIntersections[1] += actual.size();
    for (const std::array<unsigned, 3> & face : {std::array<unsigned, 3>{{0, 1, 3}},
             std::array<unsigned, 3>{{1, 2, 3}},
             std::array<unsigned, 3>{{0, 3, 2}},
             std::array<unsigned, 3>{{0, 2, 1}}})
    {
      const std::array<stk::math::Vector3d, 3> tri{{tet[face[0]], tet[face[1]], tet[face[2]]}};
      cuboid.fill_triangle_intersection_parametric_coordinates(tri, expected);
      surface.fill_triangle_intersection_parametric_coordinates(tri, actual);
      expect_same_parametric_coordinates(expected, actual, tri);
      numIntersections[0] += actual.size();
    }
  }
  return numIntersections;
}

const BoundingBox latticeBox(stk::math::Vector3d(-1., -1., -1.), stk::math::Vector3d(1., 1., 1.));
const Cuboid cuboid(stk::math::Vector3d(0.1, -0.05, 0.2), stk::math::Vector3d(1.1, 0.9, 1.3));

MeshFacetedSurface build_facet_box_split_across_processors()
{
  std::vector<stk::math::Vector3d> vertices;
  for (unsigned i = 0; i < 8; ++i)
    vertices.push_back(cuboid.vertex_location(i));
  return MeshFacetedSurface(MPI_COMM_WORLD, 3, vertices, facets_owned_by_this_processor(box_facets()));
}

} // namespace

// A connected box of facets, split across processors, with a feature angle less than its right
// angles: its feature edges cross the faces of a lattice of tets, and its corners are in the tets,
// exactly where those of the same analytic cuboid are.
TEST(MeshFacetedSurfaceSharpFeatures, facetBoxSplitAcrossProcessors_sameIntersectionsAsCuboid)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.set_sharp_feature_angle(135.);
  EXPECT_TRUE(surface.has_edges());
  EXPECT_TRUE(surface.has_corners());
  surface.prepare_to_compute(0., latticeBox, 0.);

  const auto [numFaceIntersections, numTetIntersections] =
      expect_same_intersections_as_cuboid(cuboid, surface, lattice_tets(latticeBox, 4), latticeBox);
  EXPECT_LT(0u, numFaceIntersections);
  EXPECT_EQ(8u, numTetIntersections); // each corner is in one tet
}

// Each processor queries a slab of the lattice: it is given the features near its slab, including
// those found on other processors, and finds the same intersections as the cuboid there.
TEST(MeshFacetedSurfaceSharpFeatures,
    facetBoxQueriedInSlabs_sameIntersectionsAsCuboidWithFeaturesFromOtherProcessors)
{
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  const double slabWidth = 2. / numProcs;
  const BoundingBox slab(stk::math::Vector3d(-1. + me * slabWidth, -1., -1.),
      stk::math::Vector3d(-1. + (me + 1) * slabWidth, 1., 1.));

  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., slab, 0.);

  const auto [numFaceIntersections, numTetIntersections] =
      expect_same_intersections_as_cuboid(cuboid, surface, lattice_tets(latticeBox, 4), slab);
  EXPECT_LT(0u, sum_over_processors(numFaceIntersections));
  EXPECT_LT(0u, sum_over_processors(numTetIntersections));
}

// Every edge of a lattice of tets, either way round, crosses the facet box where it crosses the
// analytic cuboid, including twice where it clips a feature edge or corner.
TEST(MeshFacetedSurfaceSharpFeatures, facetBoxSplitAcrossProcessors_sameSegmentCrossingsAsCuboid)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.prepare_to_compute(0., latticeBox, 0.);

  const double edgeCrossingTol = 1.e-10;
  std::vector<double> expected, actual;
  size_t numCrossings = 0, numSegmentsCrossedTwice = 0;
  for (auto & tet : lattice_tets(latticeBox, 4))
    for (unsigned i = 0; i < 4; ++i)
      for (unsigned j = 0; j < 4; ++j)
      {
        if (i == j) continue;
        cuboid.fill_segment_crossings(tet[i], tet[j], edgeCrossingTol, expected);
        surface.fill_segment_crossings(tet[i], tet[j], edgeCrossingTol, actual);
        ASSERT_EQ(expected.size(), actual.size()) << tet[i] << " to " << tet[j];
        for (size_t k = 0; k < expected.size(); ++k)
        {
          EXPECT_NEAR(expected[k], actual[k], 1.e-12) << tet[i] << " to " << tet[j];
        }
        numCrossings += actual.size();
        if (actual.size() == 2) ++numSegmentsCrossedTwice;
      }
  EXPECT_LT(0u, numCrossings);
  EXPECT_LT(0u, numSegmentsCrossedTwice);
}

// A segment through the diagonal of a face, where the two triangles of the face meet, crosses the
// surface once.
TEST(MeshFacetedSurfaceSharpFeatures, facetBoxSegmentThroughFaceDiagonal_oneCrossing)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.prepare_to_compute(0., latticeBox, 0.);

  const stk::math::Vector3d diagonalMidpoint =
      0.5 * (cuboid.vertex_location(0) + cuboid.vertex_location(2));
  const stk::math::Vector3d pt0 = diagonalMidpoint - stk::math::Vector3d(0., 0., 0.1);
  const stk::math::Vector3d pt1 = diagonalMidpoint + stk::math::Vector3d(0., 0., 0.3);
  std::vector<double> crossings;
  surface.fill_segment_crossings(pt0, pt1, 1.e-10, crossings);
  ASSERT_EQ(1u, crossings.size());
  EXPECT_NEAR(0.25, crossings[0], 1.e-12);
}

TEST(MeshFacetedSurfaceSharpFeatures, withoutFeatureAngle_noSharpFeatures)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  EXPECT_FALSE(surface.has_edges());
  EXPECT_FALSE(surface.has_corners());
  surface.prepare_to_compute(0., latticeBox, 0.);
  std::vector<stk::math::Vector3d> intParamCoords{stk::math::Vector3d::ZERO};
  surface.fill_tetrahedon_intersection_parametric_coordinates(
      {{cuboid.vertex_location(0) - stk::math::Vector3d(0.1, 0.1, 0.1),
          {1., 0., 0.},
          {0., 1., 0.},
          {0., 0., 1.}}},
      intParamCoords);
  EXPECT_TRUE(intParamCoords.empty());
}

// A square plate's sides cross a triangle only if its open boundary edges are features, with or without a feature
// angle.
TEST(MeshFacetedSurfaceSharpFeatures, openPlate_boundaryEdgesCrossTrianglesOnlyIfFeatures)
{
  const std::vector<stk::math::Vector3d> vertices{
      {0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}};
  const std::vector<std::array<unsigned, 3>> facets{{{0, 1, 2}}, {{0, 2, 3}}};
  const std::array<stk::math::Vector3d, 3> triCrossingSide{
      {{0.5, -0.5, -0.5}, {0.5, 0.5, -0.5}, {0.5, 0., 0.5}}};
  const BoundingBox box(stk::math::Vector3d(-1., -1., -1.), stk::math::Vector3d(2., 2., 1.));
  for (const bool hasFeatureAngle : {false, true})
  {
    for (const bool areOpenBoundaryEdgesFeatures : {false, true})
    {
      MeshFacetedSurface surface(MPI_COMM_WORLD, 3, vertices, facets_owned_by_this_processor(facets));
      if (hasFeatureAngle) surface.set_sharp_feature_angle(135.);
      if (areOpenBoundaryEdgesFeatures) surface.set_open_boundary_edges_are_sharp_features();
      surface.prepare_to_compute(0., box, 0.);
      std::vector<stk::math::Vector3d> intParamCoords;
      surface.fill_triangle_intersection_parametric_coordinates(triCrossingSide, intParamCoords);
      EXPECT_EQ(areOpenBoundaryEdgesFeatures ? 1u : 0u, intParamCoords.size())
          << "with feature angle " << hasFeatureAngle << ", open edges " << areOpenBoundaryEdgesFeatures;
    }
  }
}

// Only sharp features found at the feature angle are identified (has_identified_sharp_features, which chooses how
// finely multiple crossings are cut): a flat plate's open boundary edges are features but not identified ones, even
// with a feature angle; the edges of a box at a feature angle are, also with open boundary edges as features.
TEST(MeshFacetedSurfaceSharpFeatures, identifiedSharpFeatures_onlyThoseFoundAtTheFeatureAngle)
{
  const std::vector<stk::math::Vector3d> vertices{
      {0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}};
  const std::vector<std::array<unsigned, 3>> facets{{{0, 1, 2}}, {{0, 2, 3}}};
  const BoundingBox box(stk::math::Vector3d(-1., -1., -1.), stk::math::Vector3d(2., 2., 1.));
  for (const bool hasFeatureAngle : {false, true})
  {
    for (const bool areOpenBoundaryEdgesFeatures : {false, true})
    {
      MeshFacetedSurface plate(MPI_COMM_WORLD, 3, vertices, facets_owned_by_this_processor(facets));
      if (hasFeatureAngle) plate.set_sharp_feature_angle(135.);
      if (areOpenBoundaryEdgesFeatures) plate.set_open_boundary_edges_are_sharp_features();
      plate.prepare_to_compute(0., box, 0.);
      EXPECT_FALSE(plate.has_identified_sharp_features())
          << "with feature angle " << hasFeatureAngle << ", open edges " << areOpenBoundaryEdgesFeatures;

      MeshFacetedSurface facetBox = build_facet_box_split_across_processors();
      if (hasFeatureAngle) facetBox.set_sharp_feature_angle(135.);
      if (areOpenBoundaryEdgesFeatures) facetBox.set_open_boundary_edges_are_sharp_features();
      facetBox.prepare_to_compute(0., latticeBox, 0.);
      EXPECT_EQ(hasFeatureAngle, facetBox.has_identified_sharp_features())
          << "with feature angle " << hasFeatureAngle << ", open edges " << areOpenBoundaryEdgesFeatures;
    }
  }
}

// In 2D the corners of a square loop of segments are in the triangles that contain them, and it
// has no feature edges.
TEST(MeshFacetedSurfaceSharpFeatures, squareLoop2d_cornersInTriangles)
{
  const std::vector<stk::math::Vector3d> vertices{
      {0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}};
  const std::vector<std::array<unsigned, 3>> segments{
      {{0, 1, 0}}, {{1, 2, 0}}, {{2, 3, 0}}, {{3, 0, 0}}};
  MeshFacetedSurface surface(MPI_COMM_WORLD, 2, vertices, facets_owned_by_this_processor(segments));
  surface.set_sharp_feature_angle(135.);
  EXPECT_FALSE(surface.has_edges());
  EXPECT_TRUE(surface.has_corners());
  surface.prepare_to_compute(
      0., BoundingBox(stk::math::Vector3d(-1., -1., 0.), stk::math::Vector3d(2., 2., 0.)), 0.);

  std::vector<stk::math::Vector3d> intParamCoords;
  surface.fill_triangle_intersection_parametric_coordinates(
      {{{0.5, 0.5, 0.}, {1.5, 0.5, 0.}, {0.5, 1.5, 0.}}}, intParamCoords);
  ASSERT_EQ(1u, intParamCoords.size()); // the corner (1,1)
  EXPECT_NEAR(0., (stk::math::Vector3d(0.5, 0.5, 0.) - intParamCoords[0]).length(), 1.e-12);
  surface.fill_triangle_intersection_parametric_coordinates(
      {{{0.2, 0.2, 0.}, {0.8, 0.2, 0.}, {0.2, 0.8, 0.}}}, intParamCoords);
  EXPECT_TRUE(intParamCoords.empty());
}

TEST(MeshFacetedSurfaceSharpFeatures, unconnectedSurface_settingFeatureAngleThrows)
{
  MeshFacetedSurface surface(MPI_COMM_WORLD, 3, std::vector<stk::math::Vector3d>{});
  EXPECT_ANY_THROW(surface.set_sharp_feature_angle(135.));
}

} // namespace krino

namespace krino
{

namespace
{

// The side of the box a facet of it is on (its outward normal, as -1, 0 or 1 per axis), from its vertices.
std::array<int, 3> side_of_box_facet(const FacetMesh & mesh, const unsigned facet)
{
  const auto vertices = mesh.facet_vertices(facet);
  const stk::math::Vector3d & x0 = mesh.vertex_coordinates(vertices[0]);
  const stk::math::Vector3d normal = Cross(mesh.vertex_coordinates(vertices[1]) - x0, mesh.vertex_coordinates(vertices[2]) - x0);
  std::array<int, 3> side{{0, 0, 0}};
  for (int d = 0; d < 3; ++d)
    if (std::abs(normal[d]) > 0.5 * normal.length()) side[d] = (normal[d] > 0.) ? 1 : -1;
  return side;
}

// The patch of each side of the box, from the local facets (owned and ghosted) of every processor: one patch per
// side, the same wherever the side's facets are.
std::map<std::array<int, 3>, std::set<int>> patches_of_box_sides(const MeshFacetedSurface & surface)
{
  const FacetMesh & mesh = surface.facet_mesh();
  struct SidePatch
  {
    std::array<int, 3> side;
    int patch;
  };
  std::vector<SidePatch> local;
  for (unsigned facet = 0; facet < mesh.num_facets(); ++facet)
    local.push_back({side_of_box_facet(mesh, facet), mesh.facet_patch(facet)});
  std::vector<SidePatch> global;
  stk::parallel_vector_concat(MPI_COMM_WORLD, local, global);
  std::map<std::array<int, 3>, std::set<int>> patchesOfSide;
  for (auto & entry : global)
    patchesOfSide[entry.side].insert(entry.patch);
  return patchesOfSide;
}

} // namespace

// The box's domains are built when it is prepared: its local facets, owned and ghosted, have the patch of their side,
// the same on every processor, and its local feature edges and corners have their curves and corners.
TEST(MeshFacetedSurfaceDomains, facetBoxSplitAcrossProcessors_localFacetsAndFeaturesHaveTheirDomains)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., latticeBox, 0.);
  ASSERT_NE(nullptr, surface.domains());
  const FacetMeshDomains & domains = *surface.domains();
  ASSERT_EQ(6u, domains.num_patches());
  ASSERT_EQ(12u, domains.num_curves());
  ASSERT_EQ(8u, domains.num_corners());

  const auto patchesOfSide = patches_of_box_sides(surface);
  ASSERT_EQ(6u, patchesOfSide.size());
  std::set<int> sidePatches;
  for (auto & [side, patches] : patchesOfSide)
  {
    ASSERT_EQ(1u, patches.size());
    EXPECT_LE(0, *patches.begin());
    sidePatches.insert(*patches.begin());
  }
  EXPECT_EQ(6u, sidePatches.size());

  for (auto & edge : surface.local_sharp_features().edges)
  {
    EXPECT_EQ(1, domains.domains.at(edge.domain).dimension);
    const auto lowest = std::min(edge.coords[0], edge.coords[1],
        [](const stk::math::Vector3d & a, const stk::math::Vector3d & b)
        { return std::array<double, 3>{{a[0], a[1], a[2]}} < std::array<double, 3>{{b[0], b[1], b[2]}}; });
    // The lowest vertex of the curve (an edge of the box, one feature edge here) is the lowest of the edge.
    EXPECT_EQ((FacetMeshDomains::PriorityKey{{lowest[0], lowest[1], lowest[2]}}), domains.domains.at(edge.domain).priorityKey);
  }
  for (auto & corner : surface.local_sharp_features().corners)
  {
    EXPECT_EQ(0, domains.domains.at(corner.domain).dimension);
    EXPECT_EQ((FacetMeshDomains::PriorityKey{{corner.coords[0], corner.coords[1], corner.coords[2]}}),
        domains.domains.at(corner.domain).priorityKey);
  }
}

TEST(MeshFacetedSurfaceDomains, facetBoxWithoutFeatureAngle_onePatch)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.prepare_to_compute(0., latticeBox, 0.);
  ASSERT_NE(nullptr, surface.domains());
  EXPECT_EQ(1u, surface.domains()->num_patches());
  EXPECT_EQ(0u, surface.domains()->num_curves());
  for (auto & [side, patches] : patches_of_box_sides(surface))
    EXPECT_EQ((std::set<int>{0}), patches) << "side " << side[0] << " " << side[1] << " " << side[2];
}

// Setting the feature angle finds the sharp features again at the next preparation, and the domains with them.
TEST(MeshFacetedSurfaceDomains, facetBoxGivenAFeatureAngleAfterPreparing_domainsBuiltAgain)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.prepare_to_compute(0., latticeBox, 0.);
  ASSERT_NE(nullptr, surface.domains());
  EXPECT_EQ(1u, surface.domains()->num_patches());

  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., latticeBox, 0.);
  ASSERT_NE(nullptr, surface.domains());
  EXPECT_EQ(6u, surface.domains()->num_patches());
  EXPECT_EQ(12u, surface.domains()->num_curves());
  EXPECT_EQ(8u, surface.domains()->num_corners());
  EXPECT_EQ(6u, patches_of_box_sides(surface).size());
}

TEST(MeshFacetedSurfaceDomains, squareLoop2d_fourPatchesAndTheCornersHaveTheirDomains)
{
  const std::vector<stk::math::Vector3d> vertices{{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}};
  const std::vector<std::array<unsigned, 3>> segments{{{0, 1, 0}}, {{1, 2, 0}}, {{2, 3, 0}}, {{3, 0, 0}}};
  MeshFacetedSurface surface(MPI_COMM_WORLD, 2, vertices, facets_owned_by_this_processor(segments));
  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., BoundingBox(stk::math::Vector3d(-1., -1., 0.), stk::math::Vector3d(2., 2., 0.)), 0.);
  ASSERT_NE(nullptr, surface.domains());
  const FacetMeshDomains & domains = *surface.domains();
  EXPECT_EQ(4u, domains.num_patches());
  EXPECT_EQ(0u, domains.num_curves());
  ASSERT_EQ(4u, domains.num_corners());

  const FacetMesh & mesh = surface.facet_mesh();
  std::set<int> patches;
  for (unsigned facet = 0; facet < mesh.num_facets(); ++facet)
    patches.insert(mesh.facet_patch(facet));
  EXPECT_EQ(mesh.num_facets(), patches.size()); // each segment is a side, its own patch
  EXPECT_EQ(0u, patches.count(-1));
  for (auto & corner : surface.local_sharp_features().corners)
  {
    EXPECT_EQ(0, domains.domains.at(corner.domain).dimension);
    EXPECT_EQ((FacetMeshDomains::PriorityKey{{corner.coords[0], corner.coords[1], corner.coords[2]}}),
        domains.domains.at(corner.domain).priorityKey);
  }
}

TEST(MeshFacetedSurfaceDomains, unconnectedSurface_noDomains)
{
  const bool isProc0 = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<stk::math::Vector3d> soup;
  if (isProc0) soup = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  MeshFacetedSurface surface(MPI_COMM_WORLD, 3, soup);
  surface.prepare_to_compute(0., latticeBox, 0.);
  EXPECT_EQ(nullptr, surface.domains());
}

namespace
{

// The cuboid's highest coordinates, from its vertices (in double precision, unlike a BoundingBox).
stk::math::Vector3d cuboid_highest_coordinates()
{
  stk::math::Vector3d hi = cuboid.vertex_location(0);
  for (unsigned i = 1; i < 8; ++i)
    for (int d = 0; d < 3; ++d)
      hi[d] = std::max(hi[d], cuboid.vertex_location(i)[d]);
  return hi;
}

// The patch of a side of the box, as on every processor.
int patch_of_box_side(const MeshFacetedSurface & surface, const std::array<int, 3> & side)
{
  const std::set<int> patches = patches_of_box_sides(surface).at(side);
  EXPECT_EQ(1u, patches.size());
  return *patches.begin();
}

const auto anyDomain = [](const int) { return true; };

} // namespace

// Above the middle of the top, the top's patch is closest, along its normal; without it, nothing else is that near.
TEST(MeshFacetedSurfaceDomains, facetBoxClosestPointOnDomains_aboveTheTop)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., latticeBox, 0.);
  const double top = cuboid_highest_coordinates()[2];
  const stk::math::Vector3d x(0.1, -0.05, top + 0.05);
  const int topPatch = patch_of_box_side(surface, {{0, 0, 1}});

  const auto closest = surface.closest_point_on_domains(x, 0.2, anyDomain);
  ASSERT_TRUE(closest.has_value());
  EXPECT_EQ(topPatch, closest->domain);
  EXPECT_NEAR(0.05, closest->distance, 1.e-12);
  EXPECT_NEAR(top, closest->closestPoint[2], 1.e-12);
  EXPECT_NEAR(1., std::abs(closest->direction.unit_vector()[2]), 1.e-12);

  EXPECT_FALSE(surface.closest_point_on_domains(x, 0.04, anyDomain).has_value());
  EXPECT_FALSE(surface.closest_point_on_domains(x, 0.2, [topPatch](const int d) { return d != topPatch; }).has_value());
}

// Beside an edge of the top, its curve and the two patches at it are equally near: the curve, of lower dimension.  At a
// corner, the corner.  Each is the same on every processor.
TEST(MeshFacetedSurfaceDomains, facetBoxClosestPointOnDomains_tiesGoToTheLowerDimension)
{
  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., latticeBox, 0.);
  const FacetMeshDomains & domains = *surface.domains();
  const stk::math::Vector3d hi = cuboid_highest_coordinates();

  const stk::math::Vector3d besideEdge(hi[0] + 0.03, -0.05, hi[2] + 0.04);
  const auto onCurve = surface.closest_point_on_domains(besideEdge, 0.2, anyDomain);
  ASSERT_TRUE(onCurve.has_value());
  EXPECT_EQ(1, domains.domains.at(onCurve->domain).dimension);
  EXPECT_NEAR(0.05, onCurve->distance, 1.e-12);
  EXPECT_NEAR(1., std::abs(onCurve->direction.unit_vector()[1]), 1.e-12); // the top edge along y

  const auto isPatch = [&](const int d) { return domains.domains.at(d).dimension == 2; };
  const auto onPatch = surface.closest_point_on_domains(besideEdge, 0.2, isPatch);
  ASSERT_TRUE(onPatch.has_value());
  const int topPatch = patch_of_box_side(surface, {{0, 0, 1}});
  const int sidePatch = patch_of_box_side(surface, {{1, 0, 0}});
  EXPECT_EQ(std::min(topPatch, sidePatch), onPatch->domain);
  EXPECT_NEAR(0.05, onPatch->distance, 1.e-12);

  const stk::math::Vector3d besideCorner = hi + stk::math::Vector3d(0.02, 0.02, 0.02);
  const auto onCorner = surface.closest_point_on_domains(besideCorner, 0.2, anyDomain);
  ASSERT_TRUE(onCorner.has_value());
  EXPECT_EQ(0, domains.domains.at(onCorner->domain).dimension);
  EXPECT_NEAR(std::sqrt(3.) * 0.02, onCorner->distance, 1.e-12);
  EXPECT_EQ(stk::math::Vector3d::ZERO, onCorner->direction);
}

// Each processor asks only about one point, for the closest domain other than the closest one, and every processor
// finds the same one: with the minimum padding, the geometry within it of the point is copied to every processor (see
// FacetedSurfaceCalcs.processorBoundingBoxes_paddedByAtLeastTheMinimum).
TEST(MeshFacetedSurfaceDomains, facetBoxClosestPointOnDomains_onePointQueryBoxWithPadding_sameOnEveryProcessor)
{
  const stk::math::Vector3d hi = cuboid_highest_coordinates();
  const stk::math::Vector3d x(hi[0] - 0.1, -0.05, hi[2] + 0.05);
  BoundingBox queryBox;
  queryBox.accommodate(x);

  MeshFacetedSurface surface = build_facet_box_split_across_processors();
  surface.set_sharp_feature_angle(135.);
  surface.set_minimum_query_padding(0.2);
  surface.prepare_to_compute(0., queryBox, 0.);
  const int topPatch = patch_of_box_side(surface, {{0, 0, 1}});
  const auto notTop = [topPatch](const int d) { return d != topPatch; };

  const auto closest = surface.closest_point_on_domains(x, 0.2, notTop);
  ASSERT_TRUE(closest.has_value());
  EXPECT_EQ(1, surface.domains()->domains.at(closest->domain).dimension); // the top edge at x = hi, not the side
  EXPECT_NEAR(std::sqrt(0.1 * 0.1 + 0.05 * 0.05), closest->distance, 1.e-12);
  int minDomain = closest->domain;
  int maxDomain = closest->domain;
  stk::all_reduce_min(MPI_COMM_WORLD, &closest->domain, &minDomain, 1);
  stk::all_reduce_max(MPI_COMM_WORLD, &closest->domain, &maxDomain, 1);
  EXPECT_EQ(minDomain, maxDomain);
}

TEST(MeshFacetedSurfaceDomains, squareLoop2dClosestPointOnDomains_sideOrCorner)
{
  const std::vector<stk::math::Vector3d> vertices{{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}};
  const std::vector<std::array<unsigned, 3>> segments{{{0, 1, 0}}, {{1, 2, 0}}, {{2, 3, 0}}, {{3, 0, 0}}};
  MeshFacetedSurface surface(MPI_COMM_WORLD, 2, vertices, facets_owned_by_this_processor(segments));
  surface.set_sharp_feature_angle(135.);
  surface.prepare_to_compute(0., BoundingBox(stk::math::Vector3d(-1., -1., 0.), stk::math::Vector3d(2., 2., 0.)), 0.);
  const FacetMeshDomains & domains = *surface.domains();

  const auto onSide = surface.closest_point_on_domains(stk::math::Vector3d(0.5, -0.05, 0.), 0.2, anyDomain);
  ASSERT_TRUE(onSide.has_value());
  EXPECT_EQ(1, domains.domains.at(onSide->domain).dimension);
  EXPECT_NEAR(0.05, onSide->distance, 1.e-12);
  EXPECT_NEAR(1., std::abs(onSide->direction.unit_vector()[1]), 1.e-12);

  const auto onCorner = surface.closest_point_on_domains(stk::math::Vector3d(1.03, 1.04, 0.), 0.2, anyDomain);
  ASSERT_TRUE(onCorner.has_value());
  EXPECT_EQ(0, domains.domains.at(onCorner->domain).dimension);
  EXPECT_NEAR(0.05, onCorner->distance, 1.e-12);
}

TEST(MeshFacetedSurfaceDomains, unconnectedSurfaceClosestPointOnDomains_none)
{
  const bool isProc0 = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<stk::math::Vector3d> soup;
  if (isProc0) soup = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  MeshFacetedSurface surface(MPI_COMM_WORLD, 3, soup);
  surface.prepare_to_compute(0., latticeBox, 0.);
  EXPECT_FALSE(surface.closest_point_on_domains(stk::math::Vector3d(0.2, 0.2, 0.01), 0.2, anyDomain).has_value());
}

} // namespace krino
