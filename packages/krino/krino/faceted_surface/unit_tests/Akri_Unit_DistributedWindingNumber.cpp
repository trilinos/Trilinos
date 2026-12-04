// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <array>
#include <cmath>
#include <vector>

#include <gtest/gtest.h>
#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>
#include <Akri_DistributedWindingNumber.hpp>
#include <Akri_FacetMesh.hpp>
#include <Akri_Unit_CreateFacetedSphere.hpp>
#include <Akri_WindingNumber.hpp>
#include <Akri_WindingNumberCalcs.hpp>

namespace krino
{

namespace
{

// The approximation error at theta 0.5 is a few 1e-3 at worst for these surfaces; the sign uses only 0.5.
constexpr double windingTol = 1.e-2;

std::vector<std::array<stk::math::Vector3d, 3>> sphere_triangles(const double radius, const double meshSize)
{
  std::vector<stk::math::Vector3d> vertices;
  std::vector<std::array<unsigned, 3>> connectivity;
  fill_sphere_vertices_and_connectivity(radius, meshSize, vertices, connectivity);
  std::vector<std::array<stk::math::Vector3d, 3>> triangles;
  for (const auto & facet : connectivity)
    triangles.push_back({{vertices[facet[0]], vertices[facet[1]], vertices[facet[2]]}});
  return triangles;
}

// An axis-aligned box from lo to hi, 12 outward triangles.
std::vector<std::array<stk::math::Vector3d, 3>> box_triangles(const stk::math::Vector3d & lo, const stk::math::Vector3d & hi)
{
  auto corner = [&](int i) { return stk::math::Vector3d((i & 1) ? hi[0] : lo[0], (i & 2) ? hi[1] : lo[1], (i & 4) ? hi[2] : lo[2]); };
  // each face as a quad of corner indices, counter-clockwise seen from outside
  const std::array<std::array<int, 4>, 6> quads{{{{0, 4, 6, 2}}, {{1, 3, 7, 5}}, {{0, 1, 5, 4}}, {{2, 6, 7, 3}}, {{0, 2, 3, 1}}, {{4, 5, 7, 6}}}};
  std::vector<std::array<stk::math::Vector3d, 3>> triangles;
  for (const auto & q : quads)
  {
    triangles.push_back({{corner(q[0]), corner(q[1]), corner(q[2])}});
    triangles.push_back({{corner(q[0]), corner(q[2]), corner(q[3])}});
  }
  return triangles;
}

// A circle of radius 1 as numSides counter-clockwise segments.
std::vector<std::array<stk::math::Vector3d, 2>> circle_segments(const unsigned numSides)
{
  std::vector<std::array<stk::math::Vector3d, 2>> segments;
  for (unsigned i = 0; i < numSides; ++i)
  {
    const double a0 = 2. * M_PI * i / numSides;
    const double a1 = 2. * M_PI * (i + 1) / numSides;
    segments.push_back({{stk::math::Vector3d(std::cos(a0), std::sin(a0), 0.), stk::math::Vector3d(std::cos(a1), std::sin(a1), 0.)}});
  }
  return segments;
}

// The facets with index i such that i % numProcs == rank, so every facet is owned by one processor, and the
// processors' facets are interleaved all over the surface.
template <size_t NVERT>
FacetMesh facet_mesh_with_facets_split_across_processors(const stk::ParallelMachine comm,
    const std::vector<std::array<stk::math::Vector3d, NVERT>> & allFacets)
{
  const int numProcs = stk::parallel_machine_size(comm);
  const int me = stk::parallel_machine_rank(comm);
  std::vector<stk::math::Vector3d> myFacetVertexCoords;
  for (size_t i = 0; i < allFacets.size(); ++i)
    if (int(i % numProcs) == me)
      for (const auto & vertex : allFacets[i]) myFacetVertexCoords.push_back(vertex);
  FacetMesh mesh(comm, NVERT, FacetMeshOptions{false, false});
  mesh.set_owned_facets_from_coordinates(myFacetVertexCoords);
  return mesh;
}

double exact_winding_number(const std::vector<std::array<stk::math::Vector3d, 3>> & triangles, const stk::math::Vector3d & x)
{
  return compute_faceted_surface_winding_number(triangles, x);
}

double exact_winding_number(const std::vector<std::array<stk::math::Vector3d, 2>> & segments, const stk::math::Vector3d & x)
{
  double windingNumber = 0.;
  for (const auto & segment : segments)
    windingNumber += compute_exact_facet2d_winding_number(segment[0], segment[1], x);
  return windingNumber;
}

// Deterministic points in a box, the same on every processor, off the facets' vertices and edges.
std::vector<stk::math::Vector3d> grid_points(const stk::math::Vector3d & lo, const stk::math::Vector3d & hi, const unsigned numPerDirection, const unsigned dim = 3)
{
  std::vector<stk::math::Vector3d> points;
  const unsigned nz = (3 == dim) ? numPerDirection : 1;
  for (unsigned i = 0; i < numPerDirection; ++i)
    for (unsigned j = 0; j < numPerDirection; ++j)
      for (unsigned k = 0; k < nz; ++k)
        points.emplace_back(lo[0] + (i + 0.3819660113) / numPerDirection * (hi[0] - lo[0]),
            lo[1] + (j + 0.2360679775) / numPerDirection * (hi[1] - lo[1]),
            (3 == dim) ? lo[2] + (k + 0.6180339887) / nz * (hi[2] - lo[2]) : 0.);
  return points;
}

BoundingBox box_of(const stk::math::Vector3d & lo, const stk::math::Vector3d & hi)
{
  return BoundingBox(lo, hi);
}

template <size_t NVERT>
void expect_distributed_winding_number_matches_exact(const std::vector<std::array<stk::math::Vector3d, NVERT>> & allFacets,
    const std::vector<stk::math::Vector3d> & points,
    const BoundingBox & queryBox)
{
  const FacetMesh mesh = facet_mesh_with_facets_split_across_processors(MPI_COMM_WORLD, allFacets);
  const auto windingNumber = DistributedWindingNumber::build(mesh, queryBox);
  for (const auto & x : points)
  {
    const double exact = exact_winding_number(allFacets, x);
    const double approx = windingNumber->winding_number(x);
    EXPECT_NEAR(exact, approx, windingTol) << "at " << x;
    EXPECT_EQ(exact > 0.5, approx > 0.5) << "at " << x;
  }
}

} // namespace

// Every processor evaluates the winding number at the same points; the values must be the same on every processor,
// to the bit, so that processors sharing a node, or a point where the winding number is 0.5 to roundoff, agree on its
// side.
TEST(DistributedWindingNumber, samePointsOnEveryProcessor_bitwiseSameValues)
{
  const auto triangles = sphere_triangles(0.5, 0.05);
  const FacetMesh mesh = facet_mesh_with_facets_split_across_processors(MPI_COMM_WORLD, triangles);
  const stk::math::Vector3d lo(-0.6, -0.6, -0.6), hi(0.6, 0.6, 0.6);
  const auto windingNumber = DistributedWindingNumber::build(mesh, box_of(lo, hi));
  const std::vector<stk::math::Vector3d> points = grid_points(lo, hi, 9);
  std::vector<double> localValues;
  for (const auto & x : points)
    localValues.push_back(windingNumber->winding_number(x));
  std::vector<double> allValues;
  stk::parallel_vector_concat(MPI_COMM_WORLD, localValues, allValues);
  const size_t numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  ASSERT_EQ(numProcs * points.size(), allValues.size());
  size_t numDifferent = 0;
  for (size_t proc = 1; proc < numProcs; ++proc)
    for (size_t i = 0; i < points.size(); ++i)
      if (allValues[proc * points.size() + i] != allValues[i]) ++numDifferent;
  EXPECT_EQ(0u, numDifferent);
}

TEST(DistributedWindingNumber, sphereSplitAcrossProcessors_matchesExactWindingNumber)
{
  const auto triangles = sphere_triangles(1., 0.2);
  const stk::math::Vector3d lo(-1.5, -1.5, -1.5), hi(1.5, 1.5, 1.5);
  expect_distributed_winding_number_matches_exact(triangles, grid_points(lo, hi, 7), box_of(lo, hi));
}

TEST(DistributedWindingNumber, sphereQueriedInSlabs_copiesOnlySomeRemoteFacets)
{
  // Each processor queries its own slab in x, so only the other processors' facets near it need copying.
  const auto triangles = sphere_triangles(1., 0.1);
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  const double x0 = -1.5 + 3. * me / numProcs, x1 = -1.5 + 3. * (me + 1) / numProcs;
  const stk::math::Vector3d lo(x0, -1.5, -1.5), hi(x1, 1.5, 1.5);

  const FacetMesh mesh = facet_mesh_with_facets_split_across_processors(MPI_COMM_WORLD, triangles);
  const auto windingNumber = DistributedWindingNumber::build(mesh, box_of(lo, hi));
  for (const auto & x : grid_points(lo, hi, 5))
  {
    const double exact = exact_winding_number(triangles, x);
    EXPECT_NEAR(exact, windingNumber->winding_number(x), windingTol) << "at " << x;
  }

  if (numProcs > 1)
  {
    EXPECT_LT(stk::get_global_sum(MPI_COMM_WORLD, windingNumber->num_remote_facets()), (numProcs - 1) * triangles.size());
  }
}

TEST(DistributedWindingNumber, sphere_signsIndependentOfProcessorCount)
{
  // The signs with the facets split across the processors are those with all of them on one processor.
  const auto triangles = sphere_triangles(1., 0.2);
  const stk::math::Vector3d lo(-1.2, -1.2, -1.2), hi(1.2, 1.2, 1.2);
  const FacetMesh splitMesh = facet_mesh_with_facets_split_across_processors(MPI_COMM_WORLD, triangles);
  const FacetMesh serialMesh = facet_mesh_with_facets_split_across_processors(MPI_COMM_SELF, triangles);
  const auto split = DistributedWindingNumber::build(splitMesh, box_of(lo, hi));
  const auto serial = DistributedWindingNumber::build(serialMesh, box_of(lo, hi));
  for (const auto & x : grid_points(lo, hi, 9))
    EXPECT_EQ(serial->winding_number(x) > 0.5, split->winding_number(x) > 0.5) << "at " << x;
}

TEST(DistributedWindingNumber, overlappingBoxes_windingNumberCountsTheBoxesContainingThePoint)
{
  // Two overlapping boxes as one facet soup: about 2 where they overlap, 1 in one of them, 0 outside, so the union is
  // where it is at least 0.5.
  auto triangles = box_triangles(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1));
  const auto second = box_triangles(stk::math::Vector3d(0.6, 0.2, 0.1), stk::math::Vector3d(1.7, 0.9, 0.8));
  triangles.insert(triangles.end(), second.begin(), second.end());

  const stk::math::Vector3d lo(-0.5, -0.5, -0.5), hi(2, 1.5, 1.5);
  const FacetMesh mesh = facet_mesh_with_facets_split_across_processors(MPI_COMM_WORLD, triangles);
  const auto windingNumber = DistributedWindingNumber::build(mesh, box_of(lo, hi));
  EXPECT_NEAR(2., windingNumber->winding_number(stk::math::Vector3d(0.8, 0.5, 0.5)), windingTol);
  EXPECT_NEAR(1., windingNumber->winding_number(stk::math::Vector3d(0.3, 0.5, 0.5)), windingTol);
  EXPECT_NEAR(1., windingNumber->winding_number(stk::math::Vector3d(1.4, 0.5, 0.5)), windingTol);
  EXPECT_NEAR(0., windingNumber->winding_number(stk::math::Vector3d(1.4, 1.2, 0.5)), windingTol);
  EXPECT_NEAR(0., windingNumber->winding_number(stk::math::Vector3d(-0.3, 0.5, 0.5)), windingTol);
}

TEST(DistributedWindingNumber, circleOfSegmentsSplitAcrossProcessors_matchesExactWindingNumber)
{
  const auto segments = circle_segments(200);
  const stk::math::Vector3d lo(-1.5, -1.5, 0.), hi(1.5, 1.5, 0.);
  expect_distributed_winding_number_matches_exact(segments, grid_points(lo, hi, 11, 2), box_of(lo, hi));
}

TEST(DistributedWindingNumber, processorWithoutFacetsOrQueries_contributesNothing)
{
  // Only processor 0 has facets; on the others the winding number still comes from processor 0's facets.
  const auto triangles = sphere_triangles(1., 0.3);
  std::vector<stk::math::Vector3d> myFacetVertexCoords;
  if (0 == stk::parallel_machine_rank(MPI_COMM_WORLD))
    for (const auto & facet : triangles)
      for (const auto & vertex : facet) myFacetVertexCoords.push_back(vertex);
  FacetMesh mesh(MPI_COMM_WORLD, 3, FacetMeshOptions{false, false});
  mesh.set_owned_facets_from_coordinates(myFacetVertexCoords);

  const stk::math::Vector3d lo(-1.5, -1.5, -1.5), hi(1.5, 1.5, 1.5);
  const auto windingNumber = DistributedWindingNumber::build(mesh, box_of(lo, hi));
  EXPECT_NEAR(1., windingNumber->winding_number(stk::math::Vector3d(0.1, 0.2, -0.1)), windingTol);
  EXPECT_NEAR(0., windingNumber->winding_number(stk::math::Vector3d(1.3, 1.2, 0.)), windingTol);

  // A processor with no query points (an empty box) needs no remote clusters or facets.
  const auto unqueried = DistributedWindingNumber::build(mesh, BoundingBox());
  EXPECT_EQ(0u, unqueried->num_remote_facets());
}

} // namespace krino
