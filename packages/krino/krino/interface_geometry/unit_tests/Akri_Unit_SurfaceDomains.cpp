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
#include <Akri_DomainInfo.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_SurfaceDomains.hpp>
#include <Akri_TransformedSurface.hpp>

#include <stk_util/parallel/Parallel.hpp>

#include <array>
#include <memory>
#include <vector>

namespace krino
{

namespace
{

// The unit cube, moved by offset, as 12 outward triangles, each owned by processor (its index % numProcs).
std::unique_ptr<MeshFacetedSurface> unit_cube_split_across_processors(
    const stk::math::Vector3d & offset = stk::math::Vector3d::ZERO)
{
  std::vector<stk::math::Vector3d> vertices;
  for (unsigned v = 0; v < 8; ++v)
    vertices.push_back(offset + stk::math::Vector3d((v & 1) ? 1. : 0., (v & 2) ? 1. : 0., (v & 4) ? 1. : 0.));
  const std::array<std::array<unsigned, 4>, 6> quads{{{{0, 4, 6, 2}}, {{1, 3, 7, 5}}, {{0, 1, 5, 4}}, {{2, 6, 7, 3}},
      {{0, 2, 3, 1}}, {{4, 5, 7, 6}}}};
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<std::array<unsigned, 3>> myFacets;
  size_t facet = 0;
  for (auto & q : quads)
    for (const auto & triangle : {std::array<unsigned, 3>{{q[0], q[1], q[2]}}, std::array<unsigned, 3>{{q[0], q[2], q[3]}}})
      if (int(facet++ % numProcs) == me) myFacets.push_back(triangle);
  return std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, vertices, myFacets);
}

const BoundingBox cubeQueryBox(stk::math::Vector3d(-1., -1., -1.), stk::math::Vector3d(2., 2., 2.));

} // namespace

// A faceted cube with features adds its 6 patches, 12 curves and 8 corners; a sphere beside it adds one domain of each
// dimension.  Each corner bounds its 3 curves and 3 patches.
TEST(SurfaceDomains, facetedCubeAndSphere_cubesPatchesCurvesAndCornersThenOneOfEach)
{
  std::unique_ptr<MeshFacetedSurface> cube = unit_cube_split_across_processors();
  cube->set_sharp_feature_angle(135.);
  cube->prepare_to_compute(0., cubeQueryBox, 0.);
  const Sphere sphere(stk::math::Vector3d(3., 0., 0.), 1.);

  DomainInfoBuilder builder(3);
  add_domains_of_surface(builder, 0, *cube);
  add_domains_of_surface(builder, 1, sphere);
  const DomainInfo info = builder.build();

  ASSERT_EQ(2u, info.num_surfaces());
  ASSERT_EQ(26u, info.num_domains_of_surface(0));
  EXPECT_EQ(3u, info.num_domains_of_surface(1));
  std::array<int, 3> numOfDimension{{0, 0, 0}};
  for (size_t i = 0; i < info.num_domains_of_surface(0); ++i)
  {
    const DomainId domain = info.first_domain_of_surface(0) + i;
    ++numOfDimension[info.dimension(domain)];
    const size_t expectedNumBounded = (info.dimension(domain) == 0) ? 6 : (info.dimension(domain) == 1) ? 2 : 0;
    EXPECT_EQ(expectedNumBounded, info.bounded_domains(domain).size());
  }
  EXPECT_EQ((std::array<int, 3>{{8, 12, 6}}), numOfDimension);
  EXPECT_EQ(2, info.dimension(info.domain_of_surface_with_dimension(1, 2)));
  // A corner of the cube has priority over a patch of either surface, and the sphere's patch over none of the cube's.
  const DomainId firstCorner = info.first_domain_of_surface(0) + 18;
  EXPECT_EQ(0, info.dimension(firstCorner));
  EXPECT_TRUE(info.does_have_priority_over(firstCorner, info.domain_of_surface_with_dimension(1, 2)));
  EXPECT_TRUE(info.does_have_priority_over(info.first_domain_of_surface(0), info.domain_of_surface_with_dimension(1, 2)));

  // A point on the x = 0 side is on that side's patch, the same on every processor; a corner point on its corner.
  const DomainsOfPoint onSide = patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0., 0.3, 0.6));
  ASSERT_EQ(1u, onSide.get_sorted_domains().size());
  EXPECT_EQ(1, onSide.get_codimension());
  EXPECT_EQ(onSide, patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0., 0.7, 0.2)));
  EXPECT_NE(onSide, patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0.3, 0., 0.6)));
  EXPECT_EQ(DomainsOfPoint({firstCorner}, 3), domains_of_point_on_feature(info, 0, 18));
}

// Without features the cube is one patch; a soup, and a transformed cube (whose queries are in another frame), are one
// domain of each dimension.
TEST(SurfaceDomains, cubeWithoutFeaturesSoupAndTransformedCube)
{
  std::shared_ptr<MeshFacetedSurface> cube = unit_cube_split_across_processors();
  cube->prepare_to_compute(0., cubeQueryBox, 0.);
  EXPECT_EQ(cube.get(), faceted_surface_with_domains(*cube, 3));
  const TransformedSurface transformed(cube, Transformation());
  EXPECT_EQ(nullptr, faceted_surface_with_domains(transformed, 3));
  EXPECT_EQ(cube.get(), faceted_surface_with_domains(*cube, 2)); // a 3D surface sliced by a 2D mesh
  EXPECT_EQ(nullptr, faceted_surface_with_domains(*cube, 1));

  const bool isProc0 = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<stk::math::Vector3d> soupCoords;
  if (isProc0) soupCoords = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  MeshFacetedSurface soup(MPI_COMM_WORLD, 3, soupCoords);
  soup.prepare_to_compute(0., cubeQueryBox, 0.);

  DomainInfoBuilder builder(3);
  add_domains_of_surface(builder, 0, *cube);
  add_domains_of_surface(builder, 1, soup);
  add_domains_of_surface(builder, 2, transformed);
  const DomainInfo info = builder.build();
  ASSERT_EQ(1u, info.num_domains_of_surface(0));
  EXPECT_EQ(2, info.dimension(info.first_domain_of_surface(0)));
  EXPECT_EQ(3u, info.num_domains_of_surface(1));
  EXPECT_EQ(3u, info.num_domains_of_surface(2));

  // Every point on the cube is on its one patch; on the soup, on its patch.
  EXPECT_EQ(DomainsOfPoint({info.first_domain_of_surface(0)}, 1),
      patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0.5, 0.5, 0.)));
  EXPECT_EQ(DomainsOfPoint({info.domain_of_surface_with_dimension(1, 2)}, 1),
      patch_of_point_on_surface(info, 1, soup, stk::math::Vector3d(0.2, 0.2, 0.)));
}

// A 2D mesh slices the cube through its middle (z = 0): each patch of the cube slices to a patch, each curve to a corner
// (only the 4 vertical ones are on the plane, but every curve is a domain), and its corners are not on the plane.  A point
// of the slice is on the patch of the side it is on, and a vertical edge crossing a triangle of the mesh on its corner.
TEST(SurfaceDomains, facetedCubeSlicedBy2dMesh_patchesAndCornersOfTheSlice)
{
  std::unique_ptr<MeshFacetedSurface> cube = unit_cube_split_across_processors(stk::math::Vector3d(0., 0., -0.5));
  cube->set_sharp_feature_angle(135.);
  cube->prepare_to_compute(0., cubeQueryBox, 0.);
  ASSERT_EQ(cube.get(), faceted_surface_with_domains(*cube, 2));

  DomainInfoBuilder builder(2);
  add_domains_of_surface(builder, 0, *cube);
  const DomainInfo info = builder.build();
  ASSERT_EQ(18u, info.num_domains_of_surface(0));
  for (DomainId domain = 0; domain < 6; ++domain)
    EXPECT_EQ(1, info.dimension(domain));
  for (DomainId domain = 6; domain < 18; ++domain)
  {
    EXPECT_EQ(0, info.dimension(domain));
    EXPECT_EQ(2u, info.bounded_domains(domain).size());
  }

  const DomainsOfPoint onSide = patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0., 0.4, 0.));
  EXPECT_EQ(1, onSide.get_codimension());
  EXPECT_EQ(onSide, patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0., 0.7, 0.)));
  EXPECT_NE(onSide, patch_of_point_on_surface(info, 0, *cube, stk::math::Vector3d(0.4, 0., 0.)));

  // A triangle of a 2D mesh around the vertical edge at the origin.
  std::vector<stk::math::Vector3d> intParamCoords;
  std::vector<int> featureDomains;
  cube->fill_triangle_intersection_parametric_coordinates_and_domains(
      {{stk::math::Vector3d(-0.2, -0.2, 0.), stk::math::Vector3d(0.3, -0.1, 0.), stk::math::Vector3d(-0.1, 0.3, 0.)}},
      intParamCoords,
      featureDomains);
  ASSERT_EQ(1u, featureDomains.size());
  const DomainsOfPoint onCorner = domains_of_point_on_feature(info, 0, featureDomains[0]);
  EXPECT_EQ(2, onCorner.get_codimension());
  EXPECT_EQ(0, info.dimension(onCorner.get_sorted_domains().front()));
  EXPECT_TRUE(info.does_bound(onCorner.get_sorted_domains().front(), onSide.get_sorted_domains().front()));
}

// The revision changes when the domains are built again, as after a new feature angle, and only then.
TEST(SurfaceDomains, revision_changesWhenTheDomainsAreBuiltAgain)
{
  std::unique_ptr<MeshFacetedSurface> cube = unit_cube_split_across_processors();
  const Sphere sphere(stk::math::Vector3d::ZERO, 1.);
  EXPECT_EQ(0u, domains_revision_of_surface(sphere));

  cube->prepare_to_compute(0., cubeQueryBox, 0.);
  const size_t first = domains_revision_of_surface(*cube);
  cube->prepare_to_compute(0., cubeQueryBox, 0.);
  EXPECT_EQ(first, domains_revision_of_surface(*cube));

  cube->set_sharp_feature_angle(135.);
  cube->prepare_to_compute(0., cubeQueryBox, 0.);
  EXPECT_NE(first, domains_revision_of_surface(*cube));
}

} // namespace krino
