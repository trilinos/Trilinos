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
#include <Akri_MeshFacetedSurface.hpp>

namespace krino
{

namespace
{

// Solids as facet soups whose pieces touch or overlap, where the sign from the closest facet's pseudo normal can be
// wrong, and the winding number's is not.  The facets are split across the processors (facet i on processor
// i % numProcs).

struct WindingSignFacets
{
  std::vector<stk::math::Vector3d> vertices;
  std::vector<std::array<unsigned, 3>> facets;
};

// An axis-aligned box from lo to hi, with its own 8 vertices and 12 outward triangles.
void add_winding_sign_box(const stk::math::Vector3d & lo, const stk::math::Vector3d & hi, WindingSignFacets & soup)
{
  const unsigned first = soup.vertices.size();
  for (int i = 0; i < 8; ++i)
    soup.vertices.emplace_back((i & 1) ? hi[0] : lo[0], (i & 2) ? hi[1] : lo[1], (i & 4) ? hi[2] : lo[2]);
  // each face as a quad of corner indices, counter-clockwise seen from outside
  const std::array<std::array<unsigned, 4>, 6> quads{{{{0, 4, 6, 2}}, {{1, 3, 7, 5}}, {{0, 1, 5, 4}}, {{2, 6, 7, 3}}, {{0, 2, 3, 1}}, {{4, 5, 7, 6}}}};
  for (const auto & q : quads)
  {
    soup.facets.push_back({{first + q[0], first + q[1], first + q[2]}});
    soup.facets.push_back({{first + q[0], first + q[2], first + q[3]}});
  }
}

WindingSignFacets reversed_winding_sign_facets(WindingSignFacets soup)
{
  for (auto & facet : soup.facets)
    std::swap(facet[1], facet[2]);
  return soup;
}

std::vector<std::array<unsigned, 3>> winding_sign_facets_for_this_processor(const std::vector<std::array<unsigned, 3>> & allFacets)
{
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<std::array<unsigned, 3>> myFacets;
  for (size_t i = 0; i < allFacets.size(); ++i)
    if (int(i % numProcs) == me) myFacets.push_back(allFacets[i]);
  return myFacets;
}

const BoundingBox windingSignQueryBox(stk::math::Vector3d(-1, -1, -1), stk::math::Vector3d(3, 3, 3));

std::unique_ptr<MeshFacetedSurface> prepared_surface(const WindingSignFacets & soup, const FacetedSurfaceSignMethod signMethod)
{
  auto surface = std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, soup.vertices, winding_sign_facets_for_this_processor(soup.facets));
  surface->set_sign_method(signMethod);
  surface->prepare_to_compute(0., windingSignQueryBox, 0.);
  return surface;
}

// The signed distance is the unsigned distance, negative inside.
void expect_signed_distance_sign(const MeshFacetedSurface & surface, const stk::math::Vector3d & x, const double expectedSign)
{
  const double unsignedDistance = surface.point_unsigned_distance(x, 0., 0.);
  EXPECT_DOUBLE_EQ(expectedSign * unsignedDistance, surface.point_signed_distance(x)) << "at " << x;
}

} // namespace

TEST(FacetedSurfaceWindingNumberSign, overlappingBoxes_negativeInTheirUnion)
{
  WindingSignFacets soup;
  add_winding_sign_box(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1), soup);
  add_winding_sign_box(stk::math::Vector3d(0.6, 0.2, 0.1), stk::math::Vector3d(1.7, 0.9, 0.8), soup);

  // Inside the first box only, closest to the second box's face x = 0.6, which faces it: the pseudo normal says
  // outside.
  const stk::math::Vector3d nearInnerFace(0.55, 0.5, 0.5);
  const auto pseudoNormal = prepared_surface(soup, FacetedSurfaceSignMethod::PSEUDO_NORMAL);
  EXPECT_GT(pseudoNormal->point_signed_distance(nearInnerFace), 0.);

  const auto winding = prepared_surface(soup, FacetedSurfaceSignMethod::WINDING_NUMBER);
  expect_signed_distance_sign(*winding, nearInnerFace, -1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(0.8, 0.5, 0.5), -1.); // in both
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.4, 0.5, 0.5), -1.); // in the second only
  expect_signed_distance_sign(*winding, stk::math::Vector3d(0.9, 0.95, 0.5), -1.); // in the first, near the second
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.4, 1.2, 0.5), 1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(-0.3, 0.5, 0.5), 1.);
}

TEST(FacetedSurfaceWindingNumberSign, boxesTouchingThroughCoincidentFacets_negativeOnBothSidesOfTheContact)
{
  // The two boxes share the face x = 1 with the same triangles, of opposite orientations.
  WindingSignFacets soup;
  add_winding_sign_box(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1), soup);
  add_winding_sign_box(stk::math::Vector3d(1, 0, 0), stk::math::Vector3d(2, 1, 1), soup);

  const auto winding = prepared_surface(soup, FacetedSurfaceSignMethod::WINDING_NUMBER);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(0.99, 0.4, 0.3), -1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.01, 0.4, 0.3), -1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.5, 0.5, 0.5), -1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(2.1, 0.5, 0.5), 1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.0, 1.1, 0.5), 1.);
  EXPECT_DOUBLE_EQ(0., winding->point_signed_distance(stk::math::Vector3d(1.0, 0.4, 0.3)));
}

TEST(FacetedSurfaceWindingNumberSign, boxesTouchingNonConformally_negativeOnBothSidesOfTheContact)
{
  // The second box is shifted in y and z, so the contact on x = 1 is a partial overlap of differently placed
  // triangles of opposite orientations.
  WindingSignFacets soup;
  add_winding_sign_box(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1), soup);
  add_winding_sign_box(stk::math::Vector3d(1, 0.25, 0.2), stk::math::Vector3d(2, 1.25, 1.2), soup);

  const auto winding = prepared_surface(soup, FacetedSurfaceSignMethod::WINDING_NUMBER);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(0.99, 0.6, 0.6), -1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.01, 0.6, 0.6), -1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.01, 0.1, 0.6), 1.); // beside the first box, outside the second
  expect_signed_distance_sign(*winding, stk::math::Vector3d(0.99, 1.1, 0.6), 1.); // beside the second box, outside the first
  expect_signed_distance_sign(*winding, stk::math::Vector3d(2.1, 0.6, 0.6), 1.);
}

TEST(FacetedSurfaceWindingNumberSign, reversedFacets_positiveInside)
{
  // With the facets oriented inward (as sign -1 makes them), the sign is reversed, as with the pseudo normal.
  WindingSignFacets soup;
  add_winding_sign_box(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1), soup);
  add_winding_sign_box(stk::math::Vector3d(0.6, 0.2, 0.1), stk::math::Vector3d(1.7, 0.9, 0.8), soup);

  const auto winding = prepared_surface(reversed_winding_sign_facets(soup), FacetedSurfaceSignMethod::WINDING_NUMBER);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(0.55, 0.5, 0.5), 1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.4, 0.5, 0.5), 1.);
  expect_signed_distance_sign(*winding, stk::math::Vector3d(1.4, 1.2, 0.5), -1.);
}

TEST(FacetedSurfaceWindingNumberSign, boxWithoutAFace_segmentThroughTheHoleCrossesThePlaneOfTheMissingFace)
{
  // On the plane of the missing face, inside its square, the other five faces subtend half of the sphere, so the
  // winding number is exactly 0.5 there: a segment through the hole crosses the surface where the face was.
  WindingSignFacets soup;
  add_winding_sign_box(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1), soup);
  soup.facets.erase(soup.facets.begin() + 2, soup.facets.begin() + 4);  // the face x = 1

  const auto winding = prepared_surface(soup, FacetedSurfaceSignMethod::WINDING_NUMBER);
  const auto [crossingSign, position] = winding->compute_intersection_with_segment(
      stk::math::Vector3d(0.5, 0.4, 0.3), stk::math::Vector3d(1.5, 0.4, 0.3), 0.);
  EXPECT_EQ(1, crossingSign);
  EXPECT_NEAR(0.5, position, 1.e-3);

  // A segment shorter than its distance to every facet, in the middle of the hole, crosses there too.
  const auto [farCrossingSign, farPosition] = winding->compute_intersection_with_segment(
      stk::math::Vector3d(0.95, 0.5, 0.5), stk::math::Vector3d(1.05, 0.5, 0.5), 0.);
  EXPECT_EQ(1, farCrossingSign);
  EXPECT_NEAR(0.5, farPosition, 1.e-3);

  // Through an existing face, the crossing is that face's.
  const auto [faceCrossingSign, facePosition] = winding->compute_intersection_with_segment(
      stk::math::Vector3d(0.4, 0.5, 0.3), stk::math::Vector3d(0.4, 1.5, 0.3), 0.);
  EXPECT_EQ(1, faceCrossingSign);
  EXPECT_NEAR(0.5, facePosition, 1.e-12);
}

TEST(FacetedSurfaceWindingNumberSign, sameSignsAsPseudoNormalForASingleBox)
{
  // Where the pseudo normal is right, so is the winding number.
  WindingSignFacets soup;
  add_winding_sign_box(stk::math::Vector3d(0, 0, 0), stk::math::Vector3d(1, 1, 1), soup);
  const auto pseudoNormal = prepared_surface(soup, FacetedSurfaceSignMethod::PSEUDO_NORMAL);
  const auto winding = prepared_surface(soup, FacetedSurfaceSignMethod::WINDING_NUMBER);
  for (const double x : {-0.4, 0.1, 0.5, 0.97, 1.3})
    for (const double y : {-0.2, 0.3, 0.8, 1.5})
      for (const double z : {0.25, 0.6, 1.1})
      {
        const stk::math::Vector3d point(x, y, z);
        EXPECT_DOUBLE_EQ(pseudoNormal->point_signed_distance(point), winding->point_signed_distance(point)) << "at " << point;
      }
}

} // namespace krino
