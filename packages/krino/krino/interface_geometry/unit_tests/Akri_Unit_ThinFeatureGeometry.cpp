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
#include <Akri_ThinFeatureGeometry.hpp>
#include <Akri_Unit_FacetedSlab.hpp>

#include <cmath>
#include <memory>
#include <optional>
#include <vector>

namespace krino
{

namespace {

const stk::math::Vector3d zAxis(0., 0., 1.);
const stk::math::Vector3d xAxis(1., 0., 0.);
constexpr double searchDistance = 0.05;

// Two slabs, as two faceted surfaces, with a gap of 0.03 between them: the lower in 0 < z < 0.2, the upper in
// 0.23 < z < 0.5, both reaching 1 from the z axis.  The lower is surface 0, so its domains have priority over the
// upper's of the same dimension.
class ThinFeatureGeometryTwoSlabs : public ::testing::Test
{
protected:
  void build(const std::optional<double> sharpFeatureAngle)
  {
    lower = build_faceted_slab(zAxis, xAxis, 0., 0.2, 1., sharpFeatureAngle);
    upper = build_faceted_slab(zAxis, xAxis, 0.23, 0.5, 1., sharpFeatureAngle);
    const BoundingBox queryBox(stk::math::Vector3d(-1.5, -1.5, -0.5), stk::math::Vector3d(1.5, 1.5, 1.));
    for (MeshFacetedSurface * slab : {lower.get(), upper.get()})
    {
      slab->set_minimum_query_padding(searchDistance);
      slab->prepare_to_compute(0., queryBox, 0.);
    }
    DomainInfoBuilder builder(3);
    add_domains_of_surface(builder, 0, *lower);
    add_domains_of_surface(builder, 1, *upper);
    info = builder.build();
    surfaces = {lower.get(), upper.get()};
  }

  // The domain of the slab, as a DomainId, closest to x among those of this dimension.
  DomainsOfPoint domain_of_slab_near(const int surface, const int dimension, const stk::math::Vector3d & x) const
  {
    const MeshFacetedSurface & slab = (surface == 0) ? *lower : *upper;
    const auto closest = slab.closest_point_on_domains(
        x, 1., [&](const int d) { return slab.domains()->domains.at(d).dimension == dimension; });
    EXPECT_TRUE(closest.has_value());
    const DomainId domain = info.first_domain_of_surface(surface) + closest->domain;
    return DomainsOfPoint({domain}, 3 - dimension);
  }

  std::unique_ptr<MeshFacetedSurface> lower;
  std::unique_ptr<MeshFacetedSurface> upper;
  DomainInfo info;
  std::vector<const Surface *> surfaces;
};

}

// A point on the upper slab's bottom is 0.03 above the lower slab's top, whose patch has priority: that is the nearest
// geometry, at the point straight below.  The lower slab's point sees nothing, and nothing is found beyond the search.
TEST_F(ThinFeatureGeometryTwoSlabs, withoutFeatures_lowerPatchIsNearestToUpperPoint)
{
  build(std::nullopt);
  const stk::math::Vector3d onUpper(0.1, 0.05, 0.23);
  const DomainsOfPoint upperPatch = patch_of_point_on_surface(info, 1, *upper, onUpper);
  const DomainsOfPoint lowerPatch = patch_of_point_on_surface(info, 0, *lower, stk::math::Vector3d(0.1, 0.05, 0.2));

  const auto nearest = nearest_geometry_with_priority_over(surfaces, info, upperPatch, onUpper, searchDistance);
  ASSERT_TRUE(nearest.has_value());
  EXPECT_EQ(lowerPatch, nearest->domains);
  EXPECT_NEAR(0.2, nearest->local.location()[2], 1.e-12);
  EXPECT_NEAR(0.03, nearest->local.distance_to(onUpper), 1.e-12);

  EXPECT_FALSE(nearest_geometry_with_priority_over(surfaces, info, lowerPatch, stk::math::Vector3d(0.1, 0.05, 0.2), searchDistance).has_value());
  EXPECT_FALSE(nearest_geometry_with_priority_over(surfaces, info, upperPatch, onUpper, 0.02).has_value());
}

// The geometry of a point on the upper slab's bottom is its plane, with the distance from the actual surface.
TEST_F(ThinFeatureGeometryTwoSlabs, withoutFeatures_geometryOfPointIsItsTangentPlane)
{
  build(std::nullopt);
  const stk::math::Vector3d onUpper(0.1, 0.05, 0.23);
  const DomainsOfPoint upperPatch = patch_of_point_on_surface(info, 1, *upper, onUpper);
  const auto geometry = geometry_of_point_on_surfaces(surfaces, info, upperPatch, onUpper, searchDistance);
  ASSERT_TRUE(geometry.has_value());
  EXPECT_EQ(upperPatch, geometry->domains);
  EXPECT_NEAR(0.02, geometry->local.distance_to(stk::math::Vector3d(0.4, -0.3, 0.25)), 1.e-12);
  EXPECT_NEAR(0.02, geometry->distanceFrom(stk::math::Vector3d(0.4, -0.3, 0.25)), 1.e-12);
  EXPECT_NEAR(searchDistance, geometry->distanceFrom(stk::math::Vector3d(0.4, -0.3, 0.4)), 1.e-12); // beyond the search
}

// With features, a point on the upper slab's bottom edge (its curve, along x at y = 1) is near the lower slab's top edge
// below it, a curve with priority; the lower slab's top patch is as near but has no priority over a curve.  A point
// on the upper's bottom patch is nearest the lower's top patch, not the lower's edge farther away.
TEST_F(ThinFeatureGeometryTwoSlabs, withFeatures_curveTakesCurvePointAndPatchTakesPatchPoint)
{
  build(135.);
  const stk::math::Vector3d onUpperEdge(0.1, 1., 0.23);
  const DomainsOfPoint upperEdge = domain_of_slab_near(1, 1, onUpperEdge);
  const DomainsOfPoint lowerEdge = domain_of_slab_near(0, 1, stk::math::Vector3d(0.1, 1., 0.2));

  const auto nearestToEdge = nearest_geometry_with_priority_over(surfaces, info, upperEdge, onUpperEdge, searchDistance);
  ASSERT_TRUE(nearestToEdge.has_value());
  EXPECT_EQ(lowerEdge, nearestToEdge->domains);
  EXPECT_NEAR(0.03, nearestToEdge->local.distance_to(onUpperEdge), 1.e-12);

  const auto edgeGeometry = geometry_of_point_on_surfaces(surfaces, info, upperEdge, onUpperEdge, searchDistance);
  ASSERT_TRUE(edgeGeometry.has_value());
  EXPECT_NEAR(0., edgeGeometry->local.distance_to(stk::math::Vector3d(-0.3, 1., 0.23)), 1.e-12); // along the edge
  EXPECT_NEAR(0.02, edgeGeometry->local.distance_to(stk::math::Vector3d(-0.3, 1., 0.25)), 1.e-12);

  const stk::math::Vector3d onUpperBottom(0.1, 0.05, 0.23);
  const DomainsOfPoint upperBottom = domain_of_slab_near(1, 2, onUpperBottom);
  const DomainsOfPoint lowerTop = domain_of_slab_near(0, 2, stk::math::Vector3d(0.1, 0.05, 0.2));
  const auto nearestToPatch = nearest_geometry_with_priority_over(surfaces, info, upperBottom, onUpperBottom, searchDistance);
  ASSERT_TRUE(nearestToPatch.has_value());
  EXPECT_EQ(lowerTop, nearestToPatch->domains);
}

// A sphere (one domain of each dimension) answers for its patch by its closest-point normal: a point on the slab's top,
// just inside the sphere, has the sphere's patch, of lower priority, near it only if the sphere is surface 0.
TEST(ThinFeatureGeometry, sphereAndSlab_sphereAnswersForItsPatch)
{
  const std::unique_ptr<MeshFacetedSurface> slab = build_faceted_slab(zAxis, xAxis, 0., 0.2, 1., std::nullopt);
  slab->set_minimum_query_padding(searchDistance);
  slab->prepare_to_compute(0., BoundingBox(stk::math::Vector3d(-0.5, -0.5, 0.), stk::math::Vector3d(0.5, 0.5, 0.3)), 0.);
  const Sphere sphere(stk::math::Vector3d(0., 0., 0.72), 0.5); // its bottom at z = 0.22

  DomainInfoBuilder builder(3);
  add_domains_of_surface(builder, 0, sphere);
  add_domains_of_surface(builder, 1, *slab);
  const DomainInfo info = builder.build();
  const std::vector<const Surface *> surfaces{&sphere, slab.get()};

  const stk::math::Vector3d onSlabTop(0., 0., 0.2);
  const DomainsOfPoint slabPatch = patch_of_point_on_surface(info, 1, *slab, onSlabTop);
  const auto nearest = nearest_geometry_with_priority_over(surfaces, info, slabPatch, onSlabTop, searchDistance);
  ASSERT_TRUE(nearest.has_value());
  EXPECT_EQ(DomainsOfPoint({info.domain_of_surface_with_dimension(0, 2)}, 1), nearest->domains);
  EXPECT_NEAR(0.22, nearest->local.location()[2], 1.e-12);

  const stk::math::Vector3d onSphereBottom(0., 0., 0.22);
  const DomainsOfPoint spherePatch({info.domain_of_surface_with_dimension(0, 2)}, 1);
  const auto sphereGeometry = geometry_of_point_on_surfaces(surfaces, info, spherePatch, onSphereBottom, searchDistance);
  ASSERT_TRUE(sphereGeometry.has_value());
  EXPECT_NEAR(0.02, sphereGeometry->local.distance_to(onSlabTop), 1.e-12);
  EXPECT_FALSE(nearest_geometry_with_priority_over(surfaces, info, spherePatch, onSphereBottom, searchDistance).has_value());
}

}
