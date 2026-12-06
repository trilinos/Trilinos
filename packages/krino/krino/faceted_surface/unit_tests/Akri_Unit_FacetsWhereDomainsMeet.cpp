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
#include <Akri_FacetMeshChecks.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_Unit_MatingFacetedSurfaces.hpp>

#include <stk_util/environment/RuntimeWarning.hpp>
#include <stk_util/parallel/Parallel.hpp>

#include <algorithm>
#include <array>
#include <memory>
#include <vector>

namespace krino
{

namespace
{

const Cuboid cuboidOfMeetingHalves(stk::math::Vector3d(0.03, -0.02, 0.05), stk::math::Vector3d(1.0, 0.7, 0.8), stk::math::Vector3d(0.3, 0.5, 0.2));

// The labels of the surfaces' facets, which they build when first prepared.
std::vector<std::vector<int>> labels_of_meeting_surfaces(const std::vector<MeshFacetedSurface *> & surfaces)
{
  const BoundingBox queryBox(stk::math::Vector3d(-2, -2, -2), stk::math::Vector3d(2, 2, 2));
  std::vector<const FacetMesh *> meshes;
  for (auto * surface : surfaces)
  {
    surface->prepare_to_compute(0., queryBox, 0.);
    meshes.push_back(&surface->facet_mesh());
  }
  return label_facets_by_meeting_mesh(meshes);
}

// The owned facets with each label, as (label, facet) pairs in facet order.
std::vector<std::pair<int, unsigned>> labeled_facets(const std::vector<int> & labels)
{
  std::vector<std::pair<int, unsigned>> result;
  for (unsigned f = 0; f < labels.size(); ++f)
    if (labels[f] != -1) result.emplace_back(labels[f], f);
  return result;
}

bool is_processor_0() { return 0 == stk::parallel_machine_rank(MPI_COMM_WORLD); }

void prepare_surfaces(const std::vector<MeshFacetedSurface *> & surfaces)
{
  const BoundingBox queryBox(stk::math::Vector3d(-2, -2, -2), stk::math::Vector3d(2, 2, 2));
  for (auto * surface : surfaces)
    surface->prepare_to_compute(0., queryBox, 0.);
}

// The vertices of the middle face of the cuboid, where its halves meet, as mating_halves_of_cuboid makes them.
std::vector<stk::math::Vector3d> middle_face_vertices(const Cuboid & cuboid)
{
  std::vector<stk::math::Vector3d> middle;
  for (unsigned i = 0; i < 4; ++i)
    middle.push_back(0.5 * (cuboid.vertex_location(i) + cuboid.vertex_location(4 + i)));
  return middle;
}

bool is_one_of(const stk::math::Vector3d & x, const std::vector<stk::math::Vector3d> & points)
{
  return std::find(points.begin(), points.end(), x) != points.end();
}

size_t num_feature_edges_between(const FacetMeshSharpFeatures & features, const std::vector<stk::math::Vector3d> & points)
{
  return std::count_if(features.edges.begin(), features.edges.end(),
      [&](const FacetMeshSharpFeatures::Edge & edge)
      { return is_one_of(edge.coords[0], points) && is_one_of(edge.coords[1], points); });
}

} // namespace

// The halves of the cuboid meet at the middle face, where each has the 2 triangles of the other: those
// are labeled with the other half, and every other facet meets elsewhere (-1).  Processor 0 owns them.
TEST(FacetsWhereDomainsMeet, halvesOfCuboidWithMatchingMiddleFaces_middleFacetsLabeledWithTheOtherHalf)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  const auto labels = labels_of_meeting_surfaces({halves[0].get(), halves[1].get()});
  ASSERT_EQ(2u, labels.size());
  if (!is_processor_0()) return;
  // mating_box_facets: facets 0 and 1 are a half's bottom face, 2 and 3 its top.
  EXPECT_EQ((std::vector<std::pair<int, unsigned>>{{1, 2}, {1, 3}}), labeled_facets(labels[0]));
  EXPECT_EQ((std::vector<std::pair<int, unsigned>>{{0, 0}, {0, 1}}), labeled_facets(labels[1]));
}

// The same with the halves' facets on different processors (the first and the last).
TEST(FacetsWhereDomainsMeet, halvesOfCuboidOnDifferentProcessors_middleFacetsLabeledWithTheOtherHalf)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true, true);
  const auto labels = labels_of_meeting_surfaces({halves[0].get(), halves[1].get()});
  const int rank = stk::parallel_machine_rank(MPI_COMM_WORLD);
  if (rank == 0)
  {
    EXPECT_EQ((std::vector<std::pair<int, unsigned>>{{1, 2}, {1, 3}}), labeled_facets(labels[0]));
  }
  if (rank == stk::parallel_machine_size(MPI_COMM_WORLD) - 1)
  {
    EXPECT_EQ((std::vector<std::pair<int, unsigned>>{{0, 0}, {0, 1}}), labeled_facets(labels[1]));
  }
}

// Halves that split the middle face along different diagonals coincide there without sharing facets, so
// no facet is labeled: the domains are found to meet only at exactly shared facets.
TEST(FacetsWhereDomainsMeet, halvesOfCuboidWithoutMatchingMiddleFaces_noFacetLabeled)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, false);
  const auto labels = labels_of_meeting_surfaces({halves[0].get(), halves[1].get()});
  for (auto & meshLabels : labels)
    EXPECT_TRUE(labeled_facets(meshLabels).empty());
}

// In 2D, the halves of the rectangle meet at the middle segment.
TEST(FacetsWhereDomainsMeet, halvesOfRectangle_middleSegmentLabeledWithTheOtherHalf)
{
  const auto halves = mating_halves_of_rectangle(stk::math::Vector3d(0.03, -0.02, 0.), {{1.0, 0.7}}, 0.3, true);
  const auto labels = labels_of_meeting_surfaces({halves[0].get(), halves[1].get()});
  if (!is_processor_0()) return;
  // The bottom half's segment 2 goes from the middle right to the middle left; the top half's segment 0 back.
  EXPECT_EQ((std::vector<std::pair<int, unsigned>>{{1, 2}}), labeled_facets(labels[0]));
  EXPECT_EQ((std::vector<std::pair<int, unsigned>>{{0, 0}}), labeled_facets(labels[1]));
}

// A third surface with the top half's facets makes three facets coincide at the middle face: an error on
// every processor.
TEST(FacetsWhereDomainsMeet, threeSurfacesWithCoincidentFacets_throws)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  const auto copyOfTop = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  EXPECT_ANY_THROW(labels_of_meeting_surfaces({halves[0].get(), halves[1].get(), copyOfTop[1].get()}));
}

// Two coincident facets of one surface are an error, whether or not another surface is there.
TEST(FacetsWhereDomainsMeet, twoCoincidentFacetsOfOneSurface_throws)
{
  const bool ownsFacets = is_processor_0();
  const std::vector<stk::math::Vector3d> vertices{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
  const std::vector<std::array<unsigned, 3>> facets = ownsFacets ?
      std::vector<std::array<unsigned, 3>>{{{0, 1, 2}}, {{0, 2, 1}}} : std::vector<std::array<unsigned, 3>>{};
  MeshFacetedSurface surface(MPI_COMM_WORLD, 3, vertices, facets);
  EXPECT_ANY_THROW(labels_of_meeting_surfaces({&surface}));
}

// Two surfaces with the same facets in the same orientation overlap rather than meet: their facets are
// labeled with each other, with a warning.
TEST(FacetsWhereDomainsMeet, surfacesWithTheSameFacetsInTheSameOrientation_labeledWithAWarning)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  const auto copyOfBottom = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  const unsigned numWarningsBefore = stk::get_warning_count();
  const auto labels = labels_of_meeting_surfaces({halves[0].get(), copyOfBottom[0].get()});
  EXPECT_LT(numWarningsBefore, stk::get_warning_count());
  if (!is_processor_0()) return;
  EXPECT_EQ(12u, labeled_facets(labels[0]).size());
  EXPECT_EQ(12u, labeled_facets(labels[1]).size());
}

// Without a feature angle, the sharp features of mating halves that respect where their domains meet
// are the 4 edges around the middle face, where each half's facets go from meeting the other half to
// meeting elsewhere, with no corners, as only the topology is respected.  The query box covers the cuboid,
// so every processor has them all.
TEST(FacetsWhereDomainsMeet, matingHalvesRespectingWhereDomainsMeet_middleFaceEdgesAreFeatures)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true, true);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  for (auto & half : halves)
  {
    EXPECT_TRUE(half->has_edges());
    EXPECT_TRUE(half->has_corners());
  }
  prepare_surfaces({halves[0].get(), halves[1].get()});

  const auto middle = middle_face_vertices(cuboidOfMeetingHalves);
  for (auto & half : halves)
  {
    EXPECT_EQ(4u, half->local_sharp_features().edges.size());
    EXPECT_EQ(4u, num_feature_edges_between(half->local_sharp_features(), middle));
    EXPECT_TRUE(half->local_sharp_features().corners.empty());
  }
}

// A surface that leaves its group, by joining another or being destroyed, is no longer in it: the other half, alone
// in its group, meets only elsewhere and has no features where domains meet; grouped again, the halves have them.
TEST(FacetsWhereDomainsMeet, matingHalvesLeavingTheirGroup_noLongerMeet)
{
  auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true, true);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get()});
  prepare_surfaces({halves[1].get()});
  EXPECT_TRUE(halves[1]->local_sharp_features().edges.empty());

  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  prepare_surfaces({halves[0].get(), halves[1].get()});
  for (auto & half : halves)
    EXPECT_EQ(4u, half->local_sharp_features().edges.size());

  halves[1].reset();
  prepare_surfaces({halves[0].get()});
  EXPECT_TRUE(halves[0]->local_sharp_features().edges.empty());
}

// Without a feature angle, the features where the domains meet are reported for cutting: a triangle across
// one of the middle face's edges, at its midpoint, is crossed by it; a tet around a corner of the middle face
// has no corner, as the junction only turns there.
TEST(FacetsWhereDomainsMeet, matingHalvesRespectingWhereDomainsMeet_featuresReportedForCutting)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  prepare_surfaces({halves[0].get(), halves[1].get()});

  const auto middle = middle_face_vertices(cuboidOfMeetingHalves);
  constexpr double r = 0.01;
  const stk::math::Vector3d & corner = middle[0];
  const std::array<stk::math::Vector3d, 4> tetAroundCorner{{corner + stk::math::Vector3d(r, r, r),
      corner + stk::math::Vector3d(r, -r, -r),
      corner + stk::math::Vector3d(-r, r, -r),
      corner + stk::math::Vector3d(-r, -r, r)}};
  const stk::math::Vector3d edgeMidpoint = 0.5 * (middle[0] + middle[1]);
  const stk::math::Vector3d edgeDir = (middle[1] - middle[0]).unit_vector();
  stk::math::Vector3d across = Cross(edgeDir, stk::math::Vector3d(0., 0., 1.));
  if (across.length() < 0.1) across = Cross(edgeDir, stk::math::Vector3d(1., 0., 0.));
  across = across.unit_vector();
  const stk::math::Vector3d third = Cross(edgeDir, across).unit_vector();
  const std::array<stk::math::Vector3d, 3> triAcrossEdge{{edgeMidpoint + r * across + r * third,
      edgeMidpoint - r * across + r * third,
      edgeMidpoint - r * third}};

  for (auto & half : halves)
  {
    std::vector<stk::math::Vector3d> intParamCoords;
    half->fill_tetrahedon_intersection_parametric_coordinates(tetAroundCorner, intParamCoords);
    EXPECT_TRUE(intParamCoords.empty());
    half->fill_triangle_intersection_parametric_coordinates(triAcrossEdge, intParamCoords);
    EXPECT_EQ(1u, intParamCoords.size());
  }
}

// With a feature angle as well, the features where the domains meet are unioned with the sharp ones:
// here the edges and corners of each half, as the middle face's edges are also sharp.
TEST(FacetsWhereDomainsMeet, matingHalvesRespectingWhereDomainsMeetWithFeatureAngle_alsoSharpFeatures)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  for (auto & half : halves)
    half->set_sharp_feature_angle(135.);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  prepare_surfaces({halves[0].get(), halves[1].get()});

  for (auto & half : halves)
  {
    EXPECT_EQ(12u, half->local_sharp_features().edges.size());
    EXPECT_EQ(8u, half->local_sharp_features().corners.size());
  }
}

// In 2D the ends of the middle segment, where each half goes from meeting the other to meeting
// elsewhere, are the only corners without a feature angle.
TEST(FacetsWhereDomainsMeet, matingHalvesOfRectangleRespectingWhereDomainsMeet_endsOfMiddleSegmentAreCorners)
{
  const stk::math::Vector3d center(0.03, -0.02, 0.);
  const std::array<double, 2> dimensions{{1.0, 0.7}};
  const double angle = 0.3;
  const auto halves = mating_halves_of_rectangle(center, dimensions, angle, true);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  EXPECT_FALSE(halves[0]->has_edges());
  EXPECT_TRUE(halves[0]->has_corners());
  prepare_surfaces({halves[0].get(), halves[1].get()});

  const std::vector<stk::math::Vector3d> middleEnds{
      mating_rectangle_point(center, dimensions, angle, -1., 0.), mating_rectangle_point(center, dimensions, angle, 1., 0.)};
  for (auto & half : halves)
  {
    const auto & corners = half->local_sharp_features().corners;
    ASSERT_EQ(2u, corners.size());
    for (auto & corner : corners)
      EXPECT_TRUE(is_one_of(corner.coords, middleEnds));
  }
}

// Halves without matching middle facets do not meet, so they have no features without a feature angle.
TEST(FacetsWhereDomainsMeet, halvesWithoutMatchingMiddleFacesRespectingWhereDomainsMeet_noFeatures)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, false);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  prepare_surfaces({halves[0].get(), halves[1].get()});
  for (auto & half : halves)
  {
    EXPECT_TRUE(half->local_sharp_features().edges.empty());
    EXPECT_TRUE(half->local_sharp_features().corners.empty());
  }
}

// Giving one half new facets relabels both at the next preparation: here the bottom half moved down a
// little, so that the halves no longer meet.
TEST(FacetsWhereDomainsMeet, matingHalvesGivenNewFacets_relabeled)
{
  const auto halves = mating_halves_of_cuboid(cuboidOfMeetingHalves, true);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  prepare_surfaces({halves[0].get(), halves[1].get()});
  EXPECT_EQ(4u, halves[1]->local_sharp_features().edges.size());

  const stk::math::Vector3d shift(0., 0., -1.e-3);
  const auto middle = middle_face_vertices(cuboidOfMeetingHalves);
  FacetMesh::VertexIdsAndCoords vertexIdsAndCoords;
  FacetMesh::FacetVertexIds facetVertexIds;
  if (is_processor_0())
  {
    for (unsigned i = 0; i < 4; ++i)
      vertexIdsAndCoords.emplace_back(i + 1, cuboidOfMeetingHalves.vertex_location(i) + shift);
    for (unsigned i = 0; i < 4; ++i)
      vertexIdsAndCoords.emplace_back(i + 5, middle[i] + shift);
    for (auto & facet : mating_box_facets())
      facetVertexIds.push_back({{facet[0] + 1, facet[1] + 1, facet[2] + 1}});
  }
  halves[0]->set_facets(vertexIdsAndCoords, facetVertexIds);
  prepare_surfaces({halves[0].get(), halves[1].get()});
  for (auto & half : halves)
    EXPECT_TRUE(half->local_sharp_features().edges.empty());
}

// The facets of a surface without shared vertices have no topology to find features with.
TEST(FacetsWhereDomainsMeet, unconnectedSurfaceRespectingWhereDomainsMeet_throws)
{
  const std::vector<stk::math::Vector3d> facetVertexCoords{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
  MeshFacetedSurface unconnected(MPI_COMM_WORLD, 3, facetVertexCoords);
  EXPECT_ANY_THROW(MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({&unconnected}));
}

} // namespace krino
