// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_FacetMesh.hpp>
#include <Akri_FacetMeshChecks.hpp>
#include <Akri_FacetMeshDomains.hpp>

#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <numbers>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace krino
{

namespace
{

struct DomainsTestSurface
{
  unsigned dim;
  std::vector<stk::math::Vector3d> vertices;
  std::vector<std::array<unsigned, 3>> facets;
};

// The facets for which isOwnedHere(i), in reverse order if reverseFacets, with vertex ids from 1, or from the number
// of vertices down if reverseIds.
FacetMesh build_domains_test_mesh_owned_by(const DomainsTestSurface & surface,
    const std::function<bool(size_t)> & isOwnedHere,
    const bool reverseFacets = false,
    const bool reverseIds = false)
{
  auto id_of = [&](const unsigned v) -> FacetVertexId
  { return reverseIds ? FacetVertexId(surface.vertices.size() - v) : FacetVertexId(v + 1); };
  FacetMesh::VertexIdsAndCoords vertexIdsAndCoords;
  FacetMesh::FacetVertexIds facetVertexIds;
  std::set<unsigned> usedVertices;
  for (size_t n = 0; n < surface.facets.size(); ++n)
  {
    const size_t i = reverseFacets ? surface.facets.size() - 1 - n : n;
    if (!isOwnedHere(i)) continue;
    const auto & f = surface.facets[i];
    facetVertexIds.push_back({{id_of(f[0]), id_of(f[1]), (surface.dim == 3) ? id_of(f[2]) : 0u}});
    for (unsigned k = 0; k < surface.dim; ++k)
      usedVertices.insert(f[k]);
  }
  for (unsigned v : usedVertices)
    vertexIdsAndCoords.emplace_back(id_of(v), surface.vertices[v]);
  FacetMesh mesh(MPI_COMM_WORLD, surface.dim);
  mesh.set_owned_facets(vertexIdsAndCoords, facetVertexIds);
  return mesh;
}

// The facets with index i such that (i + shift) % numProcs == rank, as above.
FacetMesh build_domains_test_mesh(const DomainsTestSurface & surface,
    const int shift = 0,
    const bool reverseFacets = false,
    const bool reverseIds = false)
{
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  return build_domains_test_mesh_owned_by(
      surface, [&](const size_t i) { return int((i + shift) % numProcs) == me; }, reverseFacets, reverseIds);
}

// Every facet on processor 0, none on the others.
FacetMesh build_domains_test_mesh_on_processor_0(const DomainsTestSurface & surface)
{
  const bool isProc0 = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  return build_domains_test_mesh_owned_by(surface, [&](const size_t) { return isProc0; });
}

double cos_of_degrees_for_domains(const double degrees) { return std::cos(degrees * std::numbers::pi / 180.); }

FacetMeshDomains domains_of(const FacetMesh & mesh, const bool withFeatures)
{
  const FacetMeshSharpFeatures features = withFeatures ?
      find_sharp_features_by_vertex_ids(mesh, cos_of_degrees_for_domains(135.)) :
      FacetMeshSharpFeatures{};
  return build_facet_mesh_domains(mesh, features);
}

// An axis-aligned box from lo to hi, as 12 outward triangles, appended to the surface.
void append_box(DomainsTestSurface & surface, const stk::math::Vector3d & lo, const stk::math::Vector3d & hi)
{
  const unsigned first = surface.vertices.size();
  for (unsigned v = 0; v < 8; ++v)
    surface.vertices.emplace_back((v & 1) ? hi[0] : lo[0], (v & 2) ? hi[1] : lo[1], (v & 4) ? hi[2] : lo[2]);
  const std::array<std::array<unsigned, 4>, 6> quads{{{{0, 4, 6, 2}}, {{1, 3, 7, 5}}, {{0, 1, 5, 4}}, {{2, 6, 7, 3}},
      {{0, 2, 3, 1}}, {{4, 5, 7, 6}}}};
  for (auto & q : quads)
  {
    surface.facets.push_back({{first + q[0], first + q[1], first + q[2]}});
    surface.facets.push_back({{first + q[0], first + q[2], first + q[3]}});
  }
}

DomainsTestSurface unit_cube()
{
  DomainsTestSurface surface{3, {}, {}};
  append_box(surface, stk::math::Vector3d(0., 0., 0.), stk::math::Vector3d(1., 1., 1.));
  return surface;
}

// A closed cylinder of radius 1 and height 1 around the z axis, with n sides and each cap a fan about its centre.
DomainsTestSurface cylinder(const unsigned n)
{
  DomainsTestSurface surface{3, {}, {}};
  for (unsigned k = 0; k < 2; ++k)
    for (unsigned i = 0; i < n; ++i)
    {
      const double angle = 2. * std::numbers::pi * i / n;
      surface.vertices.emplace_back(std::cos(angle), std::sin(angle), double(k));
    }
  const unsigned bottomCentre = surface.vertices.size();
  surface.vertices.emplace_back(0., 0., 0.);
  const unsigned topCentre = surface.vertices.size();
  surface.vertices.emplace_back(0., 0., 1.);
  for (unsigned i = 0; i < n; ++i)
  {
    const unsigned j = (i + 1) % n;
    surface.facets.push_back({{i, j, n + j}});
    surface.facets.push_back({{i, n + j, n + i}});
    surface.facets.push_back({{bottomCentre, j, i}});
    surface.facets.push_back({{topCentre, n + i, n + j}});
  }
  return surface;
}

// The unit square as 8 segments, 2 per side, counterclockwise.
DomainsTestSurface unit_square_2d()
{
  DomainsTestSurface surface{2, {}, {}};
  const std::vector<std::array<double, 2>> points{{{0., 0.}}, {{0.5, 0.}}, {{1., 0.}}, {{1., 0.5}}, {{1., 1.}},
      {{0.5, 1.}}, {{0., 1.}}, {{0., 0.5}}};
  for (auto & p : points)
    surface.vertices.emplace_back(p[0], p[1], 0.);
  for (unsigned i = 0; i < 8; ++i)
    surface.facets.push_back({{i, (i + 1) % 8, 0}});
  return surface;
}

// A circle of radius 1 as n segments, counterclockwise.
DomainsTestSurface circle_2d(const unsigned n)
{
  DomainsTestSurface surface{2, {}, {}};
  for (unsigned i = 0; i < n; ++i)
  {
    const double angle = 2. * std::numbers::pi * i / n;
    surface.vertices.emplace_back(std::cos(angle), std::sin(angle), 0.);
  }
  for (unsigned i = 0; i < n; ++i)
    surface.facets.push_back({{i, (i + 1) % n, 0}});
  return surface;
}

// Three square fins of 2 triangles each, meeting at the edge from the origin to (0, 0, 1): a non-manifold edge.
DomainsTestSurface three_fins()
{
  DomainsTestSurface surface{3, {{0., 0., 0.}, {0., 0., 1.}}, {}};
  for (unsigned fin = 0; fin < 3; ++fin)
  {
    const double angle = 2. * std::numbers::pi * fin / 3;
    const unsigned first = surface.vertices.size();
    surface.vertices.emplace_back(std::cos(angle), std::sin(angle), 0.);
    surface.vertices.emplace_back(std::cos(angle), std::sin(angle), 1.);
    surface.facets.push_back({{0, first, first + 1}});
    surface.facets.push_back({{0, first + 1, 1}});
  }
  return surface;
}

using FindFeatures = std::function<FacetMeshSharpFeatures(const FacetMesh &)>;

FacetMeshSharpFeatures features_at_135_degrees(const FacetMesh & mesh)
{
  return find_sharp_features_by_vertex_ids(mesh, cos_of_degrees_for_domains(135.));
}

FacetMeshSharpFeatures features_of_topology_only(const FacetMesh & mesh)
{
  return find_sharp_features_by_vertex_ids(mesh, SharpFeatureCriteria{});
}

// Without a feature angle, with the facets on the x = 0 side of the unit cube meeting another domain (label 1) and
// the others meeting none (label 0).
FacetMeshSharpFeatures features_where_the_x0_side_meets_another_domain(const FacetMesh & mesh)
{
  SharpFeatureCriteria criteria;
  for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
    criteria.meetingLabels.push_back((mesh.facet_centroid(facet)[0] == 0.) ? 1 : 0);
  return find_sharp_features_by_vertex_ids(mesh, criteria);
}

// Given features of a surface, reported on processor 0 only (as each feature must be reported by one processor).
FindFeatures given_features(const DomainsTestSurface & surface,
    const std::vector<std::array<unsigned, 2>> & edges,
    const std::vector<unsigned> & corners)
{
  return [=](const FacetMesh & /*mesh*/)
  {
    FacetMeshSharpFeatures features;
    if (0 != stk::parallel_machine_rank(MPI_COMM_WORLD)) return features;
    for (auto & edge : edges)
    {
      const unsigned lo = std::min(edge[0], edge[1]);
      const unsigned hi = std::max(edge[0], edge[1]);
      FacetMeshSharpFeatures::Edge featureEdge;
      featureEdge.vertexIds = {{lo + 1u, hi + 1u}};
      featureEdge.coords = {{surface.vertices[lo], surface.vertices[hi]}};
      features.edges.push_back(featureEdge);
    }
    for (const unsigned corner : corners)
    {
      FacetMeshSharpFeatures::Corner featureCorner;
      featureCorner.vertexId = corner + 1u;
      featureCorner.coords = surface.vertices[corner];
      features.corners.push_back(featureCorner);
    }
    return features;
  };
}

void expect_same_domains(const FacetMeshDomains & expected, const FacetMeshDomains & actual)
{
  ASSERT_EQ(expected.domains.size(), actual.domains.size());
  EXPECT_EQ(expected.num_patches(), actual.num_patches());
  EXPECT_EQ(expected.num_curves(), actual.num_curves());
  for (size_t i = 0; i < expected.domains.size(); ++i)
  {
    EXPECT_EQ(expected.domains[i].dimension, actual.domains[i].dimension) << "domain " << i;
    EXPECT_EQ(expected.domains[i].priorityKey, actual.domains[i].priorityKey) << "domain " << i;
    EXPECT_EQ(expected.domains[i].boundedDomains, actual.domains[i].boundedDomains) << "domain " << i;
  }
}

// The patch of every facet on any processor, by its centroid.
std::map<std::array<double, 3>, int> global_patches_by_centroid(const FacetMesh & mesh, const FacetMeshDomains & domains)
{
  struct CentroidPatch
  {
    std::array<double, 3> centroid;
    int patch;
  };
  std::vector<CentroidPatch> local;
  for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
  {
    const stk::math::Vector3d c = mesh.facet_centroid(facet);
    local.push_back({{{c[0], c[1], c[2]}}, domains.ownedFacetPatches[facet]});
  }
  std::vector<CentroidPatch> global;
  stk::parallel_vector_concat(MPI_COMM_WORLD, local, global);
  std::map<std::array<double, 3>, int> patches;
  for (auto & entry : global)
    patches[entry.centroid] = entry.patch;
  return patches;
}

size_t num_bounded_of_dimension(const FacetMeshDomains & domains, const int domain, const int dimension)
{
  size_t count = 0;
  for (const int bounded : domains.domains[domain].boundedDomains)
    if (domains.domains[bounded].dimension == dimension) ++count;
  return count;
}

void expect_priority_order(const FacetMeshDomains & domains)
{
  for (size_t i = 1; i < domains.domains.size(); ++i)
  {
    const auto & a = domains.domains[i - 1];
    const auto & b = domains.domains[i];
    if (a.dimension == b.dimension)
    {
      EXPECT_LE(a.priorityKey, b.priorityKey) << "domain " << i;
    }
    else
    {
      EXPECT_GT(a.dimension, b.dimension) << "domain " << i;
    }
  }
}

} // namespace

TEST(FacetMeshDomains, cube_sixPatchesTwelveCurvesEightCorners)
{
  const FacetMesh mesh = build_domains_test_mesh(unit_cube());
  const FacetMeshDomains domains = domains_of(mesh, true);
  ASSERT_EQ(6u, domains.num_patches());
  ASSERT_EQ(12u, domains.num_curves());
  ASSERT_EQ(8u, domains.num_corners());
  expect_priority_order(domains);
  for (size_t c = 0; c < 12; ++c)
  {
    const int curve = domains.curve_domain(c);
    EXPECT_EQ(1, domains.domains[curve].dimension);
    EXPECT_EQ(2u, num_bounded_of_dimension(domains, curve, 2));
  }
  for (size_t c = 0; c < 8; ++c)
  {
    const int corner = domains.corner_domain(c);
    EXPECT_EQ(3u, num_bounded_of_dimension(domains, corner, 1));
    EXPECT_EQ(3u, num_bounded_of_dimension(domains, corner, 2));
  }
  // The corners are ordered by their coordinates, x first: the origin, then (0, 0, 1).
  EXPECT_EQ((FacetMeshDomains::PriorityKey{{0., 0., 0.}}), domains.domains[domains.corner_domain(0)].priorityKey);
  EXPECT_EQ((FacetMeshDomains::PriorityKey{{0., 0., 1.}}), domains.domains[domains.corner_domain(1)].priorityKey);

  // The two triangles of each side are one patch, and the sides are different patches.
  const auto patches = global_patches_by_centroid(mesh, domains);
  ASSERT_EQ(12u, patches.size());
  std::map<int, std::set<int>> patchesOfSide; // side by its axis and lo/hi
  for (auto & [c, patch] : patches)
  {
    for (int axis = 0; axis < 3; ++axis)
    {
      if (c[axis] == 0.) patchesOfSide[2 * axis].insert(patch);
      if (c[axis] == 1.) patchesOfSide[2 * axis + 1].insert(patch);
    }
  }
  std::set<int> allPatches;
  for (auto & [side, sidePatches] : patchesOfSide)
  {
    EXPECT_EQ(1u, sidePatches.size()) << "side " << side;
    allPatches.insert(*sidePatches.begin());
  }
  EXPECT_EQ(6u, allPatches.size());
}

TEST(FacetMeshDomains, cubeWithoutFeatures_onePatch)
{
  const FacetMesh mesh = build_domains_test_mesh(unit_cube());
  const FacetMeshDomains domains = domains_of(mesh, false);
  EXPECT_EQ(1u, domains.num_patches());
  EXPECT_EQ(0u, domains.num_curves());
  EXPECT_EQ(0u, domains.num_corners());
  for (const int patch : domains.ownedFacetPatches)
    EXPECT_EQ(0, patch);
}

TEST(FacetMeshDomains, twoBoxesWithoutFeatures_onePatchEach_lowerFirst)
{
  DomainsTestSurface surface{3, {}, {}};
  append_box(surface, stk::math::Vector3d(2., 0., 0.), stk::math::Vector3d(3., 1., 1.));
  append_box(surface, stk::math::Vector3d(0., 0., 0.), stk::math::Vector3d(1., 1., 1.));
  const FacetMesh mesh = build_domains_test_mesh(surface);
  const FacetMeshDomains domains = domains_of(mesh, false);
  ASSERT_EQ(2u, domains.num_patches());
  EXPECT_EQ((FacetMeshDomains::PriorityKey{{0., 0., 0.}}), domains.domains[0].priorityKey);
  EXPECT_EQ((FacetMeshDomains::PriorityKey{{2., 0., 0.}}), domains.domains[1].priorityKey);
  for (auto & [c, patch] : global_patches_by_centroid(mesh, domains))
    EXPECT_EQ((c[0] < 1.5) ? 0 : 1, patch);
}

TEST(FacetMeshDomains, cylinder_threePatchesTwoClosedCurvesNoCorners)
{
  const FacetMesh mesh = build_domains_test_mesh(cylinder(16));
  const FacetMeshDomains domains = domains_of(mesh, true);
  ASSERT_EQ(3u, domains.num_patches());
  ASSERT_EQ(2u, domains.num_curves());
  EXPECT_EQ(0u, domains.num_corners());
  for (size_t c = 0; c < 2; ++c)
    EXPECT_EQ(2u, num_bounded_of_dimension(domains, domains.curve_domain(c), 2));
  EXPECT_EQ(32u, stk::get_global_sum(MPI_COMM_WORLD, domains.curveOfFeatureEdge.size()));
}

TEST(FacetMeshDomains, cube_curveOfEachFeatureEdgeReportedHere_onlyThose)
{
  const FacetMesh mesh = build_domains_test_mesh(unit_cube());
  const FacetMeshSharpFeatures features = find_sharp_features_by_vertex_ids(mesh, cos_of_degrees_for_domains(135.));
  const FacetMeshDomains domains = build_facet_mesh_domains(mesh, features);
  ASSERT_EQ(features.edges.size(), domains.curveOfFeatureEdge.size());
  for (auto & edge : features.edges)
  {
    ASSERT_EQ(1u, domains.curveOfFeatureEdge.count(edge.vertexIds));
    EXPECT_LT(domains.curveOfFeatureEdge.at(edge.vertexIds), 12);
  }
  EXPECT_EQ(12u, stk::get_global_sum(MPI_COMM_WORLD, domains.curveOfFeatureEdge.size()));
  EXPECT_EQ(8u, domains.cornerOfVertex.size());
}

TEST(FacetMeshDomains, square2d_fourPatchesFourCorners)
{
  const FacetMesh mesh = build_domains_test_mesh(unit_square_2d());
  const FacetMeshDomains domains = domains_of(mesh, true);
  ASSERT_EQ(4u, domains.num_patches());
  EXPECT_EQ(0u, domains.num_curves());
  ASSERT_EQ(4u, domains.num_corners());
  expect_priority_order(domains);
  for (size_t c = 0; c < 4; ++c)
    EXPECT_EQ(2u, num_bounded_of_dimension(domains, domains.corner_domain(c), 1));
  // Each side's two segments are one patch.
  std::map<int, std::set<int>> patchesOfSide;
  for (auto & [c, patch] : global_patches_by_centroid(mesh, domains))
  {
    const int side = (c[1] == 0.) ? 0 : (c[0] == 1.) ? 1 : (c[1] == 1.) ? 2 : 3;
    patchesOfSide[side].insert(patch);
  }
  for (auto & [side, sidePatches] : patchesOfSide)
    EXPECT_EQ(1u, sidePatches.size()) << "side " << side;
}

TEST(FacetMeshDomains, otherFacetLayoutsAndVertexIds_sameDomains)
{
  const DomainsTestSurface surface = cylinder(12);
  const FacetMesh mesh = build_domains_test_mesh(surface);
  const FacetMeshDomains domains = domains_of(mesh, true);
  const auto patches = global_patches_by_centroid(mesh, domains);
  for (const int shift : {1, 2})
  {
    const FacetMesh otherMesh = build_domains_test_mesh(surface, shift, true, true);
    const FacetMeshDomains otherDomains = domains_of(otherMesh, true);
    expect_same_domains(domains, otherDomains);
    EXPECT_EQ(patches, global_patches_by_centroid(otherMesh, otherDomains));
  }
}

// A patch ends where the domain its facets meet changes, as at the edges of the cube's x = 0 side, which meets another
// domain: without a feature angle those edges are one closed curve, with no corner, between two patches.
TEST(FacetMeshDomains, cubeWithOneSideMeetingAnotherDomain_twoPatchesOneClosedCurve)
{
  const FacetMesh mesh = build_domains_test_mesh(unit_cube());
  const FacetMeshDomains domains =
      build_facet_mesh_domains(mesh, features_where_the_x0_side_meets_another_domain(mesh));
  ASSERT_EQ(2u, domains.num_patches());
  ASSERT_EQ(1u, domains.num_curves());
  EXPECT_EQ(0u, domains.num_corners());
  EXPECT_EQ((std::vector<int>{0, 1}), domains.domains[domains.curve_domain(0)].boundedDomains);
  // Both patches have the origin as lowest vertex; the x = 0 side has the lower centroid.
  for (auto & [c, patch] : global_patches_by_centroid(mesh, domains))
    EXPECT_EQ((c[0] == 0.) ? 0 : 1, patch);
}

// The edges around the cube's x = 0 side, with a corner at the origin only (a teardrop): one curve, which starts and
// ends at the corner.
TEST(FacetMeshDomains, closedCurveWithOneCorner_oneCurveBoundingTheCorner)
{
  const DomainsTestSurface surface = unit_cube();
  const FacetMesh mesh = build_domains_test_mesh(surface);
  const FacetMeshDomains domains = build_facet_mesh_domains(
      mesh, given_features(surface, {{{0, 2}}, {{2, 6}}, {{6, 4}}, {{4, 0}}}, {0})(mesh));
  ASSERT_EQ(2u, domains.num_patches());
  ASSERT_EQ(1u, domains.num_curves());
  ASSERT_EQ(1u, domains.num_corners());
  EXPECT_EQ((std::vector<int>{0, 1}), domains.domains[domains.curve_domain(0)].boundedDomains);
  EXPECT_EQ((std::vector<int>{0, 1, domains.curve_domain(0)}),
      domains.domains[domains.corner_domain(0)].boundedDomains);
}

// Curves join only where two feature edges meet: three feature edges at the origin, which is not reported as a corner,
// are three curves.  They do not split the cube's surface.
TEST(FacetMeshDomains, threeFeatureEdgesAtAVertexThatIsNotACorner_threeCurves)
{
  const DomainsTestSurface surface = unit_cube();
  const FacetMesh mesh = build_domains_test_mesh(surface);
  const FacetMeshDomains domains =
      build_facet_mesh_domains(mesh, given_features(surface, {{{0, 1}}, {{0, 2}}, {{0, 4}}}, {})(mesh));
  EXPECT_EQ(1u, domains.num_patches());
  ASSERT_EQ(3u, domains.num_curves());
  EXPECT_EQ(0u, domains.num_corners());
  for (size_t c = 0; c < 3; ++c)
    EXPECT_EQ((std::vector<int>{0}), domains.domains[domains.curve_domain(c)].boundedDomains) << "curve " << c;
}

// Three fins meeting at a non-manifold edge: one patch without features; with the features of the topology, the edge
// is a curve between corners at its ends, bounding the three fins' patches.
TEST(FacetMeshDomains, threeFinsAtANonManifoldEdge_onePatchOrThreeWithTheTopology)
{
  const FacetMesh mesh = build_domains_test_mesh(three_fins());
  const FacetMeshDomains withoutFeatures = build_facet_mesh_domains(mesh, FacetMeshSharpFeatures{});
  EXPECT_EQ(1u, withoutFeatures.num_patches());

  const FacetMeshDomains domains = build_facet_mesh_domains(mesh, features_of_topology_only(mesh));
  ASSERT_EQ(3u, domains.num_patches());
  ASSERT_EQ(1u, domains.num_curves());
  ASSERT_EQ(2u, domains.num_corners());
  EXPECT_EQ((std::vector<int>{0, 1, 2}), domains.domains[domains.curve_domain(0)].boundedDomains);
  for (size_t c = 0; c < 2; ++c)
    EXPECT_EQ((std::vector<int>{0, 1, 2, domains.curve_domain(0)}),
        domains.domains[domains.corner_domain(c)].boundedDomains)
        << "corner " << c;
}

TEST(FacetMeshDomains, circle2d_onePatchNoCorners)
{
  const FacetMesh mesh = build_domains_test_mesh(circle_2d(16));
  const FacetMeshDomains domains = domains_of(mesh, true);
  EXPECT_EQ(1u, domains.num_patches());
  EXPECT_EQ(0u, domains.num_curves());
  EXPECT_EQ(0u, domains.num_corners());
}

// The domains depend only on the surface: split across the processors they are the domains of the surface on one
// processor, with the others empty, which are the same for any number of processors.
TEST(FacetMeshDomains, splitAcrossProcessors_sameDomainsAsOnProcessor0)
{
  const std::vector<std::pair<DomainsTestSurface, FindFeatures>> cases{
      {unit_cube(), features_at_135_degrees},
      {unit_cube(), features_where_the_x0_side_meets_another_domain},
      {cylinder(12), features_at_135_degrees},
      {three_fins(), features_of_topology_only},
      {unit_square_2d(), features_at_135_degrees},
      {circle_2d(16), features_at_135_degrees}};
  for (size_t i = 0; i < cases.size(); ++i)
  {
    SCOPED_TRACE("case " + std::to_string(i));
    const auto & [surface, findFeatures] = cases[i];
    const FacetMesh onProc0 = build_domains_test_mesh_on_processor_0(surface);
    const FacetMesh split = build_domains_test_mesh(surface);
    const FacetMeshDomains domainsOnProc0 = build_facet_mesh_domains(onProc0, findFeatures(onProc0));
    const FacetMeshDomains splitDomains = build_facet_mesh_domains(split, findFeatures(split));
    expect_same_domains(domainsOnProc0, splitDomains);
    EXPECT_EQ(global_patches_by_centroid(onProc0, domainsOnProc0), global_patches_by_centroid(split, splitDomains));
  }
}

} // namespace krino
