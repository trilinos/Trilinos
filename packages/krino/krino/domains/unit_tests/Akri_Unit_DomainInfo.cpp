// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <algorithm>
#include <array>
#include <map>
#include <utility>
#include <iterator>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_DomainInfo.hpp>

namespace krino {

namespace {

// Every sorted multiset of the surfaces with each repeated at most the spatial dimension, as the sorted domains
// used until now, and no more than maxSize entries.
std::vector<std::vector<int>> all_sorted_surfaces_with_repeats(const unsigned spatialDim, const int numSurfaces, const size_t maxSize)
{
  std::vector<std::vector<int>> all;
  std::vector<int> repeats(numSurfaces, 0);
  while (true)
  {
    std::vector<int> surfaces;
    for (int surface = 0; surface < numSurfaces; ++surface)
      surfaces.insert(surfaces.end(), repeats[surface], surface);
    if (!surfaces.empty() && surfaces.size() <= maxSize) all.push_back(surfaces);
    int surface = 0;
    while (surface < numSurfaces && ++repeats[surface] > int(spatialDim))
      repeats[surface++] = 0;
    if (surface == numSurfaces) break;
  }
  return all;
}

// The rules of the sorted surfaces with repeats, as kept until now, for comparison.
bool does_include_counting_repeats(const std::vector<int> & sortedSurfaces, const std::vector<int> & otherSortedSurfaces)
{
  return std::includes(sortedSurfaces.begin(), sortedSurfaces.end(), otherSortedSurfaces.begin(), otherSortedSurfaces.end());
}

int codimension_of_surfaces_with_repeats(const std::vector<int> & sortedSurfaces)
{
  const bool areAllTheSame = sortedSurfaces.front() == sortedSurfaces.back();
  return areAllTheSame ? int(sortedSurfaces.size()) : int(sortedSurfaces.size()) - 1;
}

void expect_capture_same_as_surfaces_with_repeats(const unsigned spatialDim, const int numSurfaces)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(spatialDim, numSurfaces);
  const auto all = all_sorted_surfaces_with_repeats(spatialDim, numSurfaces, spatialDim + 1);
  for (const auto & nodeSurfaces : all)
    for (const auto & pointSurfaces : all)
    {
      const bool before = does_include_counting_repeats(nodeSurfaces, pointSurfaces);
      const bool after = do_node_domains_capture_point_domains(info,
          domains_of_point_from_sorted_surfaces_with_repeats(info, nodeSurfaces),
          domains_of_point_from_sorted_surfaces_with_repeats(info, pointSurfaces));
      EXPECT_EQ(before, after) << "node " << ::testing::PrintToString(nodeSurfaces) << ", point "
                               << ::testing::PrintToString(pointSurfaces);
    }
}

bool does_contain_every_surface_of(const std::vector<int> & sortedSurfaces, const std::vector<int> & otherSortedSurfaces)
{
  return std::all_of(otherSortedSurfaces.begin(), otherSortedSurfaces.end(),
      [&](const int surface) { return std::binary_search(sortedSurfaces.begin(), sortedSurfaces.end(), surface); });
}

std::vector<int> union_counting_repeats(const std::vector<int> & sortedSurfaces, const std::vector<int> & otherSortedSurfaces)
{
  std::vector<int> unionSurfaces;
  std::set_union(sortedSurfaces.begin(), sortedSurfaces.end(), otherSortedSurfaces.begin(), otherSortedSurfaces.end(),
      std::back_inserter(unionSurfaces));
  return unionSurfaces;
}

void expect_rules_same_as_surfaces_with_repeats(const unsigned spatialDim, const int numSurfaces)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(spatialDim, numSurfaces);
  const auto domains = [&](const std::vector<int> & surfaces) { return domains_of_point_from_sorted_surfaces_with_repeats(info, surfaces); };
  const auto all = all_sorted_surfaces_with_repeats(spatialDim, numSurfaces, spatialDim + 1);
  for (const auto & surfaces : all)
  {
    EXPECT_EQ(int(surfaces.size()), sum_of_codimensions_of_domains(info, domains(surfaces)));
    for (const auto & otherSurfaces : all)
    {
      EXPECT_EQ(does_contain_every_surface_of(surfaces, otherSurfaces),
          is_on_every_surface_of(info, domains(surfaces), domains(otherSurfaces)))
          << ::testing::PrintToString(surfaces) << ", " << ::testing::PrintToString(otherSurfaces);
      // The domains as with the surfaces with repeats; the codimension the larger of the two.
      const DomainsOfPoint expected(domains(union_counting_repeats(surfaces, otherSurfaces)).get_sorted_domains(),
          std::max(domains(surfaces).get_codimension(), domains(otherSurfaces).get_codimension()));
      EXPECT_EQ(expected, merged_domains_of_point(info, domains(surfaces), domains(otherSurfaces)))
          << ::testing::PrintToString(surfaces) << ", " << ::testing::PrintToString(otherSurfaces);
    }
    EXPECT_EQ(domains(surfaces), merged_domains_of_point(info, DomainsOfPoint(), domains(surfaces)));
  }
}

// A cuboid [0,1]^3 as one surface with a patch per side, a curve per edge and a corner per vertex, each with its
// lowest vertex coordinates as its priority key, added in the order of their keys.
struct CuboidDomains
{
  DomainInfo info;
  std::array<DomainId, 6> patches;   // x-, x+, y-, y+, z-, z+
  std::map<std::pair<int, int>, DomainId> curves;  // by the two patch indices it bounds
  std::array<DomainId, 8> corners;   // by vertex index, x + 2 y + 4 z
};

CuboidDomains build_cuboid_domains(const int surface, DomainInfoBuilder & builder)
{
  CuboidDomains cuboid;
  auto lowest = [](const std::array<double, 3> & a, const std::array<double, 3> & b)
  { return std::array<double, 3>{{std::min(a[0], b[0]), std::min(a[1], b[1]), std::min(a[2], b[2])}}; };
  std::array<std::array<double, 3>, 6> patchKeys;
  for (int p = 0; p < 6; ++p)
  {
    patchKeys[p] = {{0., 0., 0.}};
    if (p % 2 == 1) patchKeys[p][p / 2] = 1.;
    cuboid.patches[p] = builder.add_domain(surface, 2, patchKeys[p], {});
  }
  for (int p = 0; p < 6; ++p)
    for (int q = p + 1; q < 6; ++q)
      if (p / 2 != q / 2)
        cuboid.curves[{p, q}] =
            builder.add_domain(surface, 1, lowest(patchKeys[p], patchKeys[q]), {cuboid.patches[p], cuboid.patches[q]});
  for (int v = 0; v < 8; ++v)
  {
    const std::array<int, 3> side{{v % 2, (v / 2) % 2, v / 4}};
    const std::array<int, 3> patch{{side[0], 2 + side[1], 4 + side[2]}};
    const std::array<double, 3> key{{double(side[0]), double(side[1]), double(side[2])}};
    cuboid.corners[v] = builder.add_domain(surface, 0, key,
        {cuboid.curves.at({patch[0], patch[1]}), cuboid.curves.at({patch[0], patch[2]}), cuboid.curves.at({patch[1], patch[2]})});
  }
  return cuboid;
}

} // namespace

TEST(DomainInfoBuilder, cuboid_patchesCurvesCornersAndWhatTheyBound)
{
  DomainInfoBuilder builder(3);
  CuboidDomains cuboid = build_cuboid_domains(0, builder);
  cuboid.info = builder.build();
  const DomainInfo & info = cuboid.info;
  ASSERT_EQ(26u, info.num_domains());
  EXPECT_EQ(1u, info.num_surfaces());
  EXPECT_EQ(12u, cuboid.curves.size());

  const DomainId cornerOrigin = cuboid.corners[0];
  EXPECT_EQ(6u, info.bounded_domains(cornerOrigin).size());  // 3 curves and, through them, 3 patches
  EXPECT_TRUE(info.does_bound(cornerOrigin, cuboid.patches[0]));
  EXPECT_FALSE(info.does_bound(cornerOrigin, cuboid.patches[1]));
  EXPECT_TRUE(info.does_bound(cuboid.curves.at({0, 2}), cuboid.patches[2]));
  EXPECT_FALSE(info.does_bound(cuboid.curves.at({0, 2}), cuboid.patches[4]));

  // A node on the x-/y- curve captures a point on the x- patch, not one on the x+ patch or on another curve.
  const DomainsOfPoint onCurve({cuboid.curves.at({0, 2})}, 2);
  EXPECT_TRUE(do_node_domains_capture_point_domains(info, onCurve, DomainsOfPoint({cuboid.patches[0]}, 1)));
  EXPECT_FALSE(do_node_domains_capture_point_domains(info, onCurve, DomainsOfPoint({cuboid.patches[1]}, 1)));
  EXPECT_FALSE(do_node_domains_capture_point_domains(info, onCurve, DomainsOfPoint({cuboid.curves.at({0, 4})}, 2)));
  EXPECT_TRUE(do_node_domains_capture_point_domains(info, DomainsOfPoint({cornerOrigin}, 3), onCurve));

  // Corners first, then curves, then patches; among those, the lowest coordinates first.
  EXPECT_EQ(0, info.priority_rank(cornerOrigin));
  EXPECT_EQ(cuboid.patches[0], info.highest_priority_domain(DomainsOfPoint({cuboid.patches[0], cuboid.patches[1]}, 1)));
  EXPECT_TRUE(info.does_have_priority_over(cuboid.corners[7], cuboid.curves.at({0, 2})));
}

TEST(DomainInfoBuilder, cuboid_boundariesAreTheInverseOfBounded)
{
  DomainInfoBuilder builder(3);
  CuboidDomains cuboid = build_cuboid_domains(0, builder);
  cuboid.info = builder.build();
  const DomainInfo & info = cuboid.info;
  for (DomainId domain = 0; domain < DomainId(info.num_domains()); ++domain)
  {
    for (const DomainId boundary : info.boundary_domains(domain))
      EXPECT_TRUE(info.does_bound(boundary, domain));
    for (const DomainId bounded : info.bounded_domains(domain))
    {
      const auto boundaries = info.boundary_domains(bounded);
      EXPECT_TRUE(std::binary_search(boundaries.begin(), boundaries.end(), domain));
    }
  }
  EXPECT_EQ(8u, info.boundary_domains(cuboid.patches[0]).size()); // 4 curves and 4 corners
  EXPECT_EQ(2u, info.boundary_domains(cuboid.curves.at({0, 2})).size()); // its 2 corners
  EXPECT_TRUE(info.boundary_domains(cuboid.corners[0]).empty());
}

// Domains meet if they are the same, one bounds the other, or a third bounds both; never across surfaces.
TEST(DomainInfo, cuboid_domainsMeetThroughTheirTopology)
{
  DomainInfoBuilder builder(3);
  const CuboidDomains first = build_cuboid_domains(0, builder);
  const CuboidDomains second = build_cuboid_domains(1, builder);
  const DomainInfo info = builder.build();

  const DomainId xMinus = first.patches[0];
  const DomainId xPlus = first.patches[1];
  const DomainId yMinus = first.patches[2];
  EXPECT_TRUE(do_domains_meet(info, xMinus, xMinus));
  EXPECT_TRUE(do_domains_meet(info, xMinus, yMinus)); // at their curve
  EXPECT_FALSE(do_domains_meet(info, xMinus, xPlus)); // opposite sides
  EXPECT_TRUE(do_domains_meet(info, xMinus, first.curves.at({0, 2}))); // its own curve
  EXPECT_TRUE(do_domains_meet(info, first.curves.at({0, 2}), xMinus));
  EXPECT_FALSE(do_domains_meet(info, xPlus, first.curves.at({0, 2}))); // the x-/y- edge does not reach x+
  EXPECT_FALSE(do_domains_meet(info, first.corners[0], xPlus)); // the corner at the origin is not on x+
  EXPECT_TRUE(do_domains_meet(info, first.curves.at({0, 2}), first.curves.at({0, 4}))); // at the corner at the origin
  EXPECT_FALSE(do_domains_meet(info, first.curves.at({0, 2}), first.curves.at({1, 3}))); // opposite edges
  EXPECT_FALSE(do_domains_meet(info, xMinus, second.patches[0])); // another surface, even the same side

  EXPECT_TRUE(do_any_domains_meet(info, DomainsOfPoint({xPlus, second.patches[0]}, 1), DomainsOfPoint({yMinus}, 1)));
  EXPECT_FALSE(do_any_domains_meet(info, DomainsOfPoint({xPlus}, 1), DomainsOfPoint({xMinus, second.patches[1]}, 1)));
  EXPECT_FALSE(do_any_domains_meet(info, DomainsOfPoint(), DomainsOfPoint({xMinus}, 1)));
}

TEST(DomainInfoBuilder, surfacesMixed_domainsOfEachSurfaceConsecutive)
{
  DomainInfoBuilder builder(3);
  builder.add_surface_with_one_domain_of_each_dimension(0);
  build_cuboid_domains(1, builder);
  builder.add_surface_with_one_domain_of_each_dimension(2);
  const DomainInfo info = builder.build();
  ASSERT_EQ(3u, info.num_surfaces());
  EXPECT_EQ(3u, info.num_domains_of_surface(0));
  EXPECT_EQ(26u, info.num_domains_of_surface(1));
  EXPECT_EQ(29, info.first_domain_of_surface(2));
  EXPECT_EQ(2, info.surface(info.domain_of_surface_with_dimension(2, 0)));
  EXPECT_FALSE(info.does_bound(info.domain_of_surface_with_dimension(2, 0), info.first_domain_of_surface(1)));
}

TEST(DomainInfoBuilder, outOfOrder_throws)
{
  DomainInfoBuilder builder(3);
  EXPECT_ANY_THROW(builder.add_domain(1, 2, {{0., 0., 0.}}, {}));
  const DomainId patch = builder.add_domain(0, 2, {{0., 0., 0.}}, {});
  EXPECT_ANY_THROW(builder.add_domain(0, 2, {{0., 0., 0.}}, {patch}));  // a patch bounds nothing
  builder.add_domain(1, 2, {{0., 0., 0.}}, {});
  EXPECT_ANY_THROW(builder.add_domain(1, 1, {{0., 0., 0.}}, {patch}));  // another surface's patch
}

TEST(DomainInfo, oneDomainOfEachDimensionPerSurface_3d)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(3, 2);
  ASSERT_EQ(6u, info.num_domains());
  for (int surface = 0; surface < 2; ++surface)
  {
    const DomainId patch = info.domain_of_surface_with_dimension(surface, 2);
    const DomainId curve = info.domain_of_surface_with_dimension(surface, 1);
    const DomainId corner = info.domain_of_surface_with_dimension(surface, 0);
    EXPECT_EQ(surface, info.surface(patch));
    EXPECT_EQ(surface, info.surface(corner));
    EXPECT_TRUE(info.does_bound(corner, curve));
    EXPECT_TRUE(info.does_bound(corner, patch));
    EXPECT_TRUE(info.does_bound(curve, patch));
    EXPECT_FALSE(info.does_bound(patch, curve));
    EXPECT_FALSE(info.does_bound(curve, corner));
  }
  EXPECT_FALSE(info.does_bound(info.domain_of_surface_with_dimension(0, 0), info.domain_of_surface_with_dimension(1, 2)));
}

TEST(DomainInfo, sortedSurfacesWithRepeats_convertBothWays)
{
  for (const unsigned spatialDim : {2u, 3u})
  {
    const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(spatialDim, 3);
    for (const auto & surfaces : all_sorted_surfaces_with_repeats(spatialDim, 3, 3 * spatialDim))
    {
      const DomainsOfPoint domains = domains_of_point_from_sorted_surfaces_with_repeats(info, surfaces);
      EXPECT_EQ(surfaces, sorted_surfaces_with_repeats_from_domains_of_point(info, domains));
      EXPECT_EQ(codimension_of_surfaces_with_repeats(surfaces), domains.get_codimension());
      std::vector<int> unique = surfaces;
      unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
      EXPECT_EQ(unique, sorted_surfaces_of_domains(info, domains));
    }
  }
}

TEST(DomainInfo, examples_3d)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(3, 2);
  const auto domains = [&](const std::vector<int> & surfaces) { return domains_of_point_from_sorted_surfaces_with_repeats(info, surfaces); };
  const DomainId patch0 = info.domain_of_surface_with_dimension(0, 2);
  const DomainId curve0 = info.domain_of_surface_with_dimension(0, 1);
  const DomainId patch1 = info.domain_of_surface_with_dimension(1, 2);

  EXPECT_EQ(DomainsOfPoint({curve0, patch1}, 2), domains({0, 0, 1}));
  EXPECT_EQ(DomainsOfPoint({patch0, patch1}, 1), domains({0, 1}));

  // On a sharp edge of surface 0 that is on surface 1: not on a sharp edge of surface 1.
  EXPECT_FALSE(do_node_domains_capture_point_domains(info, domains({0, 0, 1}), domains({1, 1})));
  EXPECT_TRUE(do_node_domains_capture_point_domains(info, domains({0, 0, 1}), domains({0, 1})));
  EXPECT_TRUE(do_node_domains_capture_point_domains(info, domains({0, 0, 0}), domains({0, 0})));
  EXPECT_FALSE(do_node_domains_capture_point_domains(info, domains({0, 0}), domains({0, 0, 0})));
}

TEST(DomainInfo, captureFromSurfacesWithRepeats_sameAsMultisetInclusion_3d)
{
  expect_capture_same_as_surfaces_with_repeats(3, 3);
}

TEST(DomainInfo, captureFromSurfacesWithRepeats_sameAsMultisetInclusion_2d)
{
  expect_capture_same_as_surfaces_with_repeats(2, 3);
}

TEST(DomainInfo, surfaceRulesAndMergeFromSurfacesWithRepeats_sameAsBefore_3d)
{
  expect_rules_same_as_surfaces_with_repeats(3, 3);
}

TEST(DomainInfo, surfaceRulesAndMergeFromSurfacesWithRepeats_sameAsBefore_2d)
{
  expect_rules_same_as_surfaces_with_repeats(2, 3);
}

TEST(DomainInfo, merge_keepsLowestDimensionDomainOfEachSurface_3d)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(3, 2);
  const DomainId patch0 = info.domain_of_surface_with_dimension(0, 2);
  const DomainId curve0 = info.domain_of_surface_with_dimension(0, 1);
  const DomainId patch1 = info.domain_of_surface_with_dimension(1, 2);
  EXPECT_EQ(DomainsOfPoint({curve0}, 2), merged_domains_of_point(info, DomainsOfPoint({patch0}, 1), DomainsOfPoint({curve0}, 2)));
  EXPECT_EQ(DomainsOfPoint({curve0, patch1}, 2), merged_domains_of_point(info, DomainsOfPoint({curve0}, 2), DomainsOfPoint({patch1}, 1)));
}

// The codimension of a merge is the larger of the two: unlike the rule of the surfaces with repeats, two curves of
// different surfaces at a node are still codimension 2 (as for coincident curves), not 3.
TEST(DomainInfo, merge_codimensionIsTheLargerOfTheTwo_3d)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(3, 2);
  const DomainId curve0 = info.domain_of_surface_with_dimension(0, 1);
  const DomainId curve1 = info.domain_of_surface_with_dimension(1, 1);
  const DomainId corner1 = info.domain_of_surface_with_dimension(1, 0);
  EXPECT_EQ(DomainsOfPoint({curve0, curve1}, 2), merged_domains_of_point(info, DomainsOfPoint({curve0}, 2), DomainsOfPoint({curve1}, 2)));
  EXPECT_EQ(DomainsOfPoint({curve0, corner1}, 3), merged_domains_of_point(info, DomainsOfPoint({curve0}, 2), DomainsOfPoint({corner1}, 3)));
}

// Within a dimension, a domain of a lower surface has priority over one of a higher surface whatever their keys, and
// the keys order the domains of one surface: keys of different surfaces are never compared.
TEST(DomainInfo, priority_bySurfaceThenByKeyWithinTheSurface)
{
  DomainInfoBuilder builder(3);
  const DomainId patch0High = builder.add_domain(0, 2, {{5., 0., 0.}}, {});
  const DomainId patch0Low = builder.add_domain(0, 2, {{3., 0., 0.}}, {});
  const DomainId patch1 = builder.add_domain(1, 2, {{1., 0., 0.}}, {});
  const DomainId corner1 = builder.add_domain(1, 0, {{9., 0., 0.}}, {patch1});
  const DomainInfo info = builder.build();
  EXPECT_TRUE(info.does_have_priority_over(patch0Low, patch0High));
  EXPECT_TRUE(info.does_have_priority_over(patch0High, patch1));
  EXPECT_TRUE(info.does_have_priority_over(corner1, patch0Low));
  EXPECT_EQ((std::vector<int>{2, 1, 3, 0}),
      (std::vector<int>{info.priority_rank(patch0High), info.priority_rank(patch0Low), info.priority_rank(patch1),
          info.priority_rank(corner1)}));
}

TEST(DomainInfo, priority_cornersThenCurvesThenPatches_thenBySurface)
{
  const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(3, 2);
  std::vector<int> ranks;
  for (DomainId domain = 0; domain < DomainId(info.num_domains()); ++domain)
    ranks.push_back(info.priority_rank(domain));
  std::vector<int> sortedRanks = ranks;
  std::sort(sortedRanks.begin(), sortedRanks.end());
  EXPECT_EQ(std::vector<int>({0, 1, 2, 3, 4, 5}), sortedRanks);

  const auto domain = [&](const int surface, const int dimension) { return info.domain_of_surface_with_dimension(surface, dimension); };
  EXPECT_TRUE(info.does_have_priority_over(domain(1, 0), domain(0, 1)));  // any corner over any curve
  EXPECT_TRUE(info.does_have_priority_over(domain(1, 1), domain(0, 2)));  // any curve over any patch
  EXPECT_TRUE(info.does_have_priority_over(domain(0, 2), domain(1, 2)));  // then by surface
  EXPECT_FALSE(info.does_have_priority_over(domain(1, 2), domain(0, 2)));
  EXPECT_FALSE(info.does_have_priority_over(domain(0, 2), domain(0, 2)));

  EXPECT_EQ(domain(0, 1), info.highest_priority_domain(DomainsOfPoint({domain(0, 1), domain(1, 2)}, 2)));
  EXPECT_EQ(domain(1, 1), info.highest_priority_domain(DomainsOfPoint({domain(0, 2), domain(1, 1)}, 2)));
  EXPECT_EQ(domain(0, 2), info.highest_priority_domain(DomainsOfPoint({domain(0, 2), domain(1, 2)}, 1)));
}

}
