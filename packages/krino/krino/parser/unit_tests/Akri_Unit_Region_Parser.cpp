// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_AuxMetaData.hpp>
#include <Akri_FeatureCapture_Parser.hpp>
#include <Akri_Parser.hpp>
#include "Akri_ReferenceDefaultsCheck.hpp"
#include <Akri_RefinementSupport.hpp>
#include <Akri_Region_Parser.hpp>
#include <Akri_YAML.hpp>

#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/environment/RuntimeDoomed.hpp>

#include <gtest/gtest.h>

#include <functional>
#include <string>
#include <tuple>
#include <vector>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

Parser::Node region_node_of(const std::string & regionYaml) { return Parser::Node(YAML::Load(regionYaml)); }

std::string boundary_nodes_name(const InitialMeshSmoothing & smoothing)
{
  if (!smoothing.boundaryNodesSlide) return "fixed";
  return smoothing.sharpFeatureAngleInDegrees ? "slide_respecting_domain_junctions_and_sharp_features"
                                              : "slide_respecting_domain_junctions";
}

TEST(RegionParserDefaults, keywordsLeftOut_libraryHoldsTheReferenceDefaults)
{
  stk::mesh::MetaData meta(3);
  AuxMetaData::create(meta);
  const Parser::Node regionNode = region_node_of("name: region1\n");
  Region_Parser::parse_refinement(regionNode, RefinementSupport::get(meta));
  const RefinementSupport & refinementSupport = RefinementSupport::get(meta);
  const FeatureCaptureOptions featureCapture = FeatureCapture_Parser::parse(regionNode);

  expect_library_defaults_are_the_reference_defaults("simulation/regions",
      {
          {"sharp_feature_angle", featureCapture.featureAngleInDegrees.value_or(0.)},
          {"initial_uniform_refinement_levels", double(refinementSupport.get_initial_refinement_levels())},
          {"level_set_refinement_levels", double(refinementSupport.get_interface_maximum_refinement_level())},
          {"interface_minimum_refinement_level", double(refinementSupport.get_interface_minimum_refinement_level())},
          {"interface_refinement_curvature_angle_tolerance",
              refinementSupport.get_interface_refinement_curvature_angle_tolerance()},
          {"perform_initial_refinement_near_interfaces",
              refinementSupport.do_nearby_refinement_before_interface_refinement()},
          {"post_adaptivity_uniform_refinement_levels", double(refinementSupport.get_post_adapt_refinement_levels())},
          {"refinement_rebalance_interval", double(refinementSupport.get_rebalance_interval())},
      },
      {"interface_maximum_refinement_level",
          "interface_refinement_curvature_tolerance",
          "interface_refinement_chordal_error_tolerance",
          "use_32bit_ids",
          "force_64bit_ids"});

  const FacetedSurfaceFeatureOptions & faceted = featureCapture.facetedSurfaceFeatures;
  expect_library_defaults_are_the_reference_defaults("simulation/regions/faceted_surface_features",
      {
          {"domain_junctions", faceted.domainJunctions},
          {"sharp_features", faceted.sharpFeatures},
          {"boundary_edges", faceted.boundaryEdges},
      },
      {});

  expect_library_defaults_are_the_reference_defaults("simulation/regions/smooth_initial_mesh",
      {{"boundary_nodes",
          boundary_nodes_name(Region_Parser::parse_initial_mesh_smoothing(region_node_of("smooth_initial_mesh: {}\n")))}},
      {});
}

// The refinement options left out leave the library's settings as they were.
TEST(RegionParserDefaults, refinementOptionsLeftOut_settingsUnchanged)
{
  stk::mesh::MetaData meta(3);
  AuxMetaData::create(meta);
  RefinementSupport & refinementSupport = RefinementSupport::get(meta);
  refinementSupport.do_nearby_refinement_before_interface_refinement(true);
  refinementSupport.set_rebalance_interval(5);
  Region_Parser::parse_refinement(region_node_of("name: region1\n"), refinementSupport);
  EXPECT_TRUE(refinementSupport.do_nearby_refinement_before_interface_refinement());
  EXPECT_EQ(5, refinementSupport.get_rebalance_interval());
}

// cdfem_options' refinement keywords, deprecated 2026-12-09, still set the region's refinement; giving one with the
// region's keyword is an error.
TEST(RegionParserRefinement, deprecatedCdfemOptionsKeywords_setTheRegionsRefinementUnlessBothGiven)
{
  const auto parse_refinement_of = [](const std::string & regionYaml, stk::mesh::MetaData & meta)
  {
    AuxMetaData::create(meta);
    const unsigned oldDoomedCount = stk::get_doomed_count();
    Region_Parser::parse_refinement(region_node_of(regionYaml), RefinementSupport::get(meta));
    return stk::get_doomed_count() - oldDoomedCount;
  };

  stk::mesh::MetaData deprecatedMeta(3);
  EXPECT_EQ(0u,
      parse_refinement_of("cdfem_options:\n  cdfem_interface_minimum_refinement_level: 1\n"
                          "  cdfem_interface_maximum_refinement_level: 3\n"
                          "  perform_initial_refinement_near_interfaces: true\n"
                          "  post_adaptivity_uniform_refinement_levels: 2\n",
          deprecatedMeta));
  const RefinementSupport & deprecated = RefinementSupport::get(deprecatedMeta);
  EXPECT_EQ(1, deprecated.get_interface_minimum_refinement_level());
  EXPECT_EQ(3, deprecated.get_interface_maximum_refinement_level());
  EXPECT_TRUE(deprecated.do_nearby_refinement_before_interface_refinement());
  EXPECT_EQ(2, deprecated.get_post_adapt_refinement_levels());

  stk::mesh::MetaData levelsMeta(3);
  EXPECT_EQ(0u, parse_refinement_of("cdfem_options:\n  cdfem_nonconformal_adaptivity_levels: 2\n", levelsMeta));
  EXPECT_EQ(2, RefinementSupport::get(levelsMeta).get_interface_maximum_refinement_level());

  stk::mesh::MetaData bothMeta(3);
  EXPECT_EQ(1u,
      parse_refinement_of("perform_initial_refinement_near_interfaces: true\n"
                          "cdfem_options:\n  perform_initial_refinement_near_interfaces: false\n",
          bothMeta));
}

// The fixed levels after the interface levels: a larger maximum wins, a larger fixed level replaces both.
TEST(RegionParserRefinement, levelSetRefinementLevelsWithInterfaceLevels_theLargerMaximumWins)
{
  for (const auto & [levels, expectedMinimum, expectedMaximum] :
      std::vector<std::tuple<int, int, int>>{{2, 1, 3}, {4, 4, 4}})
  {
    stk::mesh::MetaData meta(3);
    AuxMetaData::create(meta);
    Region_Parser::parse_refinement(region_node_of("interface_minimum_refinement_level: 1\n"
                                                   "interface_maximum_refinement_level: 3\n"
                                                   "level_set_refinement_levels: " + std::to_string(levels) + "\n"),
        RefinementSupport::get(meta));
    EXPECT_EQ(expectedMinimum, RefinementSupport::get(meta).get_interface_minimum_refinement_level()) << levels;
    EXPECT_EQ(expectedMaximum, RefinementSupport::get(meta).get_interface_maximum_refinement_level()) << levels;
  }
}

bool is_accepted_without_doom(const std::function<void()> & parse)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  parse();
  return stk::get_doomed_count() == oldDoomedCount;
}

TEST(RegionParserValues, everyReferenceValueAccepted_anotherRejected)
{
  expect_parser_accepts_the_reference_values("simulation/regions/smooth_initial_mesh/boundary_nodes",
      [](const std::string & value)
      {
        return is_accepted_without_doom(
            [&]()
            {
              Region_Parser::parse_initial_mesh_smoothing(
                  region_node_of("smooth_initial_mesh:\n  boundary_nodes: " + value + "\n"));
            });
      });
  expect_parser_accepts_the_reference_values("simulation/regions/sharp_feature_angle",
      [](const std::string & value)
      {
        return is_accepted_without_doom(
            [&]() { FeatureCapture_Parser::parse(region_node_of("sharp_feature_angle: " + value + "\n")); });
      });
}

#endif

}
}
