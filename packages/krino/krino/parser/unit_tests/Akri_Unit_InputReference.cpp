// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputReference.hpp>
#include <Akri_YAML.hpp>

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

// A reference with a keyword of each kind, in the format of krino's.
const std::string smallInputReference = R"(
regions:
  type: sequence
  description: The regions.
  items:
    type: map
    keywords:
      name:
        type: string
        required: true
        description: The name of the region.
      cdfem_options:
        type: map
        description: How the mesh is decomposed.
        examples:
          - "cdfem_options:\n  cdfem_edge_tolerance: 0.01\n"
        keywords:
          cdfem_edge_degeneracy_handling:
            type: enum
            values: [snap_to_node, snap_to_interface_when_quality_allows]
            default: >
              snap_to_node
            description: >
              What is done with a crossing close to a node.
          cdfem_edge_tolerance:
            type: real
            minimum: 1.e-12
            exclusive_maximum: 0.5
            default: 0.001
            description: The fraction of an entity's size within which a crossing is captured.
          max_edge_snap:
            type: real
            minimum: 0
            maximum: 1
            default: 1.0
            description: The largest fraction of an edge a node moves when snapped.
          sharp_feature_angle_when_snapping:
            type: real
            deprecated: 2026-11-23
            replaced_by: preserve_background_mesh_sharp_features_during_snapping
            description: The angle of the sharp features snapping preserves.
          cut_sharp_features_before_surfaces:
            removed: 2026-11-23
            replaced_by: surface_feature_capture
            description: Removed.
          small_cluster_cleanup:
            description: Converts small clusters of elements of a phase to another phase.
            forms:
              - type: map
                keywords:
                  convert_small_clusters_of_phase_from_to:
                    type: sequence
                    description: The phases, [from, to], of the clusters converted.
                    items:
                      type: sequence
                      length: 2
                      items: {type: string}
              - type: sequence
                items:
                  type: map
                  keywords:
                    find_small_clusters_in_phase: {type: string, description: The phase of the clusters.}
      surface:
        description: A surface.
        forms:
          - type: enum
            values: [random]
          - type: map
            keywords:
              plane:
                type: map
                options: either
                description: A plane.
                keywords:
                  normal:
                    type: sequence
                    length: 3
                    items: {type: real}
                    description: The plane's normal.
      mesh:
        type: string
        options: beside
        description: A surface of the mesh, by name.
        keywords:
          sign: {type: integer, description: The side that is negative.}
      csg_structure:
        type: map
        description: Surfaces combined.
        keywords:
          unite:
            type: sequence
            aliases: [union]
            description: The union of the operands.
            items:
              forms:
                - same_as: regions/surface
                - same_as: regions/csg_structure
)";

std::string reference_error_message(const std::string & referenceText)
{
  try
  {
    InputReference::from_yaml(referenceText);
  }
  catch (const std::runtime_error & e)
  {
    return e.what();
  }
  return "";
}

TEST(InputReference, smallReference_keywordsInOrderWithTheirFieldsAndPaths)
{
  const InputReference reference = InputReference::from_yaml(smallInputReference);

  ASSERT_EQ(1u, reference.root().keywords.size());
  const InputKeyword & regions = reference.root().keywords[0];
  EXPECT_EQ("regions", regions.path);
  EXPECT_EQ(InputType::SEQUENCE, regions.type);
  const InputKeyword * region = keywords_of(regions);
  ASSERT_NE(nullptr, region);
  ASSERT_EQ(5u, region->keywords.size());
  EXPECT_EQ("name", region->keywords[0].name);
  EXPECT_EQ("cdfem_options", region->keywords[1].name);
  EXPECT_TRUE(region->keywords[0].required);

  const InputKeyword * cdfemOptions = reference.find("regions/cdfem_options");
  ASSERT_NE(nullptr, cdfemOptions);
  EXPECT_EQ("regions/cdfem_options", cdfemOptions->path);
  EXPECT_EQ(InputType::MAP, cdfemOptions->type);
  EXPECT_EQ(1u, cdfemOptions->examples.size());

  const InputKeyword * handling = reference.find("regions/cdfem_options/cdfem_edge_degeneracy_handling");
  ASSERT_NE(nullptr, handling);
  EXPECT_EQ((std::vector<std::string>{"snap_to_node", "snap_to_interface_when_quality_allows"}), handling->values);
  EXPECT_EQ("snap_to_node", *handling->defaultValue);  // without the newline ending the block
  EXPECT_EQ("What is done with a crossing close to a node.", handling->description);

  const InputKeyword * tolerance = reference.find("regions/cdfem_options/cdfem_edge_tolerance");
  ASSERT_NE(nullptr, tolerance);
  EXPECT_DOUBLE_EQ(1.e-12, *tolerance->minimum);
  EXPECT_DOUBLE_EQ(0.5, *tolerance->exclusiveMaximum);
  EXPECT_FALSE(tolerance->maximum);

  const InputKeyword * deprecatedAngle = reference.find("regions/cdfem_options/sharp_feature_angle_when_snapping");
  ASSERT_NE(nullptr, deprecatedAngle);
  EXPECT_TRUE(deprecatedAngle->deprecated);
  EXPECT_EQ("2026-11-23", deprecatedAngle->retiredOn.value_or(""));
  EXPECT_EQ("preserve_background_mesh_sharp_features_during_snapping", *deprecatedAngle->replacedBy);

  const InputKeyword * removed = reference.find("regions/cdfem_options/cut_sharp_features_before_surfaces");
  ASSERT_NE(nullptr, removed);
  EXPECT_TRUE(removed->removed);
  EXPECT_EQ("2026-11-23", removed->retiredOn.value_or(""));
  EXPECT_EQ("surface_feature_capture", *removed->replacedBy);

  EXPECT_EQ(&reference.root(), reference.find(""));
  EXPECT_EQ(nullptr, reference.find("regions/cdfem_options/cdfem_edge_tolerence"));
}

TEST(InputReference, keywordWithForms_pathsGoThroughEachFormsKeywords)
{
  const InputReference reference = InputReference::from_yaml(smallInputReference);

  const InputKeyword * cleanup = reference.find("regions/cdfem_options/small_cluster_cleanup");
  ASSERT_NE(nullptr, cleanup);
  EXPECT_EQ(InputType::ONE_OF, cleanup->type);
  ASSERT_EQ(2u, cleanup->forms.size());
  EXPECT_EQ(InputType::MAP, cleanup->forms[0].type);
  EXPECT_EQ(InputType::SEQUENCE, cleanup->forms[1].type);

  // A keyword of the map form and one of the items of the sequence form.
  const InputKeyword * fromTo =
      reference.find("regions/cdfem_options/small_cluster_cleanup/convert_small_clusters_of_phase_from_to");
  ASSERT_NE(nullptr, fromTo);
  EXPECT_EQ(2u, *fromTo->items->length);
  EXPECT_EQ(InputType::STRING, fromTo->items->items->type);
  EXPECT_NE(nullptr, reference.find("regions/cdfem_options/small_cluster_cleanup/find_small_clusters_in_phase"));

  const InputKeyword * plane = reference.find("regions/surface/plane");
  ASSERT_NE(nullptr, plane);
  EXPECT_EQ(OptionsPlacement::EITHER, plane->options);
  EXPECT_EQ(3u, *reference.find("regions/surface/plane/normal")->length);
}

// sign can be given beside mesh: in the map of the region, but is not a keyword of the region itself.
TEST(InputReference, optionBesideAScalarKeyword_foundAmongTheMapsOptions)
{
  const InputReference reference = InputReference::from_yaml(smallInputReference);
  const InputKeyword & region = *keywords_of(*reference.find("regions"));
  EXPECT_EQ(nullptr, region.find_keyword("sign"));
  const InputKeyword * sign = region.find_keyword_or_option_beside("sign");
  ASSERT_NE(nullptr, sign);
  EXPECT_EQ("regions/mesh/sign", sign->path);
  // and normal, beside plane:, in the surface's map form
  const InputKeyword & surfaceMap = reference.find("regions/surface")->forms[1];
  EXPECT_EQ("regions/surface/plane/normal", surfaceMap.find_keyword_or_option_beside("normal")->path);
}

TEST(InputReference, sameAsAndAliases_shareTheDescriptionAndRecurse)
{
  const InputReference reference = InputReference::from_yaml(smallInputReference);

  const InputKeyword * unite = reference.find("regions/csg_structure/unite");
  ASSERT_NE(nullptr, unite);
  EXPECT_EQ(unite, reference.find("regions/csg_structure/union"));

  // An operand is a surface or, recursively, another csg_structure.
  ASSERT_EQ(2u, unite->items->forms.size());
  EXPECT_EQ(reference.find("regions/surface"), &unite->items->forms[0].described());
  EXPECT_EQ(reference.find("regions/csg_structure"), &unite->items->forms[1].described());
  EXPECT_EQ(unite, reference.find("regions/csg_structure/unite/unite/union"));
  EXPECT_NE(nullptr, reference.find("regions/csg_structure/unite/plane/normal"));
}

TEST(InputReference, entryNotFollowingTheFormat_throwsNamingTheEntry)
{
  const auto expect_error = [](const std::string & referenceText, const std::string & expectedPart)
  {
    const std::string message = reference_error_message(referenceText);
    EXPECT_NE(std::string::npos, message.find(expectedPart)) << "message: " << message;
  };

  expect_error("tolerance: {type: real, description: d, minimun: 0}\n", "'tolerance': 'minimun' is not a field");
  expect_error("tolerance: {description: d}\n", "'tolerance': it needs a type, or 'forms'");
  expect_error("tolerance: {type: double, description: d}\n", "type 'double' is not one of");
  expect_error("tolerance: {type: real}\n", "'tolerance': it needs a description");
  expect_error("handling: {type: enum, description: d}\n", "an enum needs 'values'");
  expect_error("name: {type: string, values: [a], description: d}\n", "an enum needs 'values'");
  expect_error("options: {type: map, description: d}\n", "a map needs 'keywords'");
  expect_error("x: {type: real, description: d, keywords: {y: {type: real, description: d}}}\n",
      "only a map, or a keyword with its options beside it, has 'keywords'");
  expect_error("normal: {type: sequence, description: d}\n", "a sequence needs 'items'");
  expect_error("x: {type: real, forms: [{type: real}, {type: string}], description: d}\n", "instead of a type");
  expect_error("x: {forms: [{type: real}], description: d}\n", "at least two forms");
  expect_error("name: {type: string, minimum: 0, description: d}\n", "only a real, an integer or a sequence of them");
  expect_error("x: {type: real, maximum: 1, exclusive_maximum: 1, description: d}\n", "either inclusive or exclusive");
  expect_error("x: {type: real, length: 3, description: d}\n", "only a sequence has a length");
  expect_error("x: {type: real, replaced_by: y, description: d}\n", "only a deprecated keyword");
  expect_error("x: {type: real, options: beside, description: d}\n", "options beside a keyword need its 'keywords'");
  expect_error("x: {type: string, options: either, description: d, keywords: {y: {type: real, description: d}}}\n",
      "only a map has its options either nested or beside it");
  expect_error("x: {same_as: y, type: real}\n", "only a description besides it");
  expect_error("x: {removed: 2026-11-23, type: real, description: d}\n",
      "a removed keyword has only a description and replaced_by");
  expect_error("x: {removed: true, description: d}\n", "removed is the date it was removed, as YYYY-MM-DD, not 'true'");
  expect_error("x: {type: real, deprecated: true, description: d}\n",
      "deprecated is the date it was deprecated, as YYYY-MM-DD, not 'true'");
  expect_error("x: {type: real, deprecated: 2026-12, description: d}\n", "as YYYY-MM-DD, not '2026-12'");
  expect_error("x: {same_as: y}\n", "same_as 'y' is not a keyword");
  expect_error("x: {same_as: y}\ny: {same_as: z}\nz: {type: real, description: d}\n", "is itself the same as another");
  expect_error("options:\n  type: map\n  description: d\n  keywords:\n    x: {type: real}\n",
      "'options/x': it needs a description");
  expect_error("x: [type, real]\n", "an entry must be a map");
  expect_error("x: {type: real, description: d\n", "not valid YAML");
}

TEST(InputReference, nameCloseToAKeyword_suggestsTheClosest)
{
  const InputReference reference = InputReference::from_yaml(smallInputReference);
  const InputKeyword & cdfemOptions = *reference.find("regions/cdfem_options");

  EXPECT_EQ("cdfem_edge_tolerance", nearest_keyword(cdfemOptions, "cdfem_edge_tolerence").value_or(""));
  EXPECT_EQ("max_edge_snap", nearest_keyword(cdfemOptions, "max_edge_snapping").value_or(""));
  EXPECT_EQ("max_edge_snap", nearest_keyword(cdfemOptions, "max_edge_snaps").value_or(""));
  EXPECT_FALSE(nearest_keyword(cdfemOptions, "level_set_interfaces"));
}

#endif

}
}
