// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputCheck.hpp>
#include <Akri_InputReference.hpp>
#include <Akri_KrinoInputReference.hpp>
#include <Akri_YAML.hpp>

#include <gtest/gtest.h>

#include <array>
#include <functional>
#include <string>
#include <vector>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

// A complete input, with the region's keywords given.
std::string input_with_region_keywords(const std::string & regionKeywords)
{
  std::string input = R"(
finite_element_models:
  - name: model
    mesh: mesh.g
simulation:
  regions:
    - name: region
      finite_element_model: model
)";
  std::string line;
  std::istringstream lines(regionKeywords);
  while (std::getline(lines, line))
    input += "      " + line + "\n";
  return input;
}

InputCheck check_region_keywords(const std::string & regionKeywords)
{
  return check_input(YAML::Load(input_with_region_keywords(regionKeywords)), krino_input_reference());
}

bool has_message_with(const std::vector<std::string> & messages, const std::string & part)
{
  for (const std::string & message : messages)
    if (message.find(part) != std::string::npos)
      return true;
  return false;
}

std::string all(const InputCheck & check)
{
  std::string text;
  for (const auto * messages : {&check.errors, &check.unknownKeywords, &check.warnings})
    for (const std::string & message : *messages)
      text += message + "\n";
  return text;
}

TEST(InputCheck, validInput_nothingWrong)
{
  const InputCheck check = check_region_keywords(R"(
cdfem_options:
  cdfem_edge_degeneracy_handling: SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS
  cdfem_edge_tolerance: 0.1
  surface_feature_capture: true
sharp_feature_angle: off
faceted_surface_features: on
level_set_interfaces:
  - name: LS
    initial_conditions:
      - sphere:
          center: [0, 0, 0]
          radius: 0.5
      - plane:
        normal: [0, 0, 1]
        offset: 0.1
      - mesh: surface_1
        sign: -1
      - binder:
        type: interface
        interface_size: 0.1
      - random
)");
  EXPECT_TRUE(check.errors.empty() && check.unknownKeywords.empty() && check.warnings.empty()) << all(check);
}

TEST(InputCheck, wrongTypeRangeEnumOrLength_errorsSayWhatIsExpected)
{
  const InputCheck check = check_region_keywords(R"(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap
  cdfem_edge_tolerance: 0.5
  max_edge_snap: abc
sharp_feature_angle: 200
level_set_interfaces:
  - name: LS
    initial_conditions:
      - sphere:
          center: [0, 0]
          radius: 0.5
)");
  EXPECT_TRUE(has_message_with(check.errors,
      "simulation/regions/cdfem_options/cdfem_edge_degeneracy_handling at (line 11, column 41) is 'snap', but must be one of"))
      << all(check);
  EXPECT_TRUE(has_message_with(check.errors, "cdfem_edge_tolerance at (line 12, column 31) is 0.5, but must be less than 0.5."))
      << all(check);
  EXPECT_TRUE(has_message_with(check.errors, "max_edge_snap at (line 13, column 24) is 'abc', but must be a real number."))
      << all(check);
  EXPECT_TRUE(has_message_with(check.errors, "sharp_feature_angle at (line 14, column 28) is 200, but must be less than 180."))
      << all(check);
  EXPECT_TRUE(has_message_with(check.errors, "sphere/center at (line 19, column 25) has 2 values, but must have 3."))
      << all(check);
}

TEST(InputCheck, missingRequiredKeyword_errorNamesIt)
{
  const InputCheck check = check_region_keywords(R"(
level_set_interfaces:
  - name: LS
    initial_conditions:
      - sphere:
          center: [0, 0, 0]
      - binder:
        interface_size: 0.1
)");
  EXPECT_TRUE(has_message_with(check.errors, "initial_conditions/sphere at (line 14, column 17) needs 'radius'."))
      << all(check);
  // binder's type is required beside it.
  EXPECT_TRUE(has_message_with(check.errors, "needs 'type'.")) << all(check);
}

// At the top of the input, the messages name it as the input (its path is empty).
TEST(InputCheck, removedAndDeprecatedKeywordsAtTheTop_messagesNameTheInput)
{
  const InputReference reference = InputReference::from_yaml(R"(
kept:
  type: string
  description: The kept keyword.
old:
  removed: 2026-11-23
  replaced_by: kept
  description: Removed.
older:
  type: string
  deprecated: 2026-12-09
  replaced_by: kept
  description: Deprecated.
)");
  const InputCheck check = check_input(YAML::Load("old: a\nolder: b\n"), reference);
  ASSERT_EQ(1u, check.errors.size());
  EXPECT_EQ("'old' in the input at (line 1, column 1) was removed (2026-11-23); use 'kept' instead.", check.errors[0]);
  ASSERT_EQ(1u, check.warnings.size());
  EXPECT_EQ("'older' in the input at (line 2, column 1) is deprecated (2026-12-09); use 'kept' instead.", check.warnings[0]);
}

TEST(InputCheck, removedAndDeprecatedKeywords_errorOrWarningNamesTheReplacement)
{
  const InputCheck check = check_region_keywords(R"(
cdfem_options:
  cut_sharp_features_before_surfaces: on
  sharp_feature_angle_when_snapping: 120
)");
  EXPECT_TRUE(has_message_with(check.errors,
      "'cut_sharp_features_before_surfaces' in simulation/regions/cdfem_options at (line 11, column 9) was removed (2026-11-23); "
      "use 'surface_feature_capture' instead."))
      << all(check);
  EXPECT_TRUE(has_message_with(check.warnings,
      "'sharp_feature_angle_when_snapping' in simulation/regions/cdfem_options at (line 12, column 9) is deprecated (2026-11-23); "
      "use 'preserve_background_mesh_sharp_features_during_snapping' instead."))
      << all(check);
}

TEST(InputCheck, unknownKeyword_reportedWithTheNearestKeyword)
{
  const InputCheck check = check_region_keywords(R"(
cdfem_options:
  cdfem_edge_tolerence: 0.1
  capture_length: 0.2
)");
  EXPECT_TRUE(check.errors.empty()) << all(check);
  EXPECT_TRUE(has_message_with(check.unknownKeywords,
      "Unknown keyword 'cdfem_edge_tolerence' in simulation/regions/cdfem_options at (line 11, column 9).  Did you mean "
      "'cdfem_edge_tolerance'?"))
      << all(check);
  EXPECT_TRUE(has_message_with(check.unknownKeywords, "Unknown keyword 'capture_length'")) << all(check);
  EXPECT_TRUE(check.has_errors(true));
  EXPECT_FALSE(check.has_errors(false));
}

TEST(InputCheck, optionBesideAKeyword_onlyWhereThatKeywordHasItsOptionsBesideIt)
{
  // radius beside sphere: with no value is an option of the sphere; beside a nested sphere it is unknown.
  const InputCheck check = check_region_keywords(R"(
level_set_interfaces:
  - name: LS
    initial_conditions:
      - sphere:
        center: [0, 0, 0]
        radius: 0.5
      - sphere:
          center: [0, 0, 0]
          radius: 0.5
        radius: 0.6
)");
  EXPECT_TRUE(check.errors.empty()) << all(check);
  ASSERT_EQ(1u, check.unknownKeywords.size()) << all(check);
  EXPECT_TRUE(has_message_with(check.unknownKeywords, "Unknown keyword 'radius'")) << all(check);
}

// The ranges of single keywords are checked from the reference (not by the parsers): a value outside is an error,
// and a value at an inclusive bound is not.
TEST(InputCheck, valueOutsideTheRangeOfItsKeyword_errorAtTheBoundsValueInside)
{
  const InputReference & reference = krino_input_reference();
  const auto errors_for = [&reference](const std::string & path, const std::string & value)
  {
    const InputKeyword * keyword = reference.find(path);
    EXPECT_NE(nullptr, keyword) << path;
    InputCheck check;
    if (keyword != nullptr)
      check_input_value(YAML::Load(value), *keyword, check);
    return check.errors.size();
  };
  const std::string cdfem = "simulation/regions/cdfem_options/";
  const std::string surfaces = "simulation/regions/level_set_interfaces/initial_conditions/";
  for (const auto & [path, outside, inside] : std::vector<std::array<std::string, 3>>{
           {cdfem + "cdfem_edge_tolerance", "0.5", "0"},
           {cdfem + "capture_length_scale", "0", "1.e-6"},
           {cdfem + "max_edge_snap", "1.1", "1"},
           {cdfem + "max_edge_snap", "-0.1", "0"},
           {"finite_element_models/generated_mesh/mesh_size", "0", "0.1"},
           {"simulation/regions/level_set_interfaces/name/index", "-1", "0"},
           {"simulation/regions/level_set_interfaces/name/digits", "0", "1"},
           {"simulation/regions/level_set_interfaces/narrow_band_size", "-1", "0"},
           {"simulation/regions/level_set_interfaces/narrow_band_element_size_multiplier", "-1", "0"},
           {"simulation/regions/level_set_refinement_levels", "-1", "0"},
           {surfaces + "sphere/radius", "0", "1.e-6"},
           {surfaces + "cylinder/radius", "-1", "1"},
           {surfaces + "facets/scale", "0", "2"},
           {surfaces + "facets/scaleX", "-1", "2"},
           {surfaces + "binder/smooth_bridge_size", "-1", "0"}})
  {
    EXPECT_EQ(1u, errors_for(path, outside)) << path << ": " << outside;
    EXPECT_EQ(0u, errors_for(path, inside)) << path << ": " << inside;
  }
}

// Every example in the reference is a valid input from the keyword it starts at.
TEST(InputCheck, eachExampleInTheReference_isValid)
{
  const InputReference & reference = krino_input_reference();
  std::function<void(const InputKeyword &)> check_examples = [&](const InputKeyword & keyword)
  {
    for (const std::string & example : keyword.examples)
    {
      const YAML::Node document = YAML::Load(example);
      const std::string top = document.begin()->first.as<std::string>();
      // The keyword the example starts at: this one or one above it.
      const std::string path = keyword.path.substr(0, keyword.path.rfind(top) + top.size());
      const InputKeyword * topKeyword = reference.find(path);
      ASSERT_NE(nullptr, topKeyword) << keyword.path << " example starts at " << top;
      InputCheck check;
      check_input_value(document[top], *topKeyword, check);
      EXPECT_TRUE(check.errors.empty() && check.unknownKeywords.empty()) << keyword.path << " example:\n"
                                                                         << example << all(check);
    }
    for (const InputKeyword & child : keyword.keywords)
      check_examples(child);
    for (const InputKeyword & form : keyword.forms)
      check_examples(form);
    if (keyword.items)
      check_examples(*keyword.items);
  };
  check_examples(reference.root());
}

#endif

}
}
