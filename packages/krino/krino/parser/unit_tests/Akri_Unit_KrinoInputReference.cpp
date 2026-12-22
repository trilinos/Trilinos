// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_KrinoInputReference.hpp>
#include <Akri_YAML.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <set>
#include <sstream>
#include <vector>
#include <string>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

void for_each_keyword(const InputKeyword & keyword, const std::function<void(const InputKeyword &)> & visit)
{
  visit(keyword);
  for (const InputKeyword & child : keyword.keywords)
    for_each_keyword(child, visit);
  for (const InputKeyword & form : keyword.forms)
    for_each_keyword(form, visit);
  if (keyword.items)
    for_each_keyword(*keyword.items, visit);
}

TEST(KrinoInputReference, reads)
{
  EXPECT_NO_THROW(krino_input_reference());
  EXPECT_NE(nullptr, krino_input_reference().find("simulation/regions/cdfem_options/cdfem_edge_tolerance"));
}

bool is_keyword_or_above_it(const InputKeyword & keyword, const std::string & name)
{
  const std::string path = "/" + keyword.path + "/";
  return path.find("/" + name + "/") != std::string::npos;
}

std::string number_text(const double number)
{
  std::ostringstream text;
  text << number;
  return text.str();
}

// A keyword's bounds are data, shown with its description by krino --input_help and the manual, so its description
// does not repeat them: they would be a second copy that can disagree.
TEST(KrinoInputReference, descriptions_doNotRepeatTheirKeywordsBounds)
{
  for_each_keyword(krino_input_reference().root(),
      [](const InputKeyword & keyword)
      {
        const std::string & description = keyword.description;
        std::vector<std::string> restatements;
        if (keyword.minimum)
          restatements.insert(restatements.end(), {"at least " + number_text(*keyword.minimum)});
        if (keyword.exclusiveMinimum)
          restatements.insert(restatements.end(), {"more than " + number_text(*keyword.exclusiveMinimum),
              "greater than " + number_text(*keyword.exclusiveMinimum)});
        if (keyword.maximum)
          restatements.insert(restatements.end(), {"at most " + number_text(*keyword.maximum)});
        if (keyword.exclusiveMaximum)
          restatements.insert(restatements.end(), {"less than " + number_text(*keyword.exclusiveMaximum)});
        if (keyword.minimum && keyword.maximum)
          for (const char * joiner : {" to ", " or ", " and "})
            restatements.push_back(number_text(*keyword.minimum) + joiner + number_text(*keyword.maximum));
        if (keyword.exclusiveMinimum && *keyword.exclusiveMinimum == 0.)
          restatements.insert(restatements.end(), {"Positive", "positive."});
        if (keyword.minimum && *keyword.minimum == 0.)
          restatements.insert(restatements.end(), {"non-negative", "Non-negative"});
        for (const std::string & restatement : restatements)
        {
          EXPECT_EQ(std::string::npos, description.find(restatement))
              << keyword.path << ": the description repeats its bound (" << restatement << ")";
        }
      });
}

// Each example is YAML that starts at its keyword or at a keyword above it, to show where it goes.
TEST(KrinoInputReference, eachExample_isYamlOfItsKeywordOrOneAboveIt)
{
  for_each_keyword(krino_input_reference().root(),
      [](const InputKeyword & keyword)
      {
        for (const std::string & example : keyword.examples)
        {
          YAML::Node document;
          ASSERT_NO_THROW(document = YAML::Load(example)) << keyword.path << " example:\n" << example;
          ASSERT_TRUE(document.IsMap() && document.size() == 1) << keyword.path << " example:\n" << example;
          EXPECT_TRUE(is_keyword_or_above_it(keyword, document.begin()->first.as<std::string>()))
              << keyword.path << " example:\n" << example;
        }
      });
}

// The parser groups' tests compare the library's defaults with the reference's (keywordsLeftOut_..., for each of these
// maps) and parse each value of each enum (everyReferenceValueAccepted_...): a map with a new default, or a new enum,
// needs its check there and its entry here.
TEST(KrinoInputReference, everyDefaultAndEnum_checkedByItsParsersTests)
{
  const std::string region = "simulation/regions";
  const std::string levelSet = region + "/level_set_interfaces";
  const std::string initialConditions = levelSet + "/initial_conditions";
  const std::set<std::string> mapsWithCheckedDefaults{"finite_element_models",
      "finite_element_models/generated_mesh",
      "simulation",
      region,
      region + "/cdfem_options",
      region + "/faceted_surface_features",
      region + "/smooth_initial_mesh",
      region + "/output",
      region + "/surface_shell_output",
      levelSet,
      initialConditions,
      initialConditions + "/sphere",
      initialConditions + "/plane",
      initialConditions + "/facets",
      initialConditions + "/random",
      initialConditions + "/binder"};
  const std::set<std::string> checkedEnums{"finite_element_models/generated_mesh/element_type",
      "finite_element_models/generated_mesh/mesh_type",
      region + "/sharp_feature_angle",
      region + "/smooth_initial_mesh/boundary_nodes",
      region + "/cdfem_options/cdfem_edge_degeneracy_handling",
      region + "/cdfem_options/capture_length_scale",
      region + "/cdfem_options/unresolved_feature_handling",
      region + "/cdfem_options/multiple_crossing_end_tolerance",
      region + "/cdfem_options/surface_feature_capture",
      region + "/cdfem_options/cdfem_simplex_generation_method",
      levelSet + "/semilagrangian_algorithm",
      levelSet + "/redistance_method",
      initialConditions,
      initialConditions + "/composition_method",
      initialConditions + "/facets/format",
      initialConditions + "/facets/sign_method",
      initialConditions + "/binder/type"};

  for_each_keyword(krino_input_reference().root(),
      [&](const InputKeyword & keyword)
      {
        if (keyword.path.empty()) return;
        if (keyword.defaultValue)
        {
          const std::string map = keyword.path.substr(0, std::min(keyword.path.size(), keyword.path.rfind('/')));
          EXPECT_EQ(1u, mapsWithCheckedDefaults.count(map)) << keyword.path << ": its default is not checked";
        }
        const bool isEnum = keyword.type == InputType::ENUM ||
            std::any_of(keyword.forms.begin(),
                keyword.forms.end(),
                [](const InputKeyword & form) { return form.type == InputType::ENUM; });
        if (isEnum)
        {
          EXPECT_EQ(1u, checkedEnums.count(keyword.path)) << keyword.path << ": its values are not checked";
        }
      });
}

#endif

}
}
