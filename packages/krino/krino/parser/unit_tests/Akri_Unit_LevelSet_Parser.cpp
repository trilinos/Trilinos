// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.


#include <Akri_LevelSet_Parser.hpp>
#include <Akri_Parser.hpp>
#include "Akri_ReferenceDefaultsCheck.hpp"
#include <Akri_AuxMetaData.hpp>
#include <Akri_LevelSet.hpp>
#include <Akri_Surface_Manager.hpp>

#include <stk_mesh/base/FieldBase.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/diag/Timer.hpp>

#include <stk_util/environment/RuntimeDoomed.hpp>

#include <gtest/gtest.h>
#include <Akri_YAML.hpp>

#include <string>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

class SurfaceNameParserTest : public ::testing::Test
{
protected:
  std::string parse_name(const std::string & yamlText)
  {
    return parse_level_set_or_bounding_surface_name(Parser::Node(YAML::Load(yamlText)));
  }
};

TEST_F(SurfaceNameParserTest, PlainName)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  EXPECT_EQ("LS1", parse_name("name: LS1\n"));
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(SurfaceNameParserTest, MissingNameIsEmptyWithoutDooming)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  EXPECT_EQ("", parse_name("distance_variable: D\n"));
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(SurfaceNameParserTest, PrefixIndexAndDigits)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  EXPECT_EQ("LS01", parse_name("name:\n  prefix: LS\n  index: 1\n  digits: 2\n"));
  EXPECT_EQ("LS10", parse_name("name: {prefix: LS, index: 10, digits: 2}\n"));
  EXPECT_EQ("LS007", parse_name("name: {prefix: LS, index: 7, digits: 3}\n"));
  EXPECT_EQ("LS0", parse_name("name: {prefix: LS, index: 0, digits: 1}\n"));
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(SurfaceNameParserTest, PrefixIndexAndMaxIndex)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  EXPECT_EQ("LS01", parse_name("name:\n  prefix: LS\n  index: 1\n  max_index: 39\n"));
  EXPECT_EQ("LS39", parse_name("name: {prefix: LS, index: 39, max_index: 39}\n"));
  EXPECT_EQ("LS000", parse_name("name: {prefix: LS, index: 0, max_index: 100}\n"));
  EXPECT_EQ("LS9", parse_name("name: {prefix: LS, index: 9, max_index: 9}\n"));
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(SurfaceNameParserTest, InvalidComposedNameIsEmptyAndDooms)
{
  for (const std::string yamlText : {
      "name: {index: 1, digits: 2}\n",                          // no prefix
      "name: {prefix: LS, digits: 2}\n",                        // no index
      "name: {prefix: LS, index: 1}\n",                         // neither digits nor max_index
      "name: {prefix: LS, index: 1, digits: 2, max_index: 39}\n", // both
      "name: {prefix: LS, index: 100, digits: 2}\n",            // index too wide for digits
      "name: {prefix: LS, index: 40, max_index: 39}\n",         // index above max_index
      "name: {prefix: LS, index: one, digits: 2}\n"})           // non-integer index
  {
    const unsigned oldDoomedCount = stk::get_doomed_count();
    EXPECT_EQ("", parse_name(yamlText)) << yamlText;
    EXPECT_GT(stk::get_doomed_count(), oldDoomedCount) << yamlText;
  }
}

// A level set whose initial surface has a motion is initialized from it again at each step.
class LevelSetMotionParserTest : public ::testing::Test
{
protected:
  LevelSetMotionParserTest() : meta(3)
  {
    auto & coords = meta.declare_field<double>(stk::topology::NODE_RANK, "coordinates", 1);
    stk::mesh::put_field_on_mesh(coords, meta.universal_part(), 3, nullptr);
    meta.set_coordinate_field(&coords);
    AuxMetaData::get_or_create(meta);
  }

  LevelSet & parse_level_set(const std::string & levelSetContents)
  {
    const std::string yamlText = "level_set_interfaces:\n- name: LS\n" + levelSetContents;
    LevelSet_Parser::parse(Parser::Node(YAML::Load(yamlText)), meta, timer);
    return Surface_Manager::get(meta).get_levelset("LS");
  }

  stk::mesh::MetaData meta;
  stk::diag::Timer timer{"LS Parser Timer", sierra::Diag::sierraTimer()};
};

TEST_F(LevelSetMotionParserTest, movingInitialSurface_reinitializedEveryStep)
{
  const LevelSet & ls = parse_level_set(
      "  initial_conditions:\n"
      "  - sphere:\n"
      "    center: [0,0,0]\n"
      "    radius: 0.5\n"
      "    motion:\n"
      "      translational_velocity: [1, 0, 0]\n");
  EXPECT_TRUE(ls.get_reinitialize_every_step());
}

TEST_F(LevelSetMotionParserTest, movingSurfaceInCsgTree_reinitializedEveryStep)
{
  const LevelSet & ls = parse_level_set(
      "  csg_initialization:\n"
      "    union:\n"
      "    - sphere:\n"
      "      center: [0,0,0]\n"
      "      radius: 0.5\n"
      "    - sphere:\n"
      "      center: [1,0,0]\n"
      "      radius: 0.5\n"
      "      motion:\n"
      "        translational_velocity: [1, 0, 0]\n");
  EXPECT_TRUE(ls.get_reinitialize_every_step());
}

TEST_F(LevelSetMotionParserTest, stringFunctionOfTime_reinitializedEveryStep)
{
  const LevelSet & ls = parse_level_set(
      "  initial_conditions:\n"
      "  - string_function:\n"
      "    expression: \"x - t\"\n");
  EXPECT_TRUE(ls.get_reinitialize_every_step());
}

TEST_F(LevelSetMotionParserTest, stringFunctionNotOfTime_notReinitialized)
{
  const LevelSet & ls = parse_level_set(
      "  initial_conditions:\n"
      "  - string_function:\n"
      "    expression: \"x - 0.5\"\n");
  EXPECT_FALSE(ls.get_reinitialize_every_step());
}

TEST_F(LevelSetMotionParserTest, staticInitialSurface_notReinitialized)
{
  const LevelSet & ls = parse_level_set(
      "  initial_conditions:\n"
      "  - sphere:\n"
      "    center: [0,0,0]\n"
      "    radius: 0.5\n");
  EXPECT_FALSE(ls.get_reinitialize_every_step());
}

TEST_F(LevelSetMotionParserTest, motionAndInterfaceVelocity_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  parse_level_set(
      "  interface_velocity: [\"1\",\"0\",\"0\"]\n"
      "  initial_conditions:\n"
      "  - sphere:\n"
      "    center: [0,0,0]\n"
      "    radius: 0.5\n"
      "    motion:\n"
      "      translational_velocity: [1, 0, 0]\n");
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// The library's defaults and the values of the enums, as the reference documents them
// -----------------------------------------------------------------------------

std::string redistance_method_name(const Redistance_Method method)
{
  if (method == CLOSEST_POINT) return "closest_point";
  if (method == FAST_MARCHING) return "fast_marching";
  if (method == FAST_ITERATIVE) return "fast_iterative";
  return "another method";
}

std::string semilagrangian_algorithm_name(const SemiLagrangianAlgorithm algorithm)
{
  if (algorithm == NON_ADAPTIVE_SINGLE_STEP) return "non_adaptive_single_step";
  if (algorithm == ADAPTIVE_SINGLE_STEP) return "adaptive_single_step";
  if (algorithm == ADAPTIVE_PREDICTOR_CORRECTOR) return "adaptive_predictor_corrector";
  return "another algorithm";
}

using LevelSetParserDefaults = LevelSetMotionParserTest;

TEST_F(LevelSetParserDefaults, keywordsLeftOut_libraryHoldsTheReferenceDefaults)
{
  const LevelSet & ls = parse_level_set("");

  expect_library_defaults_are_the_reference_defaults("simulation/regions/level_set_interfaces",
      {
          {"semilagrangian_algorithm", semilagrangian_algorithm_name(ls.get_semilagrangian_algorithm())},
          {"redistance_method", redistance_method_name(ls.get_redistance_method())},
          {"perform_initial_redistance", ls.does_perform_initial_redistance()},
          {"initial_offset_distance", ls.get_ic_offset()},
          {"initial_scale_factor", ls.get_ic_scale()},
      },
      {"distance_variable", "narrow_band_size"});

  const std::string initialConditions = "simulation/regions/level_set_interfaces/initial_conditions";
  expect_library_defaults_are_the_reference_defaults(initialConditions,
      {},
      {"composition_method"});
  expect_library_defaults_are_the_reference_defaults(initialConditions + "/binder",
      {},
      {"smooth_bridge_size", "smooth_bridge_offset", "other_ls_scale_factor", "root_smooth_bridge"});
}

// Whether the level set parser accepts a level set with these contents, on a MetaData of its own.
bool is_level_set_input_accepted(const std::string & levelSetContents)
{
  stk::mesh::MetaData meta(3);
  auto & coords = meta.declare_field<double>(stk::topology::NODE_RANK, "coordinates", 1);
  stk::mesh::put_field_on_mesh(coords, meta.universal_part(), 3, nullptr);
  meta.set_coordinate_field(&coords);
  AuxMetaData::get_or_create(meta);
  stk::diag::Timer timer{"LS Parser Timer", sierra::Diag::sierraTimer()};

  const unsigned oldDoomedCount = stk::get_doomed_count();
  LevelSet_Parser::parse(
      Parser::Node(YAML::Load("level_set_interfaces:\n- name: LS\n" + levelSetContents)), meta, timer);
  return stk::get_doomed_count() == oldDoomedCount;
}

TEST(LevelSetParserValues, everyReferenceValueAccepted_anotherRejected)
{
  const std::string levelSet = "simulation/regions/level_set_interfaces/";
  for (const std::string keyword : {"semilagrangian_algorithm", "redistance_method"})
  {
    expect_parser_accepts_the_reference_values(levelSet + keyword,
        [&](const std::string & value) { return is_level_set_input_accepted("  " + keyword + ": " + value + "\n"); });
  }
  expect_parser_accepts_the_reference_values(levelSet + "initial_conditions/composition_method",
      [](const std::string & value)
      { return is_level_set_input_accepted("  initial_conditions:\n  - composition_method: " + value + "\n"); });
  expect_parser_accepts_the_reference_values(levelSet + "initial_conditions/binder/type",
      [](const std::string & value)
      {
        return is_level_set_input_accepted(
            "  initial_conditions:\n  - binder:\n    type: " + value + "\n    interface_size: 0.1\n");
      });
}

#else

TEST(SurfaceNameParserTest, YamlSupportNotEnabled)
{
  GTEST_SKIP() << "KRINO_HAVE_YAML is not enabled; skipping YAML parser tests.";
}

#endif

} // namespace
} // namespace krino
