// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputReference.hpp>
#include <Akri_KrinoInputReference.hpp>
#include <Akri_Parser.hpp>
#include <Akri_YAML.hpp>

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

Parser::Node krino_input_node(const std::string & yamlText)
{
  return Parser::Node(YAML::Load(yamlText), &krino_input_reference().root());
}

const std::string sphereInput = R"(
simulation:
  regions:
    - name: region_1
      cdfem_options:
        cdfem_edge_tolerance: 0.01
      level_set_interfaces:
        - name: LS
          initial_conditions:
            - sphere:
                center: [0, 0, 0]
                radius: 0.5
            - binder:
              type: interface
              interface_size: 0.1
)";

Parser::Node first_region(const Parser::Node & input)
{
  return *input.get_map_if_present("simulation").get_sequence_if_present("regions").begin();
}

TEST(ParserNodeReference, documentedKeywords_readWhetherPresentOrNot)
{
  const Parser::Node region = first_region(krino_input_node(sphereInput));
  double tolerance = 0.;
  EXPECT_TRUE(region.get_map_if_present("cdfem_options").get_if_present("cdfem_edge_tolerance", tolerance));
  EXPECT_DOUBLE_EQ(0.01, tolerance);

  // Absent, and below absent: still documented keywords, so not errors.
  double maxEdgeSnap = 0.;
  EXPECT_FALSE(region.get_map_if_present("cdfem_options").get_if_present("max_edge_snap", maxEdgeSnap));
  EXPECT_FALSE(region.get_map_if_present("output").get_if_present("database_name"));
}

TEST(ParserNodeReference, undocumentedKeyword_throwsNamingWhereItIsRead)
{
  const Parser::Node region = first_region(krino_input_node(sphereInput));
  try
  {
    region.get_map_if_present("cdfem_options").get_if_present("cdfem_edge_tolerence");
    FAIL() << "expected an undocumented keyword to throw";
  }
  catch (const std::logic_error & e)
  {
    const std::string message = e.what();
    EXPECT_NE(std::string::npos, message.find("'cdfem_edge_tolerence'"));
    EXPECT_NE(std::string::npos, message.find("simulation/regions/cdfem_options"));
    EXPECT_NE(std::string::npos, message.find("Akri_KrinoInputReference.cpp"));
  }
  // Also where the section is absent from the input.
  EXPECT_THROW(region.get_map_if_present("output").get_if_present("data_base_name"), std::logic_error);
}

TEST(ParserNodeReference, sequenceItemsFormsAndOptionsBeside_readTheirKeywords)
{
  const Parser::Node region = first_region(krino_input_node(sphereInput));
  const Parser::Node levelSet = *region.get_sequence_if_present("level_set_interfaces").begin();
  const Parser::Node conditions = levelSet.get_sequence_if_present("initial_conditions");
  auto condition = conditions.begin();

  // A surface, nested, in the map form of an initial condition.
  const Parser::Node sphere = (*condition).get_options_if_present("sphere");
  double radius = 0.;
  EXPECT_TRUE(sphere.get_if_present("radius", radius));
  EXPECT_DOUBLE_EQ(0.5, radius);
  EXPECT_THROW(sphere.get_if_present("radiuss"), std::logic_error);

  // binder: with its options beside it, in the initial condition's map.
  ++condition;
  const Parser::Node binderCondition = *condition;
  EXPECT_TRUE(binderCondition.get_null_if_present("binder"));
  std::string binderType;
  EXPECT_TRUE(binderCondition.get_if_present("type", binderType));
  EXPECT_EQ("interface", binderType);
}

// A node made without a keyword, from a snippet of YAML, is not checked.
TEST(ParserNodeReference, uncheckedNode_readsAnyKeyword)
{
  const Parser::Node unchecked(YAML::Load("anything: 1\n"));
  EXPECT_NO_THROW(unchecked.get_if_present("anything"));
  EXPECT_NO_THROW(unchecked.get_if_present("nothing"));
}

#endif

}
}
