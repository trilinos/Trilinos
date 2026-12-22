// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputReferenceOutput.hpp>
#include <Akri_KrinoInputReference.hpp>
#include <Akri_YAML.hpp>

#include <gtest/gtest.h>

#include <functional>
#include <string>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

const std::string outputTestReference = R"(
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
          cdfem_edge_tolerance:
            type: real
            minimum: 1.e-12
            exclusive_maximum: 0.5
            default: 0.001
            description: The fraction of an entity's size within which a crossing is captured.
          cut_sharp_features_before_surfaces:
            removed: 2026-11-23
            replaced_by: surface_feature_capture
            description: Removed.
      other_options:
        same_as: regions/cdfem_options
)";

TEST(InputReferenceOutput, helpOfAMap_keywordsWithValueTypeAndDescriptionIndented)
{
  const InputReference reference = InputReference::from_yaml(outputTestReference);
  const std::string help = input_help_text(*reference.find("regions/cdfem_options"));
  EXPECT_EQ(
      "cdfem_options:\n"
      "  # map\n"
      "  # How the mesh is decomposed.\n"
      "  # Example:\n"
      "  #   cdfem_options:\n"
      "  #     cdfem_edge_tolerance: 0.01\n"
      "  cdfem_edge_tolerance: 0.001\n"
      "    # real, at least 1e-12 and less than 0.5\n"
      "    # The fraction of an entity's size within which a crossing is captured.\n",
      help);
}

TEST(InputReferenceOutput, helpOfTheInput_sequenceItemsAndSharedDescriptions)
{
  const InputReference reference = InputReference::from_yaml(outputTestReference);
  const std::string help = input_help_text(reference.root());
  EXPECT_NE(std::string::npos, help.find("regions:\n  # sequence of maps\n  # The regions.\n  - name:\n      # string; required\n"))
      << help;
  EXPECT_NE(std::string::npos, help.find("    other_options:\n      # Same as regions/cdfem_options")) << help;
  EXPECT_EQ(std::string::npos, help.find("cut_sharp_features_before_surfaces")) << help;
}

TEST(InputReferenceOutput, rst_aSectionPerMapAndALinkTargetPerKeyword)
{
  const InputReference reference = InputReference::from_yaml(outputTestReference);
  const std::string rst = input_reference_rst(reference, "Generated for a test.");
  EXPECT_EQ(0u, rst.find(".. Generated for a test.\n")) << rst;
  EXPECT_NE(std::string::npos, rst.find(".. _input-regions-cdfem_options-keywords:\n\nregions/cdfem_options\n---------------------\n"))
      << rst;
  EXPECT_NE(std::string::npos, rst.find(".. _input-regions-cdfem_options-cdfem_edge_tolerance:\n\n``cdfem_edge_tolerance``\n"
      "   *real, at least 1e-12 and less than 0.5; default 0.001*\n")) << rst;
  EXPECT_NE(std::string::npos, rst.find("``cut_sharp_features_before_surfaces``\n   *removed (2026-11-23); use surface_feature_capture*\n")) << rst;
  EXPECT_NE(std::string::npos, rst.find("``other_options``\n   Same as :ref:`input-regions-cdfem_options`.\n")) << rst;
  EXPECT_NE(std::string::npos, rst.find(".. code-block:: yaml\n\n   cdfem_options:\n     cdfem_edge_tolerance: 0.01\n")) << rst;
}

TEST(InputReferenceOutput, keywordsNamed_byPathOrByName)
{
  const InputReference & reference = krino_input_reference();
  ASSERT_EQ(1u, keywords_named(reference, "simulation/regions/cdfem_options").size());
  EXPECT_EQ(1u, keywords_named(reference, "cdfem_options").size());
  EXPECT_LT(1u, keywords_named(reference, "radius").size());  // sphere and cylinder
  EXPECT_TRUE(keywords_named(reference, "no_such_keyword").empty());
}

// The help and the manual's page of krino's reference have every keyword (each once in the manual).
TEST(InputReferenceOutput, krinoReference_everyKeywordInTheHelpAndOnceInTheManual)
{
  const InputReference & reference = krino_input_reference();
  const std::string help = input_help_text(reference.root());
  const std::string rst = input_reference_rst(reference, "Generated for a test.");
  std::function<void(const InputKeyword &)> check = [&](const InputKeyword & keyword)
  {
    for (const InputKeyword & child : keyword.keywords)
    {
      const std::string label = ".. _input-" + [&]() { std::string p = child.path; for (char & c : p) if (c == '/') c = '-'; return p; }() + ":\n";
      size_t count = 0;
      for (size_t pos = rst.find(label); pos != std::string::npos; pos = rst.find(label, pos + 1))
        ++count;
      EXPECT_EQ(1u, count) << child.path;
      if (!child.described().removed)
      {
        EXPECT_NE(std::string::npos, help.find(child.name + ":")) << child.path;
      }
      if (!child.sameAs)
        check(child);
    }
    for (const InputKeyword & form : keyword.forms)
      check(form);
    if (keyword.items && !keyword.items->sameAs)
      check(*keyword.items);
  };
  check(reference.root());
}

#endif

}
}
