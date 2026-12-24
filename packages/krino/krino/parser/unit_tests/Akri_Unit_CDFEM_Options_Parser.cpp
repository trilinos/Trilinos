// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CDFEM_Options_Parser.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_Parser.hpp>
#include "Akri_ReferenceDefaultsCheck.hpp"

#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/environment/RuntimeDoomed.hpp>
#include <stk_util/environment/RuntimeWarning.hpp>

#include <gtest/gtest.h>
#include <Akri_YAML.hpp>

#include <string>
#include <utility>
#include <vector>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

// Unit tests for CDFEM_Options_Parser::parse.  The parser reads the optional
// cdfem_options map from a region node and mutates CDFEM_Support (and
// Phase_Support) attached to the MetaData.  It takes no
// timer and needs no mesh/MPI, so a bare MetaData fixture drives every branch.
// RuntimeDoomedAdHoc increments a monotonic process-global counter rather than
// throwing; error paths capture stk::get_doomed_count() before the call and
// assert it grew, happy paths assert it is unchanged.
class CDFEMOptionsParserTest : public ::testing::Test
{
protected:
  CDFEMOptionsParserTest()
    : meta(3)
  {
    // CDFEM_Support / Phase_Support construction reaches into AuxMetaData::get,
    // which requires AuxMetaData to have been registered on the MetaData first.
    AuxMetaData::create(meta);
  }

  Parser::Node load_node(const std::string & yamlText)
  {
    return Parser::Node(YAML::Load(yamlText));
  }

  stk::mesh::MetaData meta;
};

// -----------------------------------------------------------------------------
// No cdfem_options map -> no-op
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, NoCdfemOptionsMapIsNoOp)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
some_other_option: 1
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// cdfem_edge_degeneracy_handling
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, ParsesEdgeDegeneracyHandlingSnapToNode)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: SNAP_TO_NODE
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(SNAP_TO_NODE, CDFEM_Support::get(meta).get_cdfem_edge_degeneracy_handling());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, ParsesEdgeDegeneracyHandlingSnapToInterface)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  // Case-insensitive value; also triggers the default-edge-tol-when-snapping side effect.
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE,
            CDFEM_Support::get(meta).get_cdfem_edge_degeneracy_handling());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, InvalidEdgeDegeneracyHandlingDooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: NOT_A_HANDLING
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// cdfem_edge_tolerance
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, ParsesEdgeToleranceBelowHalf)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_tolerance: 0.49
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(CaptureTolerance::relative(0.49), CDFEM_Support::get(meta).get_capture_tolerance());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}


// -----------------------------------------------------------------------------
// capture_length_scale
// -----------------------------------------------------------------------------

// The edge tolerance (the default without one) becomes a fraction of the capture length scale.
TEST_F(CDFEMOptionsParserTest, ParsesCaptureLengthScale)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  capture_length_scale: 0.002
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(CaptureTolerance::relative_to_length_scale(1.e-3, 0.002), CDFEM_Support::get(meta).get_capture_tolerance());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// The nodal size field exists only when edge_rms selects it.
TEST_F(CDFEMOptionsParserTest, captureLengthScaleOfALength_noNodalSizeField)
{
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  capture_length_scale: 0.002
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_FALSE(CDFEM_Support::get(meta).has_nodal_capture_length_scale());
  EXPECT_EQ(nullptr, meta.get_field(stk::topology::NODE_RANK, "CDFEM_NODAL_CAPTURE_LENGTH"));
}

TEST_F(CDFEMOptionsParserTest, captureLengthScaleEdgeRms_nodalToleranceOfTheNodalSizeField)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_tolerance: 0.1
  capture_length_scale: edge_rms
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);
  ASSERT_TRUE(support.has_nodal_capture_length_scale());
  EXPECT_NE(nullptr, meta.get_field(stk::topology::NODE_RANK, "CDFEM_NODAL_CAPTURE_LENGTH"));
  EXPECT_EQ(CaptureTolerance::nodal(0.1, support.get_nodal_capture_length_field()), support.get_capture_tolerance());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// The value is read without regard to case, as the input check reads it.
TEST_F(CDFEMOptionsParserTest, captureLengthScaleEdgeRmsInUpperCase_nodalTolerance)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_tolerance: 0.1
  capture_length_scale: EDGE_RMS
)yaml"), meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).has_nodal_capture_length_scale());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, captureLengthScaleNeitherALengthNorEdgeRms_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  capture_length_scale: edge_max
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount + 1);
  EXPECT_FALSE(CDFEM_Support::get(meta).has_nodal_capture_length_scale());
}

TEST_F(CDFEMOptionsParserTest, mergeThinFeaturesWithEdgeRms_on)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  capture_length_scale: edge_rms
  merge_thin_features: on
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).does_merge_thin_features());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, mergeThinFeaturesWithCaptureLengthScale_on)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  EXPECT_FALSE(CDFEM_Support::get(meta).does_merge_thin_features());

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  capture_length_scale: 0.1
  merge_thin_features: on
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).does_merge_thin_features());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, mergeThinFeaturesWithoutCaptureLengthScale_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  merge_thin_features: on
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, multipleCrossingEndTolerance_captureToleranceOrThirdOfEdge)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  EXPECT_FALSE(CDFEM_Support::get(meta).is_multiple_crossing_end_tolerance_capture_tolerance());
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  multiple_crossing_end_tolerance: capture_tolerance
)yaml"), meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).is_multiple_crossing_end_tolerance_capture_tolerance());
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  multiple_crossing_end_tolerance: third_of_edge
)yaml"), meta);
  EXPECT_FALSE(CDFEM_Support::get(meta).is_multiple_crossing_end_tolerance_capture_tolerance());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// unresolved_feature_handling
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_maxQuality_nearestEndWithoutMerging)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
  unresolved_feature_handling: max_quality
)yaml"), meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);
  EXPECT_EQ(UnresolvedFeatureHandling::MAX_QUALITY, support.get_unresolved_feature_handling());
  EXPECT_EQ(MultipleCrossingEndTolerance::NEAREST_END, support.get_multiple_crossing_end_tolerance());
  EXPECT_FALSE(support.does_snap_to_multiple_crossings());
  EXPECT_FALSE(support.does_merge_thin_features());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_balanced_thirdOfEdge)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  unresolved_feature_handling: balanced
)yaml"), meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);
  EXPECT_EQ(UnresolvedFeatureHandling::BALANCED, support.get_unresolved_feature_handling());
  EXPECT_EQ(MultipleCrossingEndTolerance::THIRD_OF_EDGE, support.get_multiple_crossing_end_tolerance());
  EXPECT_FALSE(support.does_merge_thin_features());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_absent_noSettingAndThirdOfEdge)
{
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_tolerance: 0.1
)yaml"), meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);
  EXPECT_FALSE(support.get_unresolved_feature_handling());
  EXPECT_EQ(MultipleCrossingEndTolerance::THIRD_OF_EDGE, support.get_multiple_crossing_end_tolerance());
}

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_maxCapture_captureToleranceSnappingToMultipleCrossingsAndMerging)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
  capture_length_scale: 0.1
  unresolved_feature_handling: max_capture
)yaml"), meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);
  EXPECT_EQ(UnresolvedFeatureHandling::MAX_CAPTURE, support.get_unresolved_feature_handling());
  EXPECT_EQ(MultipleCrossingEndTolerance::CAPTURE_TOLERANCE, support.get_multiple_crossing_end_tolerance());
  EXPECT_TRUE(support.does_snap_to_multiple_crossings());
  EXPECT_TRUE(support.does_merge_thin_features());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// Cutting only, max_capture does not snap (there is no snapping), but cuts to the capture tolerance and merges.
TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_maxCaptureCuttingOnly_noSnappingToMultipleCrossings)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_node
  capture_length_scale: 0.1
  unresolved_feature_handling: max_capture
)yaml"), meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);
  EXPECT_EQ(MultipleCrossingEndTolerance::CAPTURE_TOLERANCE, support.get_multiple_crossing_end_tolerance());
  EXPECT_FALSE(support.does_snap_to_multiple_crossings());
  EXPECT_TRUE(support.does_merge_thin_features());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_maxCaptureWithoutCaptureLengthScale_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  unresolved_feature_handling: max_capture
)yaml"), meta);
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount + 1);
}

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_maxCaptureWithMergingOff_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  capture_length_scale: 0.1
  merge_thin_features: off
  unresolved_feature_handling: max_capture
)yaml"), meta);
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount + 1);
}

// The setting and the dials it sets are given instead of each other.
TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandlingWithEitherDial_dooms)
{
  for (const std::string dial : {"multiple_crossing_end_tolerance: capture_tolerance", "snap_to_multiple_crossings: off"})
  {
    stk::mesh::MetaData otherMeta(3);
    AuxMetaData::create(otherMeta);
    const unsigned oldDoomedCount = stk::get_doomed_count();
    CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  unresolved_feature_handling: balanced\n  " + dial + "\n"), otherMeta);
    EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount + 1) << dial;
  }
}

TEST_F(CDFEMOptionsParserTest, unresolvedFeatureHandling_invalid_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  unresolved_feature_handling: max_fidelity
)yaml"), meta);
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount + 1);
}

TEST_F(CDFEMOptionsParserTest, multipleCrossingEndTolerance_nearestEnd)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  multiple_crossing_end_tolerance: nearest_end
)yaml"), meta);
  EXPECT_EQ(MultipleCrossingEndTolerance::NEAREST_END, CDFEM_Support::get(meta).get_multiple_crossing_end_tolerance());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, multipleCrossingEndToleranceInvalid_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  multiple_crossing_end_tolerance: half_of_edge
)yaml"), meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, snapToMultipleCrossingsWithSnappingAndCaptureToleranceAtEnds_on)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
  multiple_crossing_end_tolerance: capture_tolerance
  snap_to_multiple_crossings: on
)yaml"), meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).does_snap_to_multiple_crossings());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, snapToMultipleCrossingsWithThirdOfEdgeAtEnds_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
  snap_to_multiple_crossings: on
)yaml"), meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, snapToMultipleCrossingsCuttingOnly_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  multiple_crossing_end_tolerance: capture_tolerance
  snap_to_multiple_crossings: on
)yaml"), meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, ParsesCaptureLengthScaleWithEdgeTolerance)
{
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_tolerance: 0.1
  capture_length_scale: 0.002
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(CaptureTolerance::relative_to_length_scale(0.1, 0.002), CDFEM_Support::get(meta).get_capture_tolerance());
}


// The capture length scale and the tolerance combine in either order, as snapping's default tolerance
// is set after a capture length scale.
TEST_F(CDFEMOptionsParserTest, CaptureLengthScaleThenTolerance_combined)
{
  CDFEM_Support & support = CDFEM_Support::get(meta);
  support.set_capture_length_scale(0.002);
  support.set_capture_tolerance(CaptureTolerance::relative(0.05));
  EXPECT_EQ(CaptureTolerance::relative_to_length_scale(0.05, 0.002), support.get_capture_tolerance());
}

// -----------------------------------------------------------------------------
// max_edge_snap
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, ParsesMaxEdgeSnapInRange)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  max_edge_snap: 0.25
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_DOUBLE_EQ(0.25, CDFEM_Support::get(meta).get_max_edge_snap());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}



// -----------------------------------------------------------------------------
// cdfem_simplex_generation_method
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, ParsesSimplexGenerationMethod)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_simplex_generation_method: CUT_QUADS_BY_LARGEST_ANGLE
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(CUT_QUADS_BY_LARGEST_ANGLE, CDFEM_Support::get(meta).get_simplex_generation_method());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, InvalidSimplexGenerationMethodDooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_simplex_generation_method: NOT_A_METHOD
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// Scalar setters that never doom
// -----------------------------------------------------------------------------

// Without preserve_background_mesh_sharp_features_during_snapping, snapping preserves no sharp features of the
// background mesh; with it, those at the region's sharp_feature_angle (135 by default).
TEST_F(CDFEMOptionsParserTest, PreserveBackgroundMeshSharpFeaturesDuringSnapping_atTheRegionsAngle)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  preserve_background_mesh_sharp_features_during_snapping: off\n"), meta);
  EXPECT_DOUBLE_EQ(0., CDFEM_Support::get(meta).get_snapping_sharp_feature_angle_in_degrees());
  CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  preserve_background_mesh_sharp_features_during_snapping: on\n"), meta);
  EXPECT_DOUBLE_EQ(135., CDFEM_Support::get(meta).get_snapping_sharp_feature_angle_in_degrees());
  CDFEM_Options_Parser::parse(
      load_node("sharp_feature_angle: 120\ncdfem_options:\n  preserve_background_mesh_sharp_features_during_snapping: on\n"), meta);
  EXPECT_DOUBLE_EQ(120., CDFEM_Support::get(meta).get_snapping_sharp_feature_angle_in_degrees());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, PreserveBackgroundMeshSharpFeaturesWithTheAngleOff_dooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(
      load_node("sharp_feature_angle: off\ncdfem_options:\n  preserve_background_mesh_sharp_features_during_snapping: on\n"), meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

// The deprecated sharp_feature_angle_when_snapping still gives the angle, with a warning; with the option that
// replaces it, it is an input error.
TEST_F(CDFEMOptionsParserTest, DeprecatedSharpFeatureAngleWhenSnapping_itsAngleWithAWarningErrorWithTheNewOption)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  const unsigned oldWarningCount = stk::get_warning_count();
  CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  sharp_feature_angle_when_snapping: 90.0\n"), meta);
  EXPECT_DOUBLE_EQ(90.0, CDFEM_Support::get(meta).get_snapping_sharp_feature_angle_in_degrees());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
  EXPECT_EQ(oldWarningCount + 1, stk::get_warning_count());

  CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  sharp_feature_angle_when_snapping: 90.0\n"
                                        "  preserve_background_mesh_sharp_features_during_snapping: on\n"),
      meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, ParsesUseFacetsToPerformDecomposition)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  use_facets_to_perform_decomposition: true
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).use_facets_instead_of_levelset_fields());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// Unless surface_feature_capture is given, the features of the surfaces are cut before the surfaces (there are no
// faceted bounding surfaces here), whether snapping or only cutting.
TEST_F(CDFEMOptionsParserTest, SurfaceFeatureCaptureNotSet_cutFirst)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  for (const std::string handling : {"snap_to_node", "snap_to_interface_when_quality_allows"})
  {
    CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  cdfem_edge_degeneracy_handling: " + handling + "\n"), meta);
    EXPECT_TRUE(CDFEM_Support::get(meta).cut_sharp_features_before_surfaces()) << handling;
    EXPECT_FALSE(CDFEM_Support::get(meta).capture_sharp_features_only_during_snapping()) << handling;
    EXPECT_TRUE(CDFEM_Support::get(meta).cuts_sharp_features()) << handling;
  }
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// surface_feature_capture: on (or true) cuts the features first, off (or false) captures none, and
// only_during_snapping makes them only candidates for snapping.
TEST_F(CDFEMOptionsParserTest, ParsesSurfaceFeatureCapture)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  struct Case { std::string value; bool cutsFirst; bool onlyDuringSnapping; };
  for (const Case & c : {Case{"on", true, false}, Case{"true", true, false}, Case{"off", false, false},
           Case{"false", false, false}, Case{"only_during_snapping", true, true}})
  {
    CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows\n"
                                          "  surface_feature_capture: " + c.value + "\n"),
        meta);
    EXPECT_EQ(c.cutsFirst, CDFEM_Support::get(meta).cut_sharp_features_before_surfaces()) << c.value;
    EXPECT_EQ(c.onlyDuringSnapping, CDFEM_Support::get(meta).capture_sharp_features_only_during_snapping()) << c.value;
  }
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, SurfaceFeatureCaptureOnlyDuringSnappingWithoutSnappingOrInvalid_dooms)
{
  for (const std::string options : {"  cdfem_edge_degeneracy_handling: snap_to_node\n  surface_feature_capture: only_during_snapping\n",
           "  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows\n  surface_feature_capture: sometimes\n"})
  {
    const unsigned oldDoomedCount = stk::get_doomed_count();
    CDFEM_Options_Parser::parse(load_node("cdfem_options:\n" + options), meta);
    EXPECT_GT(stk::get_doomed_count(), oldDoomedCount) << options;
  }
}

// The removed options (cut_sharp_features_before_surfaces, capture_sharp_features_only_during_snapping, and the
// feature_capture map) are ignored.
TEST_F(CDFEMOptionsParserTest, RemovedSharpFeatureOptions_ignored)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(load_node(R"yaml(
cdfem_options:
  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
  cut_sharp_features_before_surfaces: false
  capture_sharp_features_only_during_snapping: true
  feature_capture:
    capture_sharp_features: off
)yaml"),
      meta);
  EXPECT_TRUE(CDFEM_Support::get(meta).cut_sharp_features_before_surfaces());
  EXPECT_FALSE(CDFEM_Support::get(meta).capture_sharp_features_only_during_snapping());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, ParsesNumberOfInitialDecompositionCycles)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  number_of_initial_decomposition_cycles: 3
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(3, CDFEM_Support::get(meta).get_num_initial_decomposition_cycles());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, ParsesPostCdfemRefinementLevels)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  post_cdfem_refinement_levels: 2
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(2, CDFEM_Support::get(meta).get_post_cdfem_refinement_levels());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// cdfem_edge_tolerance -- below-minimum clamps (logs) rather than dooms
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, TinyEdgeToleranceClampsWithoutDooming)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  // A tolerance below the 1e-12 minimum is clamped (with a log message), not doomed.
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  cdfem_edge_tolerance: 1.0e-20
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
  EXPECT_EQ(CaptureTolerance::relative(1.e-12), CDFEM_Support::get(meta).get_capture_tolerance());
}

// -----------------------------------------------------------------------------
// small_cluster_cleanup
// -----------------------------------------------------------------------------

TEST_F(CDFEMOptionsParserTest, SmallClusterCleanupNeitherMapNorSequenceDooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  // A bare scalar for small_cluster_cleanup is neither a map nor a sequence.
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  small_cluster_cleanup: not_a_container
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

TEST_F(CDFEMOptionsParserTest, SmallClusterCleanupSequenceMissingPhaseNamesThrows)
{
  // Sequence form, but the entry omits the required from/to/count keys.  Each
  // missing key dooms, yet the parser still emplaces an ("","",0) cleanup tuple
  // and calls Phase_Support::set_small_cluster_cleanup, which looks up the empty
  // phase name and STK_ThrowRequire's that the phase exists.  With no phases
  // registered that requirement fails, so this path surfaces as a throw.
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  small_cluster_cleanup:
    - unrelated_key: 1
)yaml");

  EXPECT_ANY_THROW(CDFEM_Options_Parser::parse(region_node, meta));
}

TEST_F(CDFEMOptionsParserTest, SmallClusterCleanupMapClusterWrongOperandCountDooms)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();

  // Map form: each cluster in convert_all_but_the_largest_cluster_of_phase_from_to
  // must be a [from_phase, to_phase] pair.  A single-element list dooms.
  Parser::Node region_node = load_node(R"yaml(
cdfem_options:
  small_cluster_cleanup:
    convert_all_but_the_largest_cluster_of_phase_from_to:
      - [only_one_phase]
)yaml");

  CDFEM_Options_Parser::parse(region_node, meta);
  EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
}

// -----------------------------------------------------------------------------
// The library's defaults and the values of the enums, as the reference documents them
// -----------------------------------------------------------------------------

std::string edge_degeneracy_handling_name(const Edge_Degeneracy_Handling handling)
{
  if (handling == SNAP_TO_NODE) return "snap_to_node";
  if (handling == SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE) return "snap_to_interface_when_quality_allows";
  return "another handling";
}

std::string multiple_crossing_end_tolerance_name(const MultipleCrossingEndTolerance endTolerance)
{
  switch (endTolerance)
  {
    case MultipleCrossingEndTolerance::THIRD_OF_EDGE: return "third_of_edge";
    case MultipleCrossingEndTolerance::CAPTURE_TOLERANCE: return "capture_tolerance";
    case MultipleCrossingEndTolerance::NEAREST_END: return "nearest_end";
  }
  return "another end tolerance";
}

// Left out, unresolved_feature_handling is not applied, and its dials are the ones balanced sets.
std::string unresolved_feature_handling_of_the_dials(const CDFEM_Support & support)
{
  stk::mesh::MetaData balancedMeta(3);
  AuxMetaData::create(balancedMeta);
  CDFEM_Support & balanced = CDFEM_Support::get(balancedMeta);
  balanced.apply_unresolved_feature_handling(UnresolvedFeatureHandling::BALANCED);
  const bool hasBalancedDials = !support.get_unresolved_feature_handling() &&
      support.get_multiple_crossing_end_tolerance() == balanced.get_multiple_crossing_end_tolerance() &&
      support.does_snap_to_multiple_crossings() == balanced.does_snap_to_multiple_crossings() &&
      support.does_merge_thin_features() == balanced.does_merge_thin_features();
  return hasBalancedDials ? "balanced" : "dials other than balanced's";
}

TEST_F(CDFEMOptionsParserTest, keywordsLeftOut_libraryHoldsTheReferenceDefaults)
{
  CDFEM_Options_Parser::parse(load_node("cdfem_options: {}\n"), meta);
  const CDFEM_Support & support = CDFEM_Support::get(meta);

  expect_library_defaults_are_the_reference_defaults("simulation/regions/cdfem_options",
      {
          {"cdfem_edge_degeneracy_handling", edge_degeneracy_handling_name(support.get_cdfem_edge_degeneracy_handling())},
          {"merge_thin_features", support.does_merge_thin_features()},
          {"unresolved_feature_handling", unresolved_feature_handling_of_the_dials(support)},
          {"multiple_crossing_end_tolerance",
              multiple_crossing_end_tolerance_name(support.get_multiple_crossing_end_tolerance())},
          {"snap_to_multiple_crossings", support.does_snap_to_multiple_crossings()},
          {"max_edge_snap", support.get_max_edge_snap()},
          {"preserve_background_mesh_sharp_features_during_snapping",
              support.get_snapping_sharp_feature_angle_in_degrees() > 0.},
          {"use_facets_to_perform_decomposition", support.use_facets_instead_of_levelset_fields()},
          {"number_of_initial_decomposition_cycles", double(support.get_num_initial_decomposition_cycles())},
          {"post_cdfem_refinement_levels", double(support.get_post_cdfem_refinement_levels())},
      },
      {"cdfem_edge_tolerance",
          "surface_feature_capture",
          "cdfem_simplex_generation_method"});
}

// The defaults stated in words: the capture tolerance is 0.001, or 0.05 when snapping.
TEST_F(CDFEMOptionsParserTest, edgeToleranceLeftOut_aThousandthOrATwentiethWhenSnapping)
{
  CDFEM_Options_Parser::parse(load_node("cdfem_options: {}\n"), meta);
  EXPECT_EQ(CaptureTolerance::relative(0.001), CDFEM_Support::get(meta).get_capture_tolerance());

  stk::mesh::MetaData snappingMeta(3);
  AuxMetaData::create(snappingMeta);
  CDFEM_Options_Parser::parse(
      load_node("cdfem_options: {cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows}\n"),
      snappingMeta);
  EXPECT_EQ(CaptureTolerance::relative(0.05), CDFEM_Support::get(snappingMeta).get_capture_tolerance());
}

// Whether the parser accepts a cdfem_options input (on a MetaData of its own), with a capture length scale that
// max_capture needs.
bool is_cdfem_options_input_accepted(const std::string & cdfemOptions)
{
  stk::mesh::MetaData meta(3);
  AuxMetaData::create(meta);
  const unsigned oldDoomedCount = stk::get_doomed_count();
  CDFEM_Options_Parser::parse(Parser::Node(YAML::Load("cdfem_options:\n" + cdfemOptions)), meta);
  return stk::get_doomed_count() == oldDoomedCount;
}

TEST(CDFEMOptionsParserValues, everyReferenceValueAccepted_anotherRejected)
{
  for (const std::string keyword : {"cdfem_edge_degeneracy_handling",
           "unresolved_feature_handling",
           "multiple_crossing_end_tolerance",
           "surface_feature_capture",
           "cdfem_simplex_generation_method"})
  {
    expect_parser_accepts_the_reference_values("simulation/regions/cdfem_options/" + keyword,
        [&](const std::string & value)
        {
          // only_during_snapping needs snapping.
          const std::string snapping =
              keyword == "surface_feature_capture" ? "  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows\n" : "";
          return is_cdfem_options_input_accepted(
              "  " + keyword + ": " + value + "\n  capture_length_scale: 1.0\n" + snapping);
        });
  }
  expect_parser_accepts_the_reference_values("simulation/regions/cdfem_options/capture_length_scale",
      [](const std::string & value) { return is_cdfem_options_input_accepted("  capture_length_scale: " + value + "\n"); });
}

// In the input, the order of cdfem_edge_tolerance and the snapping handling does not matter.
TEST_F(CDFEMOptionsParserTest, edgeToleranceBeforeSnapping_kept)
{
  CDFEM_Options_Parser::parse(load_node("cdfem_options:\n  cdfem_edge_tolerance: 0.2\n"
                                        "  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows\n"),
      meta);
  EXPECT_EQ(CaptureTolerance::relative(0.2), CDFEM_Support::get(meta).get_capture_tolerance());
}

#else

TEST(CDFEMOptionsParserTest, YamlSupportNotEnabled)
{
  GTEST_SKIP() << "KRINO_HAVE_YAML is not enabled; skipping YAML parser tests.";
}

#endif

// The option rules of CDFEM_Support, set directly (as a caller without the YAML input would).
class CDFEMSupportOptions : public ::testing::Test
{
protected:
  CDFEMSupportOptions() : meta(3) { AuxMetaData::create(meta); }
  CDFEM_Support & support() { return CDFEM_Support::get(meta); }
  stk::mesh::MetaData meta;
};

TEST_F(CDFEMSupportOptions, applyUnresolvedFeatureHandling_setsItsDialsAndRecordsTheChoice)
{
  support().apply_unresolved_feature_handling(UnresolvedFeatureHandling::MAX_QUALITY);
  EXPECT_EQ(MultipleCrossingEndTolerance::NEAREST_END, support().get_multiple_crossing_end_tolerance());
  support().set_capture_length_scale(0.1);
  support().apply_unresolved_feature_handling(UnresolvedFeatureHandling::MAX_CAPTURE);
  EXPECT_EQ(UnresolvedFeatureHandling::MAX_CAPTURE, support().get_unresolved_feature_handling().value());
  EXPECT_TRUE(support().is_multiple_crossing_end_tolerance_capture_tolerance());
  EXPECT_TRUE(support().does_merge_thin_features());
  EXPECT_TRUE(support().check_options().empty());
}

// Snapping's capture tolerance applies only where none is given, before or after it.
TEST_F(CDFEMSupportOptions, snappingCaptureTolerance_unlessOneIsGivenInEitherOrder)
{
  support().use_snapping_capture_tolerance_unless_given();
  EXPECT_EQ(CaptureTolerance::relative(0.05), support().get_capture_tolerance());
  support().set_capture_tolerance(CaptureTolerance::relative(0.2));
  EXPECT_EQ(CaptureTolerance::relative(0.2), support().get_capture_tolerance());
  support().use_snapping_capture_tolerance_unless_given();
  EXPECT_EQ(CaptureTolerance::relative(0.2), support().get_capture_tolerance());
}

TEST_F(CDFEMSupportOptions, captureLengthScaleNotMoreThanZero_throws)
{
  EXPECT_ANY_THROW(support().set_capture_length_scale(0.));
  EXPECT_ANY_THROW(support().set_capture_length_scale(-1.));
}

TEST_F(CDFEMSupportOptions, noOptionsSet_consistent)
{
  EXPECT_FALSE(support().get_unresolved_feature_handling());
  EXPECT_TRUE(support().check_options().empty());
}

TEST_F(CDFEMSupportOptions, unresolvedFeatureHandlingWithADialSet_oneErrorPerDial)
{
  support().set_multiple_crossing_end_tolerance(MultipleCrossingEndTolerance::CAPTURE_TOLERANCE);
  support().set_snap_to_multiple_crossings(false);
  support().apply_unresolved_feature_handling(UnresolvedFeatureHandling::BALANCED);
  EXPECT_EQ(2u, support().check_options().size());
}

TEST_F(CDFEMSupportOptions, mergingWithoutACaptureLengthScale_error)
{
  support().set_merge_thin_features(true);
  ASSERT_EQ(1u, support().check_options().size());
  support().set_capture_length_scale(0.1);
  EXPECT_TRUE(support().check_options().empty());
}

TEST_F(CDFEMSupportOptions, maxCaptureWithMergingOff_error)
{
  support().set_capture_length_scale(0.1);
  support().set_merge_thin_features(false);
  support().apply_unresolved_feature_handling(UnresolvedFeatureHandling::MAX_CAPTURE);
  EXPECT_EQ(1u, support().check_options().size());
}

// Set on, snapping onto multiple crossings needs snapping and the capture tolerance as the end tolerance; set by
// max_capture, it applies only when snapping (does_snap_to_multiple_crossings), without an error.
TEST_F(CDFEMSupportOptions, snapToMultipleCrossingsSetOnWithoutSnapping_errorButNotWhenMaxCaptureSetsIt)
{
  support().set_multiple_crossing_end_tolerance(MultipleCrossingEndTolerance::CAPTURE_TOLERANCE);
  support().set_snap_to_multiple_crossings(true);
  EXPECT_EQ(1u, support().check_options().size());
  support().set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  EXPECT_TRUE(support().check_options().empty());
  EXPECT_TRUE(support().does_snap_to_multiple_crossings());

  stk::mesh::MetaData otherMeta(3);
  AuxMetaData::create(otherMeta);
  CDFEM_Support & other = CDFEM_Support::get(otherMeta);
  other.set_capture_length_scale(0.1);
  other.apply_unresolved_feature_handling(UnresolvedFeatureHandling::MAX_CAPTURE);
  EXPECT_TRUE(other.check_options().empty());
  EXPECT_FALSE(other.does_snap_to_multiple_crossings());
}

} // namespace
} // namespace krino
