// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_FeatureCapture_Parser.hpp>

#include <Akri_Parser.hpp>
#include <stk_util/environment/RuntimeDoomed.hpp>
#include <stk_util/environment/RuntimeWarning.hpp>

#include <gtest/gtest.h>
#include <Akri_YAML.hpp>

#include <optional>
#include <string>
#include <vector>

namespace krino {

#ifdef KRINO_HAVE_YAML

namespace {

FeatureCaptureOptions parse_feature_capture(const std::string & yamlText)
{
  return FeatureCapture_Parser::parse(Parser::Node(YAML::Load(yamlText)));
}

}

// Without the options, the faceted bounding surfaces have no features (they are asked for), the angle for any sharp
// features asked for is 135 degrees, and surface_feature_capture is left to the rule.
TEST(FeatureCaptureParser, nothingGiven_noFacetedFeaturesAndAnAngleOf135Degrees)
{
  const FeatureCaptureOptions options = parse_feature_capture("other_option: 1\n");
  ASSERT_TRUE(options.featureAngleInDegrees);
  EXPECT_DOUBLE_EQ(135., *options.featureAngleInDegrees);
  EXPECT_FALSE(options.isFeatureAngleGiven);
  EXPECT_FALSE(options.facetedSurfaceFeatures.domainJunctions);
  EXPECT_FALSE(options.facetedSurfaceFeatures.sharpFeatures);
  EXPECT_FALSE(options.facetedSurfaceFeatures.boundaryEdges);
  EXPECT_FALSE(options.facetedSurfaceFeatures.isGiven);
  EXPECT_FALSE(options.faceted_bounding_surface_feature_angle());
  EXPECT_FALSE(options.surfaceFeatureCapture);
}

// The region's sharp_feature_angle: more than 0 and less than 180 degrees, or 0 or off to turn the features found
// at an angle off everywhere.
TEST(FeatureCaptureParser, sharpFeatureAngle_degreesOrZeroOrOffForNone)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  const FeatureCaptureOptions at120 = parse_feature_capture("sharp_feature_angle: 120\n");
  ASSERT_TRUE(at120.featureAngleInDegrees);
  EXPECT_DOUBLE_EQ(120., *at120.featureAngleInDegrees);
  EXPECT_TRUE(at120.isFeatureAngleGiven);
  for (const std::string off : {"0", "0.", "off", "OFF"})
  {
    const FeatureCaptureOptions none = parse_feature_capture("sharp_feature_angle: " + off + "\n");
    EXPECT_FALSE(none.featureAngleInDegrees) << off;
    EXPECT_TRUE(none.isFeatureAngleGiven) << off;
    EXPECT_FALSE(none.faceted_bounding_surface_feature_angle()) << off;
  }
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

TEST(FeatureCaptureParser, sharpFeatureAngleOutOfRangeOrNotANumber_dooms)
{
  for (const std::string value : {"180", "200", "-30", "abc", "135 degrees"})
  {
    const unsigned oldDoomedCount = stk::get_doomed_count();
    parse_feature_capture("sharp_feature_angle: " + value + "\n");
    EXPECT_GT(stk::get_doomed_count(), oldDoomedCount) << value;
  }
}

// faceted_surface_features: on (domain junctions and sharp features), off (none, as without it), or a map whose
// features not given are off; without sharp features the faceted bounding surfaces have no feature angle, whatever
// the region's.
TEST(FeatureCaptureParser, facetedSurfaceFeatures_onOffOrMap)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  const FeatureCaptureOptions on = parse_feature_capture("faceted_surface_features: on\n");
  EXPECT_TRUE(on.facetedSurfaceFeatures.isGiven);
  EXPECT_TRUE(on.facetedSurfaceFeatures.domainJunctions);
  EXPECT_TRUE(on.facetedSurfaceFeatures.sharpFeatures);
  EXPECT_FALSE(on.facetedSurfaceFeatures.boundaryEdges);

  const FeatureCaptureOptions off = parse_feature_capture("sharp_feature_angle: 120\nfaceted_surface_features: off\n");
  EXPECT_TRUE(off.facetedSurfaceFeatures.isGiven);
  EXPECT_FALSE(off.facetedSurfaceFeatures.domainJunctions);
  EXPECT_FALSE(off.facetedSurfaceFeatures.sharpFeatures);
  EXPECT_FALSE(off.facetedSurfaceFeatures.boundaryEdges);
  EXPECT_FALSE(off.faceted_bounding_surface_feature_angle());

  const FeatureCaptureOptions map = parse_feature_capture(
      "faceted_surface_features:\n  domain_junctions: off\n  sharp_features: on\n  boundary_edges: on\n");
  EXPECT_FALSE(map.facetedSurfaceFeatures.domainJunctions);
  EXPECT_TRUE(map.facetedSurfaceFeatures.sharpFeatures);
  EXPECT_TRUE(map.facetedSurfaceFeatures.boundaryEdges);

  const FeatureCaptureOptions sharpOnly = parse_feature_capture("faceted_surface_features:\n  sharp_features: on\n");
  EXPECT_FALSE(sharpOnly.facetedSurfaceFeatures.domainJunctions);
  EXPECT_TRUE(sharpOnly.facetedSurfaceFeatures.sharpFeatures);
  EXPECT_FALSE(sharpOnly.facetedSurfaceFeatures.boundaryEdges);
  ASSERT_TRUE(sharpOnly.faceted_bounding_surface_feature_angle());
  EXPECT_DOUBLE_EQ(135., *sharpOnly.faceted_bounding_surface_feature_angle());
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);

  for (const std::string value : {" [on]", "", " maybe"})
  {
    const unsigned doomedCount = stk::get_doomed_count();
    parse_feature_capture("faceted_surface_features:" + value + "\n");
    EXPECT_EQ(doomedCount + 1, stk::get_doomed_count()) << value;
  }
}

// Whether domain_junctions and sharp_features were given themselves, so that a surface that cannot have them is an
// error only when they were asked for: by on or off for all, or in the map.  The region's sharp_feature_angle alone
// (which smoothing and snapping use too) does not ask for the faceted surfaces' sharp features.
TEST(FeatureCaptureParser, facetedSurfaceFeatures_requestedOnlyWhenGivenThemselves)
{
  const FacetedSurfaceFeatureOptions none = parse_feature_capture("sharp_feature_angle: 120\n").facetedSurfaceFeatures;
  EXPECT_FALSE(none.are_domain_junctions_requested());
  EXPECT_FALSE(none.are_sharp_features_requested());

  const FacetedSurfaceFeatureOptions on = parse_feature_capture("faceted_surface_features: on\n").facetedSurfaceFeatures;
  EXPECT_TRUE(on.are_domain_junctions_requested());
  EXPECT_TRUE(on.are_sharp_features_requested());

  const FacetedSurfaceFeatureOptions off = parse_feature_capture("faceted_surface_features: off\n").facetedSurfaceFeatures;
  EXPECT_FALSE(off.are_domain_junctions_requested());
  EXPECT_FALSE(off.are_sharp_features_requested());

  const FacetedSurfaceFeatureOptions edgesOnly =
      parse_feature_capture("faceted_surface_features:\n  boundary_edges: on\n").facetedSurfaceFeatures;
  EXPECT_FALSE(edgesOnly.are_domain_junctions_requested());
  EXPECT_FALSE(edgesOnly.are_sharp_features_requested());

  const FacetedSurfaceFeatureOptions junctionsOnly =
      parse_feature_capture("faceted_surface_features:\n  domain_junctions: on\n  sharp_features: off\n").facetedSurfaceFeatures;
  EXPECT_TRUE(junctionsOnly.are_domain_junctions_requested());
  EXPECT_FALSE(junctionsOnly.are_sharp_features_requested());
}

TEST(FeatureCaptureParser, surfaceFeatureCapture_onOffOrOnlyDuringSnapping)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  struct Case { std::string value; SurfaceFeatureCapture capture; };
  for (const Case & c : {Case{"on", SurfaceFeatureCapture::ON}, Case{"true", SurfaceFeatureCapture::ON},
           Case{"off", SurfaceFeatureCapture::OFF}, Case{"false", SurfaceFeatureCapture::OFF},
           Case{"only_during_snapping", SurfaceFeatureCapture::ONLY_DURING_SNAPPING}})
  {
    const FeatureCaptureOptions options = parse_feature_capture("cdfem_options:\n  surface_feature_capture: " + c.value + "\n");
    ASSERT_TRUE(options.surfaceFeatureCapture) << c.value;
    EXPECT_EQ(c.capture, *options.surfaceFeatureCapture) << c.value;
  }
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// An invalid surface_feature_capture is one error, without another from the default rule it would otherwise need.
TEST(FeatureCaptureParser, invalidSurfaceFeatureCapture_oneError)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  const FeatureCaptureOptions options = parse_feature_capture("cdfem_options:\n  surface_feature_capture: sometimes\n");
  EXPECT_EQ(oldDoomedCount + 1, stk::get_doomed_count());
  EXPECT_EQ(SurfaceFeatureCapture::OFF,
      FeatureCapture_Parser::surface_feature_capture_to_use(options, FacetedBoundingSurfaceFeatures{false, true}, false));
  EXPECT_EQ(oldDoomedCount + 1, stk::get_doomed_count());
}

#endif

namespace {

const FacetedBoundingSurfaceFeatures withSharpFeatures{true, true};
const FacetedBoundingSurfaceFeatures onlyTopological{false, true};
const FacetedBoundingSurfaceFeatures noFacetedFeatures{false, false};

FeatureCaptureOptions given_capture(const std::optional<SurfaceFeatureCapture> capture)
{
  FeatureCaptureOptions options;
  options.surfaceFeatureCapture = capture;
  return options;
}

}

// Not given, the features are cut first, unless the faceted bounding surfaces have only topological features
// (junctions or boundary edges, no sharp features at an angle): then they are captured only during snapping.
TEST(FeatureCaptureParser, surfaceFeatureCaptureNotGiven_onUnlessOnlyTopologicalFacetedFeaturesWithSnappingThenOnlyDuringSnapping)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  for (const bool isSnapping : {false, true})
  {
    EXPECT_EQ(SurfaceFeatureCapture::ON, FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(std::nullopt), withSharpFeatures, isSnapping));
    EXPECT_EQ(SurfaceFeatureCapture::ON, FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(std::nullopt), noFacetedFeatures, isSnapping));
  }
  EXPECT_EQ(SurfaceFeatureCapture::ONLY_DURING_SNAPPING,
      FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(std::nullopt), onlyTopological, true));
  EXPECT_EQ(SurfaceFeatureCapture::ON,
      FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(std::nullopt), onlyTopological, false));
  EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount);
}

// Given on or off is used as given, with or without snapping and whatever the faceted features, without an error or
// a warning; only_during_snapping without snapping is always an error.
TEST(FeatureCaptureParser, surfaceFeatureCaptureGiven_usedAsGivenButOnlyDuringSnappingNeedsSnapping)
{
  for (const FacetedBoundingSurfaceFeatures & faceted : {withSharpFeatures, onlyTopological, noFacetedFeatures})
  {
    for (const bool isSnapping : {false, true})
    {
      const unsigned oldDoomedCount = stk::get_doomed_count();
      const unsigned oldWarningCount = stk::get_warning_count();
      EXPECT_EQ(SurfaceFeatureCapture::ON,
          FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(SurfaceFeatureCapture::ON), faceted, isSnapping));
      EXPECT_EQ(SurfaceFeatureCapture::OFF,
          FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(SurfaceFeatureCapture::OFF), faceted, isSnapping));
      EXPECT_EQ(stk::get_doomed_count(), oldDoomedCount) << isSnapping;
      EXPECT_EQ(stk::get_warning_count(), oldWarningCount) << isSnapping;
    }
    const unsigned oldDoomedCount = stk::get_doomed_count();
    FeatureCapture_Parser::surface_feature_capture_to_use(given_capture(SurfaceFeatureCapture::ONLY_DURING_SNAPPING), faceted, false);
    EXPECT_GT(stk::get_doomed_count(), oldDoomedCount);
  }
}

}
