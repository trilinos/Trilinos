// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_FeatureCapture_Parser.hpp>

#include <algorithm>
#include <cctype>
#include <sstream>
#include <string>

#include <Akri_Parser.hpp>
#include <stk_util/environment/RuntimeDoomed.hpp>

namespace krino {

namespace {

std::string lower_case(std::string value)
{
  std::transform(value.begin(), value.end(), value.begin(), ::tolower);
  return value;
}

// The degrees in the value, if it is a number and nothing else.
std::optional<double> degrees_of_value(const std::string & value)
{
  std::istringstream in(value);
  double degrees = 0.;
  if (!(in >> degrees)) return std::nullopt;
  in >> std::ws;
  if (!in.eof()) return std::nullopt;
  return degrees;
}

void parse_feature_angle(const Parser::Node & regionNode, FeatureCaptureOptions & options)
{
  const Parser::Node angleNode = regionNode.get_scalar_if_present("sharp_feature_angle");
  if (!angleNode) return;
  options.isFeatureAngleGiven = true;
  const std::string value = angleNode.as<std::string>();
  const std::optional<double> degrees = degrees_of_value(value);
  if (lower_case(value) == "off" || (degrees && *degrees == 0.))
    options.featureAngleInDegrees.reset();
  else if (degrees && *degrees > 0. && *degrees < 180.)
    options.featureAngleInDegrees = *degrees;
  else
    stk::RuntimeDoomedAdHoc() << "sharp_feature_angle must be 0 or off, or more than 0 and less than 180 degrees, not "
                              << value << ". " << angleNode.info() << "\n";
}

void parse_faceted_surface_features(const Parser::Node & regionNode, FeatureCaptureOptions & options)
{
  const Parser::Node featuresNode = regionNode.get_if_present("faceted_surface_features");
  if (!featuresNode) return;
  FacetedSurfaceFeatureOptions & features = options.facetedSurfaceFeatures;
  features.isGiven = true;
  const std::optional<bool> isOn =
      (featuresNode.is_scalar() && !featuresNode.is_empty_scalar()) ? Parser::parse_boolean(featuresNode.as<std::string>()) : std::nullopt;
  if (isOn)
  {
    features.isDomainJunctionsGiven = true;
    features.isSharpFeaturesGiven = true;
    features.domainJunctions = *isOn;
    features.sharpFeatures = *isOn;
    features.boundaryEdges = false;
    return;
  }
  if (!featuresNode.is_map())
  {
    stk::RuntimeDoomedAdHoc() << "faceted_surface_features must be on, off, or a map of domain_junctions, "
                                 "sharp_features and boundary_edges. "
                              << featuresNode.info() << "\n";
    return;
  }
  features.isDomainJunctionsGiven = featuresNode.get_if_present("domain_junctions", features.domainJunctions);
  features.isSharpFeaturesGiven = featuresNode.get_if_present("sharp_features", features.sharpFeatures);
  featuresNode.get_if_present("boundary_edges", features.boundaryEdges);
}

void parse_surface_feature_capture(const Parser::Node & regionNode, FeatureCaptureOptions & options)
{
  const Parser::Node cdfemNode = regionNode.get_map_if_present("cdfem_options");
  if (!cdfemNode) return;
  const Parser::Node captureNode = cdfemNode.get_scalar_if_present("surface_feature_capture");
  if (!captureNode) return;
  const std::string value = captureNode.as<std::string>();
  if (lower_case(value) == "only_during_snapping")
    options.surfaceFeatureCapture = SurfaceFeatureCapture::ONLY_DURING_SNAPPING;
  else if (const std::optional<bool> isOn = Parser::parse_boolean(value))
    options.surfaceFeatureCapture = *isOn ? SurfaceFeatureCapture::ON : SurfaceFeatureCapture::OFF;
  else
  {
    options.isSurfaceFeatureCaptureInvalid = true;
    stk::RuntimeDoomedAdHoc() << "surface_feature_capture must be on, off or only_during_snapping, not " << value
                              << ". " << captureNode.info() << "\n";
  }
}

}

FeatureCaptureOptions FeatureCapture_Parser::parse(const Parser::Node & regionNode)
{
  FeatureCaptureOptions options;
  parse_feature_angle(regionNode, options);
  parse_faceted_surface_features(regionNode, options);
  parse_surface_feature_capture(regionNode, options);
  return options;
}

SurfaceFeatureCapture FeatureCapture_Parser::surface_feature_capture_to_use(const FeatureCaptureOptions & options,
    const FacetedBoundingSurfaceFeatures & facetedFeatures,
    const bool isSnapping)
{
  if (options.isSurfaceFeatureCaptureInvalid) return SurfaceFeatureCapture::OFF;
  const std::optional<SurfaceFeatureCapture> & given = options.surfaceFeatureCapture;
  if (given == SurfaceFeatureCapture::ONLY_DURING_SNAPPING && !isSnapping)
  {
    stk::RuntimeDoomedAdHoc() << "surface_feature_capture: only_during_snapping needs snapping "
                                 "(cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows).\n";
    return SurfaceFeatureCapture::OFF;
  }
  if (given) return *given;
  // Only topological faceted features (domain junctions or open boundary edges, not sharp features at an angle):
  // with snapping, captured only during snapping; cut only, cut before the surfaces (where the multiple crossings
  // beside them are cut coarsely, as the surfaces' own sharp features aren't identified).
  if (facetedFeatures.are_only_topological() && isSnapping) return SurfaceFeatureCapture::ONLY_DURING_SNAPPING;
  return SurfaceFeatureCapture::ON;
}

}
