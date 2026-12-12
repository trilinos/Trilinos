// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARSER_AKRI_FEATURECAPTURE_PARSER_HPP_
#define KRINO_KRINO_PARSER_AKRI_FEATURECAPTURE_PARSER_HPP_

#include <optional>

namespace krino { namespace Parser { class Node; } }

namespace krino {

// The features the faceted bounding surfaces have (the region's faceted_surface_features): where their domains meet
// (with two or more of them), their sharp features at the feature angle, and their open boundary edges.  None unless
// asked for: given as on (domain junctions and sharp features), off (none, the default), or a map of the three.
struct FacetedSurfaceFeatureOptions
{
  bool domainJunctions{false};
  bool sharpFeatures{false};
  bool boundaryEdges{false};
  bool isGiven{false};
  // Whether the input gave domain_junctions or sharp_features itself (in the map, or as on or off for all), so that
  // a surface that cannot have them is an input error rather than skipped.
  bool isDomainJunctionsGiven{false};
  bool isSharpFeaturesGiven{false};

  bool are_domain_junctions_requested() const { return domainJunctions && isDomainJunctionsGiven; }
  bool are_sharp_features_requested() const { return sharpFeatures && isSharpFeaturesGiven; }
};

// How the features of the surfaces are captured (cdfem_options: surface_feature_capture): cut before the surfaces,
// not at all, or only as candidates for snapping.
enum class SurfaceFeatureCapture
{
  ON,
  OFF,
  ONLY_DURING_SNAPPING
};

// The region's sharp features: its sharp_feature_angle (in degrees, 135 by default: the angle of the sharp features
// wherever they are asked for; 0 or off turns them off everywhere), its faceted_surface_features, and its
// cdfem_options: surface_feature_capture, if given.
struct FeatureCaptureOptions
{
  std::optional<double> featureAngleInDegrees{135.};
  bool isFeatureAngleGiven{false};
  FacetedSurfaceFeatureOptions facetedSurfaceFeatures;
  std::optional<SurfaceFeatureCapture> surfaceFeatureCapture;
  // An invalid surface_feature_capture was given (and reported), so no default applies.
  bool isSurfaceFeatureCaptureInvalid{false};

  // The feature angle of the faceted bounding surfaces: none unless they have sharp features at an angle.
  std::optional<double> faceted_bounding_surface_feature_angle() const
  {
    return facetedSurfaceFeatures.sharpFeatures ? featureAngleInDegrees : std::nullopt;
  }
};

// What the faceted bounding surfaces have, as parsed: sharp features at an angle (some connected faceted bounding
// surface has them), and topological features (where two or more of them meet, or their open boundary edges).
struct FacetedBoundingSurfaceFeatures
{
  bool hasSharpFeaturesAtAngle{false};
  bool hasTopologicalFeatures{false};
  // Only topological features: the surfaces' own sharp edges and corners are not identified.
  bool are_only_topological() const { return hasTopologicalFeatures && !hasSharpFeaturesAtAngle; }
};

namespace FeatureCapture_Parser {
FeatureCaptureOptions parse(const Parser::Node & regionNode);

// The surface_feature_capture to use: as given, or by default on, unless the faceted bounding surfaces have only
// topological features and there is snapping, when they are captured only during snapping.  only_during_snapping
// without snapping is an input error.
SurfaceFeatureCapture surface_feature_capture_to_use(const FeatureCaptureOptions & options,
    const FacetedBoundingSurfaceFeatures & facetedFeatures,
    const bool isSnapping);
}

}

#endif /* KRINO_KRINO_PARSER_AKRI_FEATURECAPTURE_PARSER_HPP_ */
