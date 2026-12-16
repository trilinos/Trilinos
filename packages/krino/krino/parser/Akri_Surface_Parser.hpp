// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_Surface_Parser_h
#define Akri_Surface_Parser_h
#include <functional>
#include <memory>
#include <optional>

namespace stk { namespace diag { class Timer; } }
namespace stk { namespace mesh { class MetaData; } }
namespace krino { namespace Parser { class Node; } }
namespace krino { class Surface; }

namespace krino {
// The sharp feature angle (in degrees) that the region gives a faceted bounding surface (FeatureCapture_Parser), and
// whether the input asked for the sharp features (faceted_surface_features gave sharp_features on).  A faceted
// surface without connected facets (merge_coincident_vertices: false) cannot have sharp features: an input error if
// they were asked for, otherwise it has no features at an angle (the region's angle may be for smoothing alone).
struct FacetedSurfaceFeatureAngle
{
  double degrees;
  bool isRequested;
};

// The sharp features the region gives a faceted bounding surface (the region's faceted_surface_features): at the
// feature angle, if any, and its open boundary edges, if they are features (an input error for an unconnected
// surface).  None for other surfaces.
struct FacetedSurfaceSharpFeatures
{
  std::optional<FacetedSurfaceFeatureAngle> featureAngle;
  bool areBoundaryEdgesFeatures{false};
};

namespace Surface_Parser {
  // The surface, with these sharp features if it is faceted.
  std::shared_ptr<Surface> parse(const Parser::Node & parserNode,
      const stk::mesh::MetaData & meta,
      const stk::diag::Timer & parentTimer,
      const FacetedSurfaceSharpFeatures & facetedFeatures = FacetedSurfaceSharpFeatures{});
}
}

#endif // Akri_Surface_Parser_h
