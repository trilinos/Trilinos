// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_LevelSet_Parser_h
#define Akri_LevelSet_Parser_h

namespace krino { namespace Parser { class Node; } }
namespace krino { class Surface; }
namespace krino { struct FeatureCaptureOptions; }
namespace krino { struct FacetedBoundingSurfaceFeatures; }
namespace stk { namespace diag { class Timer; } }
namespace stk { namespace mesh { class MetaData; } }

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace krino {
// Name of a level set or bounding surface from the name key of its input: either given directly
//   name: LS01
// or composed of a prefix and an index zero-padded to a number of digits, given directly or as the
// number of digits of the largest index
//   name: {prefix: LS, index: 1, digits: 2}       -> LS01
//   name: {prefix: LS, index: 1, max_index: 39}   -> LS01
// Returns an empty name if name is absent or invalid (dooming if invalid).
std::string parse_level_set_or_bounding_surface_name(const Parser::Node & surfaceNode);

namespace LevelSet_Parser {
  void parse(const Parser::Node & region_node, stk::mesh::MetaData & meta, const stk::diag::Timer & parentTimer);
}

namespace BoundingSurface_Parser {
  // The region's bounding surfaces, the faceted ones with its sharp features as the region parsed them
  // (FeatureCapture_Parser); returns what the faceted ones have.
  FacetedBoundingSurfaceFeatures parse(const Parser::Node & region_node,
      stk::mesh::MetaData & meta,
      const stk::diag::Timer & parentTimer,
      const FeatureCaptureOptions & featureCapture);
  // For faceted_surface_features: domain_junctions, makes the faceted surfaces (MeshFacetedSurface) among the named
  // bounding surfaces a group of MeetingFacetedSurfaces, with the features where their domains meet, if there are
  // two or more; returns whether there are.  One that is not connected (merge_coincident_vertices: false) or moves
  // is left out, an input error if domain_junctions was given.
  bool capture_features_where_faceted_domains_meet(
      const std::vector<std::pair<std::string, std::shared_ptr<Surface>>> & namedBoundingSurfaces,
      const bool isOptionGiven);
}
}

#endif // Akri_LevelSet_Parser_h
