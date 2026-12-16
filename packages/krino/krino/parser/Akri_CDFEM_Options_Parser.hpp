// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_CDFEM_Options_Parser_h
#define Akri_CDFEM_Options_Parser_h

namespace krino { namespace Parser { class Node; } }
namespace krino { struct FeatureCaptureOptions; }
namespace krino { struct FacetedBoundingSurfaceFeatures; }
namespace stk { namespace mesh { class MetaData; } }

namespace krino {
namespace CDFEM_Options_Parser {
  // The region's cdfem_options, with its sharp features (FeatureCapture_Parser) parsed here.
  void parse(const Parser::Node & node, stk::mesh::MetaData & meta);
  // The same, with its sharp features as the region parsed them, and what its faceted bounding surfaces have.
  void parse(const Parser::Node & node,
      stk::mesh::MetaData & meta,
      const FeatureCaptureOptions & featureCapture,
      const FacetedBoundingSurfaceFeatures & facetedFeatures);
}
}

#endif // Akri_CDFEM_Options_Parser_h
