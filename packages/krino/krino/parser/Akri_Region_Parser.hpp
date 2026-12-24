// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_Region_Parser_h
#define Akri_Region_Parser_h

#include <Akri_InitialMeshSmoothing.hpp>

namespace krino { class Simulation; class RefinementSupport; }
#include <optional>

namespace krino { namespace Parser { class Node; } }

namespace krino {
namespace Region_Parser {
 void parse(const Parser::Node & node, Simulation & simulation);

 // The region's refinement options (initial, level set and interface refinement, and rebalancing), each set only if
 // given.
 void parse_refinement(const Parser::Node & regionNode, RefinementSupport & refinementSupport);

 // The region's smooth_initial_mesh: absent or false, no smoothing; true, or a block whose options are
 // all optional (boundary_nodes: fixed, slide_respecting_domain_junctions (the default), or
 // slide_respecting_domain_junctions_and_sharp_features), smoothing.  Sliding respecting the sharp
 // features too uses the region's sharp_feature_angle (FeatureCapture_Parser), parsed here.
 InitialMeshSmoothing parse_initial_mesh_smoothing(const Parser::Node & regionNode);
 // The same, with the region's sharp_feature_angle as the region parsed it (none if off).
 InitialMeshSmoothing parse_initial_mesh_smoothing(const Parser::Node & regionNode,
     const std::optional<double> & sharpFeatureAngleInDegrees);
}
}

#endif // Akri_Region_Parser_h
