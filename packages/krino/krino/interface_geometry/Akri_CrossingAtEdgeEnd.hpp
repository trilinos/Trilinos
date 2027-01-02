// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_CROSSINGATEDGEEND_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_CROSSINGATEDGEEND_HPP_

#include <functional>
#include <optional>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_DomainInfo.hpp>

namespace krino {

class InterfaceGeometry;

// Merging thin features, what the decision queries: the geometry, and the crossing's domains, found only if the
// decision needs them.
struct ThinGapsOfCrossing
{
  const InterfaceGeometry & geometry;
  std::function<DomainsOfPoint()> crossingDomains;
};

// Whether the edge's ends are in decreasing order of their coordinates (less_by_coordinates_because_it_impacts_structure:
// x, then y, then z, in single precision), so that a decision about the edge made from the end with the smaller
// coordinates is the same whichever way an element gives it.
bool are_edge_ends_in_decreasing_coordinate_order(const CaptureStencil & edge);

// The end of the edge (0 or 1, as given) that captures a point on it at position (from end 0)
// (CaptureTolerance::captured_end_of_edge), decided with the ends in increasing order of their coordinates: so that a
// point captured by both (at the middle, where the tolerance is more than half of the edge) is at the end with the
// smaller coordinates, whichever way the edge is given.
std::optional<int> captured_end_of_edge_in_coordinate_order(const CaptureTolerance & tolerance,
    const CaptureStencil & edge,
    const double position,
    const std::optional<CaptureStencil> & meshEntity);

// The end of an edge (0 or 1) that a single crossing of an interface at position (from end 0) is at, or nullopt if it
// is to be cut: the end within the capture tolerance of the crossing (captured_end_of_edge_in_coordinate_order, relative
// to the mesh entity holding the edge, or the edge where it is a mesh edge), unless, merging thin features (thinGaps),
// that end is nearer geometry that doesn't meet the crossing's, across a gap wider than the tolerance
// (can_node_be_on_domains_beside_nearest_geometry).  Where the edges are cut (SubElement::determine_node_signs_on_edge).
std::optional<int> end_capturing_single_edge_crossing(const CaptureTolerance & tolerance,
    const CaptureStencil & edge,
    const double position,
    const std::optional<CaptureStencil> & meshEntity,
    const std::optional<ThinGapsOfCrossing> & thinGaps);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_CROSSINGATEDGEEND_HPP_ */
