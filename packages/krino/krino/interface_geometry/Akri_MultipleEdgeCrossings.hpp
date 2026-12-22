// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_MULTIPLEEDGECROSSINGS_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_MULTIPLEEDGECROSSINGS_HPP_

#include <array>
#include <optional>
#include <vector>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_MultipleCrossingEndTolerance.hpp>
#include <Akri_DomainInfo.hpp>

#include <stk_math/StkVector.hpp>

namespace krino {

// The end (0 or 1, of the edge's two nodes) a crossing at this position (from node 0) is at, with this end tolerance
// relative to the mesh entity holding the edge (or the edge, with no meshEntity): the end it is within the tolerance
// of, the nearer one where the tolerance is more than half of the edge; without a tolerance the nearer end; at the
// middle, either way, the one with the smaller coordinates (are_edge_ends_in_decreasing_coordinate_order).  None where it is farther from both.  The same in
// every element with the edge, as multiple_crossing_positions_to_cut decides.
std::optional<int> end_of_edge_at_crossing(const double positionFromNode0,
    const CaptureStencil & edge,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity);

// The ordinary crossings of an edge with an end on the interface within the capture tolerance (isEndCaptured): those
// the signs at its ends, by distance, do show, found only because such an end has no side.  One at a captured end by
// the end tolerance (end_of_edge_at_crossing) is that end and is dropped; the others are kept, to be cut with the
// capture tolerance at the ends (multiple_crossing_positions_to_cut), which keeps them off the other end.  Returns the
// positions kept (from node 0, in the given order).
std::vector<double> ordinary_crossings_beside_captured_ends(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const std::array<bool, 2> & isEndCaptured,
    const std::optional<CaptureTolerance> & endTolerance,
    const std::optional<CaptureStencil> & meshEntity);

// The multiple crossings of a surface to cut on the edge (its two nodes), from the positions of its
// crossings along it (from node 0): two neighbors within the capture tolerance of each other are
// close crossings and are removed, pairing them from the same end in every element with the edge,
// and a crossing within the end tolerance of an end is that end, or the nearer end where the
// tolerance is more than half of the edge (CaptureTolerance::captured_end_of_edge, as
// for the signs at the ends); without an end tolerance every crossing is the nearer end; one at the middle is the end
// with the smaller coordinates either way, so that every element with the edge decides the same.  The
// tolerances are relative to the mesh entity holding the edge (the coordinates of its nodes), or
// to the edge where it is a mesh edge (no meshEntity), as for the signs at the ends
// (set_node_signs_for_edge).  Returns the positions to cut (from node 0, sorted), 0 or 1 for an end.
std::vector<double> multiple_crossing_positions_to_cut(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity);

// A multiple crossing to cut (multiple_crossings_to_cut): where it is cut (from node 0; 0 or 1 for an end), where the
// crossing it is was found, and whether it is at an end only by the end tolerance, found beyond the capture tolerance
// of that end (absorbed from beyond it), as decided with the end, in the same order of the edge's ends.
struct MultipleCrossingToCut
{
  double position;
  double foundPosition;
  bool isAtEndFromBeyondCaptureTolerance;
};

// The same as multiple_crossing_positions_to_cut, each with the crossing found that it is, sorted by position.
std::vector<MultipleCrossingToCut> multiple_crossings_to_cut(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity);

// How far from an end a multiple crossing of a surface must be to be cut, relative to the mesh entity holding the
// edge:
// - the capture tolerance where the surface's sharp features are identified and cut (whatever is chosen, so that the
//   captured features are kept), or where multiple_crossing_end_tolerance: capture_tolerance is chosen;
// - nullopt for nearest_end: every multiple crossing goes to the nearer end of its edge, and none is cut;
// - otherwise 0.33 of the entity (in every mode, not the user's capture tolerance), which moves the captured surface by
//   up to a third of an edge.
// Most multiple crossings of a surface whose features are not cut are beside a node already on the surface, where the
// surface crosses back just past it: cutting them adds little volume and makes slivers.  With no features cut, the
// capture tolerance would let cuts beside an uncaptured line where mating surfaces meet the elsewhere phase cross the
// surfaces in turn, each closer to the line, until the leaves were flat; merging thin features stops that.  (The
// ordinary crossings found beside a captured end are not multiple crossings: Mesh_Element cuts them with the capture
// tolerance.)
std::optional<CaptureTolerance> multiple_crossing_end_tolerance(const bool areSharpFeaturesIdentifiedAndCut,
    const MultipleCrossingEndTolerance chosen,
    const CaptureTolerance & captureTolerance);

// Whether an edge whose ends have these domains is a chord of the interface of these surfaces (both
// ends are on each of them, on any of their domains): part of its linear approximation.  Where a curved
// surface crosses the chord is its curvature, as on any edge, and cutting there would only make chords
// that cross it again, without end, so a chord has no multiple crossings to cut.
bool edge_is_chord_of_interface(const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces);

// The positions to cut (multiple_crossing_positions_to_cut) without an end (0 or 1) whose node is
// already on each of the interface's surfaces: the crossing there is that node.
std::vector<double> multiple_crossing_positions_to_insert(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity);
// The same, each with the crossing found that it is (multiple_crossings_to_cut).
std::vector<MultipleCrossingToCut> multiple_crossings_to_insert(const std::vector<double> & positionsFromNode0,
    const CaptureStencil & edge,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces,
    const CaptureTolerance & captureTolerance,
    const std::optional<CaptureTolerance> & atEndTolerance,
    const std::optional<CaptureStencil> & meshEntity);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_MULTIPLEEDGECROSSINGS_HPP_ */
