// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_MULTIPLEEDGECROSSINGS_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_MULTIPLEEDGECROSSINGS_HPP_

#include <optional>
#include <vector>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_DomainInfo.hpp>

#include <stk_math/StkVector.hpp>

namespace krino {

// The multiple crossings of a surface to cut on the edge from x0 to x1, from the positions of its
// crossings along it (from x0): two neighbors within the close-crossing tolerance of each other are
// close crossings and are removed, pairing them from the same end in every element with the edge,
// and a crossing within the end tolerance of an end is that end, or the nearer end where the
// tolerance is more than half of the edge (CaptureTolerance::captured_end_of_edge_in_mesh_entity, as
// for the signs at the ends).  The tolerances are relative to the mesh entity holding the edge (the coordinates of its nodes), or
// to the edge where it is a mesh edge (no meshEntityCoords), as for the signs at the ends
// (set_node_signs_for_edge).  Returns the positions to cut (from x0, sorted), 0 or 1 for an end.
std::vector<double> multiple_crossing_positions_to_cut(const std::vector<double> & positionsFromNode0,
    const stk::math::Vector3d & x0,
    const stk::math::Vector3d & x1,
    const CaptureTolerance & closeCrossingTolerance,
    const CaptureTolerance & atEndTolerance,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords);

// How far from an end a multiple crossing of a surface must be to be cut, relative to the mesh
// entity holding the edge: the capture tolerance where the surface's sharp features
// are identified and cut (exact ones, or those found at a feature angle), to capture the features beside
// a node, and 0.33 of the entity otherwise (in every mode: it is not the user's capture tolerance),
// also where only topological features (domain junctions, open boundary edges) are cut.  Most multiple
// crossings of a surface whose features are not cut are beside a node already on the surface, where
// the surface crosses back just past it: cutting them adds little volume and makes slivers.  The
// callers pass whether the features are cut and some were identified
// (Surface::has_identified_sharp_features): with none cut, the capture tolerance captures nothing, and
// beside an uncaptured line where mating surfaces meet the elsewhere phase it would let the cuts cross
// the surfaces in turn, each closer to the line, until the leaves were flat.
CaptureTolerance multiple_crossing_end_tolerance(
    const bool areSharpFeaturesIdentifiedAndCut, const CaptureTolerance & captureTolerance);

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
    const stk::math::Vector3d & x0,
    const stk::math::Vector3d & x1,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & end0Domains,
    const DomainsOfPoint & end1Domains,
    const std::vector<int> & interfaceSurfaces,
    const CaptureTolerance & closeCrossingTolerance,
    const CaptureTolerance & atEndTolerance,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_MULTIPLEEDGECROSSINGS_HPP_ */
