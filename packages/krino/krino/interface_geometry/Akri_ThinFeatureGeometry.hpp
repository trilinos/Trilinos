// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_THINFEATUREGEOMETRY_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_THINFEATUREGEOMETRY_HPP_

#include <functional>
#include <optional>
#include <vector>

#include <Akri_DomainInfo.hpp>
#include <Akri_ThinFeatureMerge.hpp>

#include <stk_math/StkVector.hpp>

namespace krino {

class InterfaceGeometry;
class Surface;

// The geometry of the surfaces' domains for the thin-feature rules (decide_thin_feature_merge), from queries of the
// surfaces at points.  A faceted surface with domains in the domains' dimension answers for its patches, curves and
// corners (MeshFacetedSurface::closest_point_on_domains); any other surface with closest-point normals for its one
// patch; nothing else answers (the curves and corners of surfaces without domains, faceted surfaces sliced by a 2D
// mesh).  The surfaces are indexed as the domains' surfaces, and must be prepared for the points; for faceted surfaces,
// with a minimum query padding of at least the search distance, so that every processor answers the same.

// The geometry of a point on these domains at x: that of its highest-priority domain, if the point has that domain's
// codimension (a point on two crossing surfaces does not), linearized at x, with the distance from it searched within
// searchDistance.  nullopt if no surface answers.
std::optional<GeometryOfDomains> geometry_of_point_on_surfaces(const std::vector<const Surface *> & surfaces,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const stk::math::Vector3d & x,
    const double searchDistance);

// The nearest geometry to x, closer than searchDistance, of a domain that isIncluded accepts, as the point there (its
// local geometry is the closest point).  Ties go to priority.  nullopt if there is none, or no surface answers.
std::optional<GeometryOfDomains> nearest_geometry_of_domains(const std::vector<const Surface *> & surfaces,
    const DomainInfo & domainInfo,
    const std::function<bool(DomainId)> & isIncluded,
    const stk::math::Vector3d & x,
    const double searchDistance);

// The nearest geometry to x, closer than searchDistance, of a domain that has priority over every domain of the point
// and meets none of them (do_any_domains_meet), as the point there: its local geometry is the closest point, so that
// a location is near it by its distance alone.  Ties go to priority.  nullopt if there is none, or no surface answers.
std::optional<GeometryOfDomains> nearest_geometry_with_priority_over(const std::vector<const Surface *> & surfaces,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & pointDomains,
    const stk::math::Vector3d & x,
    const double searchDistance);

// Whether a point on these domains at x, in a stencil with these coordinates (the tolerance's reference), has nearby
// geometry of higher priority (decide_thin_feature_merge with no candidate nodes drops it): then it is not to be
// captured, snapped to or cut, as the geometry of higher priority represents it.  By the point's location and the geometry's
// queries alone, so the same wherever and whenever it is asked.
bool is_point_near_geometry_of_higher_priority(const InterfaceGeometry & geometry,
    const CaptureTolerance & tolerance,
    const DomainsOfPoint & domains,
    const stk::math::Vector3d & x,
    const CaptureStencil & stencil);

// The domains a node at x is captured by beside thin geometry: where geometry of two domains that don't meet is closer
// than searchDistance, and the gap between them is too (the other within searchDistance of the node's closest point on
// the nearer: a gap or wall closing), both, merged with the nearby ones of higher priority than them up
// to the highest (merged_domains_of_point), so the node is on the geometry of highest priority even where another is
// nearer, and on the other too, as a node at mating surfaces is.  nullopt beside the geometry of one domain, or of
// domains that meet: such a node is captured as without thin features.
std::optional<DomainsOfPoint> domains_capturing_node_beside_thin_geometry(const InterfaceGeometry & geometry,
    const stk::math::Vector3d & x,
    const double searchDistance);

// Whether a node at x, merging thin features, may be on these domains as well as on the geometry nearest it (within
// searchDistance): yes if that geometry is of domains that meet these, or there is none (or no surface answers); if it
// is of domains that don't meet these, only where the gap between them closes, these domains' geometry being within
// searchDistance of the node's closest point on the nearest geometry.  So a gap closes by its width, not by whether a
// node is in it within the tolerance of both sides.
bool can_node_be_on_domains_beside_nearest_geometry(const InterfaceGeometry & geometry,
    const DomainsOfPoint & domains,
    const stk::math::Vector3d & x,
    const double searchDistance);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_THINFEATUREGEOMETRY_HPP_ */
