// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_SURFACEDOMAINS_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_SURFACEDOMAINS_HPP_

#include <cstddef>

#include <stk_math/StkVector.hpp>

namespace krino {

class DomainInfo;
class DomainInfoBuilder;
class DomainsOfPoint;
class MeshFacetedSurface;
class Surface;

// The faceted surface with patches, curves and corners (MeshFacetedSurface::domains, built when it was prepared) that
// the surface is, in the spatial dimension of the domains or, for a 3D surface cutting a 2D mesh in its plane (z = 0),
// one more; else nullptr.  A transformed faceted surface is not one: its queries are in another frame, so it has one
// domain of each dimension.
//
// A 3D surface sliced by a 2D mesh has the domains of the slice, each one dimension lower than the domain it slices:
// a patch of the surface slices to a patch (the curve of the slice through it), a curve crossing the plane to a corner,
// and a corner of the surface (on the plane only by chance) to none.  Each keeps its index among the surface's
// domains, which list the corners last.
const MeshFacetedSurface * faceted_surface_with_domains(const Surface & surface, const unsigned spatialDim);

// What changes when the surface's domains might have (MeshFacetedSurface::domains_revision); 0 for a surface whose
// domains are fixed.
size_t domains_revision_of_surface(const Surface & surface);

// Adds the domains of the surface as the next surface of the builder.  A faceted surface with domains adds its patches,
// curves and corners, in that order, with their priority keys (lowest vertex coordinates) and what they bound.  Any
// other surface, including soups, unconnected, empty or transformed faceted surfaces and CSG surfaces, adds one domain
// of each dimension.  The faceted domains were built collectively, so this is the same on every processor.
void add_domains_of_surface(DomainInfoBuilder & builder, const int surfaceIndex, const Surface & surface);

// The patch of the surface that a point on it at x is on, with codimension 1: for a faceted surface with domains the
// patch of its closest facet, for any other surface its one patch.
DomainsOfPoint patch_of_point_on_surface(const DomainInfo & domainInfo,
    const int surfaceIndex,
    const Surface & surface,
    const stk::math::Vector3d & x);

// The domains of a point on a sharp feature of a faceted surface with domains (a curve or a corner, as an index of its
// domains), with the codimension of that feature.
DomainsOfPoint domains_of_point_on_feature(const DomainInfo & domainInfo, const int surfaceIndex, const int featureDomain);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_SURFACEDOMAINS_HPP_ */
