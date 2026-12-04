// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_REGION_AKRI_AUTOMATICAURA_HPP_
#define KRINO_KRINO_REGION_AKRI_AUTOMATICAURA_HPP_

namespace krino {

class CDFEM_Support;
class RefinementSupport;
struct InitialMeshSmoothing;

// Whether a region's mesh needs the automatic aura on more than one processor: for snapping, for smoothing the
// initial mesh with sliding boundary nodes (the sides of the shared nodes), and for adaptive interface refinement
// whose error estimator compares the interface normals of side neighbors.
bool does_region_need_automatic_aura(const CDFEM_Support & cdfemSupport,
    const InitialMeshSmoothing & initialMeshSmoothing,
    const RefinementSupport & refinementSupport);

}

#endif /* KRINO_KRINO_REGION_AKRI_AUTOMATICAURA_HPP_ */
