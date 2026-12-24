// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_DECOMP_AKRI_MULTIPLECROSSINGSETTINGS_HPP_
#define KRINO_KRINO_DECOMP_AKRI_MULTIPLECROSSINGSETTINGS_HPP_

#include <Akri_CaptureTolerance.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_MultipleCrossingEndTolerance.hpp>

namespace krino {

class InterfaceGeometry;

// The settings of one decomposition for the crossings that cutting finds beyond the signs at the ends of the leaf
// edges (multiple crossings, and crossings beside ends on the interface) and for merging thin features: built once
// from the options (multiple_crossing_settings) and passed to every decision that needs them.
struct MultipleCrossingSettings
{
  // The geometry being decomposed, queried for a crossing at an end already on its geometry and for thin features.
  const InterfaceGeometry & geometry;
  CaptureTolerance captureTolerance;
  bool areSharpFeaturesCut;
  MultipleCrossingEndTolerance endTolerance;
  bool doesMergeThinFeatures;
};

inline MultipleCrossingSettings multiple_crossing_settings(const CDFEM_Support & cdfemSupport,
    const InterfaceGeometry & geometry)
{
  return MultipleCrossingSettings{geometry,
      cdfemSupport.get_capture_tolerance(),
      cdfemSupport.cuts_sharp_features(),
      cdfemSupport.get_multiple_crossing_end_tolerance(),
      cdfemSupport.does_merge_thin_features()};
}

}

#endif /* KRINO_KRINO_DECOMP_AKRI_MULTIPLECROSSINGSETTINGS_HPP_ */
