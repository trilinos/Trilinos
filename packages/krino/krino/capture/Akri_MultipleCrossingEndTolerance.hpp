// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_CAPTURE_AKRI_MULTIPLECROSSINGENDTOLERANCE_HPP_
#define KRINO_KRINO_CAPTURE_AKRI_MULTIPLECROSSINGENDTOLERANCE_HPP_

namespace krino {

// Where a multiple crossing of a surface (one the signs at the ends of its edge do not show) goes, where the
// surface's sharp features are not identified and cut (multiple_crossing_end_tolerance):
// - THIRD_OF_EDGE: to an end of the edge if within a third of the mesh entity holding it, else it is cut;
// - CAPTURE_TOLERANCE: to an end if within the capture tolerance of it, else it is cut, capturing thin layers to
//   the tolerance;
// - NEAREST_END: always to the nearer end, so that none is cut, for the best quality, moving the captured surface by
//   up to half an edge.
enum class MultipleCrossingEndTolerance
{
  THIRD_OF_EDGE,
  CAPTURE_TOLERANCE,
  NEAREST_END
};

}

#endif /* KRINO_KRINO_CAPTURE_AKRI_MULTIPLECROSSINGENDTOLERANCE_HPP_ */
