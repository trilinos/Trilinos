// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_EXODUSNAMELENGTH_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_EXODUSNAMELENGTH_HPP_

namespace krino {

// The longest part and field names krino reads and writes in Exodus files (the Ioss property
// MAXIMUM_NAME_LENGTH), so that names longer than Exodus's default of 32 characters are kept whole.
constexpr int MAXIMUM_EXODUS_NAME_LENGTH = 180;

}

#endif
