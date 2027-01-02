// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARSER_AKRI_KRINOINPUTREFERENCE_HPP_
#define KRINO_KRINO_PARSER_AKRI_KRINOINPUTREFERENCE_HPP_

#include <Akri_InputReference.hpp>

namespace krino {

// The reference of krino's YAML input (Akri_KrinoInputReference.cpp), read once.
const InputReference & krino_input_reference();

// Its text, in the format of Akri_InputReference.hpp (krino --input_reference yaml).
const char * krino_input_reference_yaml();

}

#endif /* KRINO_KRINO_PARSER_AKRI_KRINOINPUTREFERENCE_HPP_ */
