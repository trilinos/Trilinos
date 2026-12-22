// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARSER_AKRI_INPUTREFERENCEOUTPUT_HPP_
#define KRINO_KRINO_PARSER_AKRI_INPUTREFERENCEOUTPUT_HPP_

#include <Akri_InputReference.hpp>

#include <string>
#include <vector>

namespace krino {

// The keywords a name given to --input_help means: the keyword at that path, or else every keyword with that name.
std::vector<const InputKeyword *> keywords_named(const InputReference & reference, const std::string & pathOrName);

// The reference as annotated YAML, for krino --input_help: each keyword with its value (its default, or the kind of
// value), its type and constraints, and its description, with its keywords below it, so that it can be copied into
// an input.  Starts at keyword (the whole input for the root).  A keyword described elsewhere (same_as) refers there.
std::string input_help_text(const InputKeyword & keyword);

// The reference as reStructuredText for krino's manual: a section for each map of keywords, a definition of each
// keyword with a link target (input-<path with '-'>), and the examples.  header is written first, as a comment.
std::string input_reference_rst(const InputReference & reference, const std::string & header);

// A short description of a keyword's value: its type, constraints and whether it is required or deprecated.
std::string input_value_summary(const InputKeyword & keyword);

}

#endif /* KRINO_KRINO_PARSER_AKRI_INPUTREFERENCEOUTPUT_HPP_ */
