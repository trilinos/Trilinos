// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARSER_AKRI_INPUTCHECK_HPP_
#define KRINO_KRINO_PARSER_AKRI_INPUTCHECK_HPP_

#include <Akri_InputReference.hpp>
#include <Akri_YAML.hpp>

#include <string>
#include <vector>

namespace krino {

#ifdef KRINO_HAVE_YAML

// What is wrong with an input, by its input reference, each with where it is in the input.
struct InputCheck
{
  // Values of the wrong type or form, out of range or of the wrong length, values of an enum that are not among
  // its values, missing required keywords, and removed keywords.
  std::vector<std::string> errors;
  // Keywords that are not in the reference, each with the nearest keyword if one is close.
  std::vector<std::string> unknownKeywords;
  // Deprecated keywords, each with the keyword to use instead.
  std::vector<std::string> warnings;

  bool has_errors(const bool unknownKeywordsAreErrors) const
  {
    return !errors.empty() || (unknownKeywordsAreErrors && !unknownKeywords.empty());
  }
};

// Checks the input against the reference, from its root.  An enum whose values include on and off also takes the
// other spellings of a boolean (true, yes, 1, ...).
InputCheck check_input(const YAML::Node & input, const InputReference & reference);

// Checks a value of a keyword, as check_input does from the root; for the examples of a keyword, and tests.
void check_input_value(const YAML::Node & value, const InputKeyword & keyword, InputCheck & check);

#endif

}

#endif /* KRINO_KRINO_PARSER_AKRI_INPUTCHECK_HPP_ */
