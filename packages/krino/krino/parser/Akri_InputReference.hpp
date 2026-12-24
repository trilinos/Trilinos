// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARSER_AKRI_INPUTREFERENCE_HPP_
#define KRINO_KRINO_PARSER_AKRI_INPUTREFERENCE_HPP_

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace krino {

// The type of the value of an input keyword.
enum class InputType
{
  STRING,
  REAL,
  INTEGER,
  BOOLEAN,
  ENUM,      // a string, one of the keyword's values (compared without case)
  SEQUENCE,  // a sequence of the keyword's items, of its length if it has one
  MAP,       // the keyword's keywords
  ONE_OF     // one of the keyword's forms, each with its own type
};

std::string input_type_name(const InputType type);

// Where a map keyword's options are: nested under it, or beside it in the map that has it, with the keyword
// itself given no value (plane: with normal: and offset: next to it).
enum class OptionsPlacement { NESTED, BESIDE, EITHER };

// One keyword of the input, as the input reference describes it: what its value is, what it does, and, for a
// map, the keywords it contains.  The names of the fields follow JSON Schema where it has one (minimum,
// exclusive_maximum, required, items, ...).  A form of a keyword, or the items of a sequence, are described the
// same way, without a name of their own.
struct InputKeyword
{
  std::string name;
  std::string path;  // the names of the keywords above it and its own, joined by '/', e.g. regions/cdfem_options
  InputType type{InputType::STRING};
  std::string description;
  std::optional<std::string> defaultValue;  // as the user would write it, or a sentence where it depends on others
  std::vector<std::string> values;           // of an ENUM
  std::optional<double> minimum;
  std::optional<double> exclusiveMinimum;
  std::optional<double> maximum;
  std::optional<double> exclusiveMaximum;
  std::optional<unsigned> length;            // of a SEQUENCE
  bool required{false};
  bool deprecated{false};
  bool removed{false};                       // no longer accepted: an input with it is an error naming replaced_by
  // The date (YYYY-MM-DD) a deprecated or removed keyword was retired, its value of deprecated: or removed:, so the
  // oldest can be found and dropped (with the parser's code for it, tagged "DEPRECATED <date>").
  std::optional<std::string> retiredOn;
  std::optional<std::string> replacedBy;     // the keyword to use instead of a deprecated or removed one
  std::vector<std::string> aliases;          // other names of the keyword
  std::vector<std::string> examples;         // YAML input, each starting at this keyword or one above it
  OptionsPlacement options{OptionsPlacement::NESTED};
  std::vector<InputKeyword> keywords;        // of a MAP, or the options beside a keyword, in the order documented
  std::shared_ptr<InputKeyword> items;       // of a SEQUENCE
  std::vector<InputKeyword> forms;           // of a ONE_OF
  std::optional<std::string> sameAsPath;     // the keyword whose description this one shares
  const InputKeyword * sameAs{nullptr};      // that keyword, once the reference is read

  // The keyword whose description this is: the one it is the same as, or itself.
  const InputKeyword & described() const { return sameAs ? *sameAs : *this; }
  // The keyword of this map named name, or one of its aliases, or nullptr.
  const InputKeyword * find_keyword(const std::string & keywordName) const;
  // The same, or else an option that can be given beside one of this map's keywords (sign beside mesh:).
  const InputKeyword * find_keyword_or_option_beside(const std::string & keywordName) const;
};

// The input reference: every keyword of an input, from a YAML description of them (see Akri_KrinoInputReference.cpp
// for krino's).  A description that does not follow the format throws, naming the entry.
class InputReference
{
public:
  static InputReference from_yaml(const std::string & referenceText);

  // The keywords of the whole input, as a map with no name.
  const InputKeyword & root() const { return *myRoot; }

  // The keyword at a path of keyword names joined by '/' (the root for an empty path), or nullptr.  The path goes
  // through the items of sequences and the map forms of keywords without naming them.
  const InputKeyword * find(const std::string & path) const;

private:
  explicit InputReference(std::shared_ptr<InputKeyword> root) : myRoot(std::move(root)) {}
  std::shared_ptr<const InputKeyword> myRoot;
};

// The map a keyword's own keywords are in: the keyword itself, the items of a sequence, or the map form of a
// ONE_OF, following same_as; nullptr if it has no keywords.
const InputKeyword * keywords_of(const InputKeyword & keyword);

// " (YYYY-MM-DD)", the date a deprecated or removed keyword was retired, for messages; empty for others.
std::string retirement_text(const InputKeyword & keyword);

// The keyword named name in the value of keyword: among its keywords (following same_as), those of its forms, and
// the options that can be given beside them; nullptr if there is none.  Not among the items of a sequence, whose
// own keywords are looked up from the items.
const InputKeyword * child_keyword(const InputKeyword & keyword, const std::string & name);

// The keyword of the items of a sequence keyword (or of the sequence form of a keyword with forms), or nullptr.
const InputKeyword * items_keyword(const InputKeyword & keyword);

// The keyword of the map closest to a name that is not one of them, if one is close enough to be a likely
// misspelling.
std::optional<std::string> nearest_keyword(const InputKeyword & map, const std::string & name);

}

#endif /* KRINO_KRINO_PARSER_AKRI_INPUTREFERENCE_HPP_ */
