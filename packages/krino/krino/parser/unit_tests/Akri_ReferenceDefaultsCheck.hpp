// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARSER_UNIT_TESTS_AKRI_REFERENCEDEFAULTSCHECK_HPP_
#define KRINO_KRINO_PARSER_UNIT_TESTS_AKRI_REFERENCEDEFAULTSCHECK_HPP_

#include <Akri_KrinoInputReference.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <string>
#include <variant>
#include <vector>

// Checks that the library and the input reference agree: the library holds the defaults (shared with the Sierra
// syntax), and the reference documents them, so each parser group's tests compare the two.

namespace krino {

// What the library holds for a keyword an input leaves out: a switch, a number, or an enum's value as the input names
// it.
using LibraryValue = std::variant<bool, double, std::string>;

struct LibraryDefault
{
  std::string keyword;
  LibraryValue value;
};

inline std::string library_value_text(const LibraryValue & value)
{
  if (const bool * flag = std::get_if<bool>(&value)) return *flag ? "on" : "off";
  if (const double * number = std::get_if<double>(&value)) return std::to_string(*number);
  return std::get<std::string>(value);
}

inline bool is_reference_default(const LibraryValue & value, const std::string & referenceDefault)
{
  if (const double * number = std::get_if<double>(&value))
  {
    try
    {
      size_t numberLength = 0;
      const double referenceNumber = std::stod(referenceDefault, &numberLength);
      return numberLength == referenceDefault.size() && referenceNumber == *number;
    }
    catch (const std::exception &)
    {
      return false;
    }
  }
  return library_value_text(value) == referenceDefault;
}

// Expects each keyword of a map (by its path in the reference, as "simulation/regions/cdfem_options") that the
// reference gives a default either to be in libraryDefaults, holding that default, or to be among the keywords with
// other defaults, which their own tests check: stated in words (as one depending on other options), or not held by
// the library (the parser passes a value on).
inline void expect_library_defaults_are_the_reference_defaults(const std::string & mapPath,
    const std::vector<LibraryDefault> & libraryDefaults,
    const std::vector<std::string> & keywordsWithOtherDefaults)
{
  const InputKeyword * map = krino_input_reference().find(mapPath);
  ASSERT_NE(nullptr, map) << mapPath;
  const InputKeyword * keywords = keywords_of(*map);
  ASSERT_NE(nullptr, keywords) << mapPath << " has no keywords";

  for (const LibraryDefault & libraryDefault : libraryDefaults)
  {
    const InputKeyword * keyword = keywords->find_keyword(libraryDefault.keyword);
    ASSERT_NE(nullptr, keyword) << mapPath << "/" << libraryDefault.keyword << " is not in the reference";
    ASSERT_TRUE(keyword->defaultValue) << keyword->path << " has no default in the reference";
    EXPECT_TRUE(is_reference_default(libraryDefault.value, *keyword->defaultValue))
        << keyword->path << ": the library holds " << library_value_text(libraryDefault.value)
        << ", the reference documents " << *keyword->defaultValue;
  }

  const auto is_checked = [&](const std::string & name)
  {
    return std::any_of(libraryDefaults.begin(),
        libraryDefaults.end(),
        [&](const LibraryDefault & libraryDefault) { return libraryDefault.keyword == name; });
  };
  const auto has_other_default = [&](const std::string & name)
  {
    return std::find(keywordsWithOtherDefaults.begin(), keywordsWithOtherDefaults.end(), name) !=
        keywordsWithOtherDefaults.end();
  };
  for (const std::string & name : keywordsWithOtherDefaults)
  {
    const InputKeyword * keyword = keywords->find_keyword(name);
    EXPECT_TRUE(keyword && keyword->defaultValue) << mapPath << "/" << name << " has no default in the reference";
  }
  for (const InputKeyword & keyword : keywords->keywords)
  {
    if (keyword.defaultValue)
    {
      EXPECT_TRUE(is_checked(keyword.name) || has_other_default(keyword.name))
          << keyword.path << ": compare the library's default with the reference's, or list it among the other defaults";
    }
  }
}

// The values the reference allows an enum keyword, or the enum form of a keyword (or of a sequence's items) with
// several forms.
inline std::vector<std::string> reference_enum_values(const InputKeyword & keyword)
{
  if (keyword.type == InputType::ENUM) return keyword.values;
  for (const InputKeyword & form : keyword.forms)
    if (form.type == InputType::ENUM) return form.values;
  if (keyword.items) return reference_enum_values(*keyword.items);
  return {};
}

// Expects a parser to accept each value the reference allows an enum keyword (by its path), and to reject a value it
// does not: isAccepted parses an input giving the keyword that value.
inline void expect_parser_accepts_the_reference_values(const std::string & keywordPath,
    const std::function<bool(const std::string &)> & isAccepted)
{
  const InputKeyword * keyword = krino_input_reference().find(keywordPath);
  ASSERT_NE(nullptr, keyword) << keywordPath;
  const std::vector<std::string> values = reference_enum_values(*keyword);
  ASSERT_FALSE(values.empty()) << keywordPath << " is not an enum";
  for (const std::string & value : values)
    EXPECT_TRUE(isAccepted(value)) << keywordPath << ": " << value << " is not accepted";
  EXPECT_FALSE(isAccepted("not_a_value")) << keywordPath << ": a value the reference does not allow is accepted";
}

}

#endif /* KRINO_KRINO_PARSER_UNIT_TESTS_AKRI_REFERENCEDEFAULTSCHECK_HPP_ */
