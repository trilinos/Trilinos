// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputCheck.hpp>
#include <Akri_Parser.hpp>

#include <algorithm>
#include <cctype>
#include <optional>
#include <sstream>
#include <string>

namespace krino {

#ifdef KRINO_HAVE_YAML

namespace {

std::string location_of(const YAML::Node & node)
{
  const YAML::Mark mark = node.Mark();
  if (mark.is_null())
    return "";
  return " at (line " + std::to_string(mark.line + 1) + ", column " + std::to_string(mark.column + 1) + ")";
}

std::string where(const InputKeyword & keyword, const YAML::Node & value)
{
  return (keyword.path.empty() ? std::string("the input") : keyword.path) + location_of(value);
}

std::string lower_case_of_value(std::string text)
{
  std::transform(text.begin(), text.end(), text.begin(), [](const unsigned char c) { return std::tolower(c); });
  return text;
}

std::string alternatives_joined(const std::vector<std::string> & words, const std::string & last)
{
  std::string text;
  for (size_t i = 0; i < words.size(); ++i)
    text += (i == 0 ? "" : (i + 1 == words.size() ? last : ", ")) + words[i];
  return text;
}

std::string type_description(const InputKeyword & keyword)
{
  const InputKeyword & described = keyword.described();
  switch (described.type)
  {
    case InputType::STRING: return "a string";
    case InputType::REAL: return "a real number";
    case InputType::INTEGER: return "an integer";
    case InputType::BOOLEAN: return "on or off";
    case InputType::ENUM: return "one of " + alternatives_joined(described.values, " or ");
    case InputType::SEQUENCE: return "a sequence";
    case InputType::MAP: return "a map";
    case InputType::ONE_OF:
    {
      std::vector<std::string> forms;
      for (const InputKeyword & form : described.forms)
        forms.push_back(type_description(form));
      return alternatives_joined(forms, " or ");
    }
  }
  return "a value";
}

bool is_empty_value(const YAML::Node & value)
{
  return value.IsNull() || (value.IsScalar() && value.as<std::string>().empty());
}

bool is_scalar_type(const InputType type)
{
  return type == InputType::STRING || type == InputType::REAL || type == InputType::INTEGER ||
      type == InputType::BOOLEAN || type == InputType::ENUM;
}

// Whether the value has the shape of the keyword (or form): a map, a sequence or a scalar, or no value for a
// keyword whose options are beside it.
bool has_shape_of(const InputKeyword & keyword, const YAML::Node & value)
{
  const InputKeyword & described = keyword.described();
  if (described.type == InputType::ONE_OF)
    return std::any_of(described.forms.begin(), described.forms.end(),
        [&value](const InputKeyword & form) { return has_shape_of(form, value); });
  if (is_empty_value(value) && described.options != OptionsPlacement::NESTED)
    return true;
  if (described.type == InputType::MAP)
    return value.IsMap();
  if (described.type == InputType::SEQUENCE)
    return value.IsSequence();
  return value.IsScalar();
}

// Whether the keyword, given this value, has its options beside it in the map that has it.
bool has_options_beside(const InputKeyword & keyword, const YAML::Node & value)
{
  const InputKeyword & described = keyword.described();
  if (described.options != OptionsPlacement::NESTED &&
      (is_empty_value(value) || (is_scalar_type(described.type) && value.IsScalar())))
    return true;
  return std::any_of(described.forms.begin(), described.forms.end(),
      [&value](const InputKeyword & form) { return has_shape_of(form, value) && has_options_beside(form, value); });
}

// The options of a keyword that has them beside it, among its own keywords or those of its forms.
const InputKeyword * option_beside(const InputKeyword & keyword, const YAML::Node & value, const std::string & name)
{
  const InputKeyword & described = keyword.described();
  if (described.options != OptionsPlacement::NESTED &&
      (is_empty_value(value) || (is_scalar_type(described.type) && value.IsScalar())))
    if (const InputKeyword * option = described.find_keyword(name))
      return option;
  for (const InputKeyword & form : described.forms)
    if (has_shape_of(form, value))
      if (const InputKeyword * option = option_beside(form, value, name))
        return option;
  return nullptr;
}

std::string value_text(const double number)
{
  std::ostringstream text;
  text << number;
  return text.str();
}

std::optional<double> number_of(const YAML::Node & value, const InputType type)
{
  try
  {
    if (type == InputType::INTEGER)
      return double(value.as<long long>());
    return value.as<double>();
  }
  catch (const YAML::Exception &)
  {
    return std::nullopt;
  }
}

void check_bounds(const double number, const InputKeyword & keyword, const YAML::Node & value, InputCheck & check)
{
  const auto report = [&](const std::string & bound)
  {
    check.errors.push_back(where(keyword, value) + " is " + value.as<std::string>() + ", but must be " + bound + ".");
  };
  if (keyword.minimum && number < *keyword.minimum)
    report("at least " + value_text(*keyword.minimum));
  else if (keyword.exclusiveMinimum && number <= *keyword.exclusiveMinimum)
    report("more than " + value_text(*keyword.exclusiveMinimum));
  else if (keyword.maximum && number > *keyword.maximum)
    report("at most " + value_text(*keyword.maximum));
  else if (keyword.exclusiveMaximum && number >= *keyword.exclusiveMaximum)
    report("less than " + value_text(*keyword.exclusiveMaximum));
}

void check_scalar(const YAML::Node & value, const InputKeyword & keyword, InputCheck & check)
{
  if (!value.IsScalar())
  {
    check.errors.push_back(where(keyword, value) + " must be " + type_description(keyword) + ".");
    return;
  }
  const std::string text = value.as<std::string>();
  switch (keyword.type)
  {
    case InputType::STRING:
      return;
    case InputType::BOOLEAN:
      if (!Parser::parse_boolean(text))
        check.errors.push_back(where(keyword, value) + " is '" + text + "', but must be on or off (or true, false, yes, no).");
      return;
    case InputType::ENUM:
    {
      const std::string value_lower = lower_case_of_value(text);
      const bool isOnOff = std::find(keyword.values.begin(), keyword.values.end(), "on") != keyword.values.end() &&
          std::find(keyword.values.begin(), keyword.values.end(), "off") != keyword.values.end();
      if (isOnOff && Parser::parse_boolean(text))
        return;
      for (const std::string & allowed : keyword.values)
        if (lower_case_of_value(allowed) == value_lower)
          return;
      check.errors.push_back(where(keyword, value) + " is '" + text + "', but must be " + type_description(keyword) + ".");
      return;
    }
    case InputType::REAL:
    case InputType::INTEGER:
    {
      const std::optional<double> number = number_of(value, keyword.type);
      if (!number)
      {
        check.errors.push_back(where(keyword, value) + " is '" + text + "', but must be " + type_description(keyword) + ".");
        return;
      }
      check_bounds(*number, keyword, value, check);
      return;
    }
    default:
      return;
  }
}

void check_sequence(const YAML::Node & value, const InputKeyword & keyword, InputCheck & check)
{
  if (!value.IsSequence())
  {
    check.errors.push_back(where(keyword, value) + " must be a sequence.");
    return;
  }
  if (keyword.length && value.size() != *keyword.length)
    check.errors.push_back(where(keyword, value) + " has " + std::to_string(value.size()) + " values, but must have " +
        std::to_string(*keyword.length) + ".");
  const bool hasBounds = keyword.minimum || keyword.exclusiveMinimum || keyword.maximum || keyword.exclusiveMaximum;
  for (const YAML::Node & item : value)
  {
    check_input_value(item, *keyword.items, check);
    if (hasBounds && item.IsScalar())
      if (const std::optional<double> number = number_of(item, keyword.items->described().type))
        check_bounds(*number, keyword, item, check);
  }
}

// The keyword of a key of a map: one of its keywords, or an option beside one of them that is present here.
const InputKeyword * keyword_of_key(const InputKeyword & map, const YAML::Node & value, const std::string & key)
{
  if (const InputKeyword * keyword = map.find_keyword(key))
    return keyword;
  for (const auto & entry : value)
  {
    const InputKeyword * sibling = map.find_keyword(entry.first.as<std::string>());
    if (sibling != nullptr)
      if (const InputKeyword * option = option_beside(*sibling, entry.second, key))
        return option;
  }
  return nullptr;
}

bool has_key(const YAML::Node & value, const InputKeyword & keyword)
{
  if (value[keyword.name])
    return true;
  return std::any_of(keyword.aliases.begin(), keyword.aliases.end(),
      [&value](const std::string & alias) { return bool(value[alias]); });
}

void check_required(const YAML::Node & value, const InputKeyword & keywordWithRequired, const InputKeyword & map,
    InputCheck & check)
{
  for (const InputKeyword & keyword : keywordWithRequired.described().keywords)
    if (keyword.described().required && !keyword.described().removed && !has_key(value, keyword))
      check.errors.push_back(where(map, value) + " needs '" + keyword.name + "'.");
}

void check_map(const YAML::Node & value, const InputKeyword & keyword, InputCheck & check)
{
  if (is_empty_value(value) && keyword.options != OptionsPlacement::NESTED)
    return; // its options are beside it, and checked in the map that has it
  if (!value.IsMap())
  {
    check.errors.push_back(where(keyword, value) + " must be a map.");
    return;
  }

  for (const auto & entry : value)
  {
    const std::string key = entry.first.as<std::string>();
    const InputKeyword * child = keyword_of_key(keyword, value, key);
    if (child == nullptr)
    {
      std::string message = "Unknown keyword '" + key + "' in " + where(keyword, entry.first) + ".";
      if (const std::optional<std::string> nearest = nearest_keyword(keyword, key))
        message += "  Did you mean '" + *nearest + "'?";
      check.unknownKeywords.push_back(message);
      continue;
    }
    const InputKeyword & described = child->described();
    if (described.removed)
    {
      check.errors.push_back("'" + key + "' in " + where(keyword, entry.first) + " was removed" +
          retirement_text(described) + (described.replacedBy ? "; use '" + *described.replacedBy + "' instead." : "."));
      continue;
    }
    if (described.deprecated)
      check.warnings.push_back("'" + key + "' in " + where(keyword, entry.first) + " is deprecated" +
          retirement_text(described) +
          (described.replacedBy ? "; use '" + *described.replacedBy + "' instead." : ": " + described.description));
    check_input_value(entry.second, described, check);
  }

  check_required(value, keyword, keyword, check);
  for (const InputKeyword & child : keyword.keywords)
    if (has_key(value, child) && has_options_beside(child, value[child.name]))
    {
      const InputKeyword & described = child.described();
      if (described.options != OptionsPlacement::NESTED)
        check_required(value, described, keyword, check);
      for (const InputKeyword & form : described.forms)
        if (has_shape_of(form, value[child.name]) && form.options != OptionsPlacement::NESTED)
          check_required(value, form, keyword, check);
    }
}

// A value of a keyword with forms is checked as the first form of its shape it satisfies, or reported as the first
// of its shape.
void check_one_of(const YAML::Node & value, const InputKeyword & keyword, InputCheck & check)
{
  const InputKeyword * firstOfShape = nullptr;
  InputCheck firstCheck;
  for (const InputKeyword & form : keyword.forms)
  {
    if (!has_shape_of(form, value))
      continue;
    InputCheck formCheck;
    check_input_value(value, form, formCheck);
    if (formCheck.errors.empty())
    {
      check.unknownKeywords.insert(check.unknownKeywords.end(), formCheck.unknownKeywords.begin(), formCheck.unknownKeywords.end());
      check.warnings.insert(check.warnings.end(), formCheck.warnings.begin(), formCheck.warnings.end());
      return;
    }
    if (firstOfShape == nullptr)
    {
      firstOfShape = &form;
      firstCheck = formCheck;
    }
  }
  if (firstOfShape == nullptr)
  {
    check.errors.push_back(where(keyword, value) + " must be " + type_description(keyword) + ".");
    return;
  }
  check.errors.insert(check.errors.end(), firstCheck.errors.begin(), firstCheck.errors.end());
  check.unknownKeywords.insert(check.unknownKeywords.end(), firstCheck.unknownKeywords.begin(), firstCheck.unknownKeywords.end());
  check.warnings.insert(check.warnings.end(), firstCheck.warnings.begin(), firstCheck.warnings.end());
}

}

void check_input_value(const YAML::Node & value, const InputKeyword & keyword, InputCheck & check)
{
  const InputKeyword & described = keyword.described();
  switch (described.type)
  {
    case InputType::ONE_OF: check_one_of(value, described, check); return;
    case InputType::MAP: check_map(value, described, check); return;
    case InputType::SEQUENCE: check_sequence(value, described, check); return;
    default:
      if (is_empty_value(value) && described.options != OptionsPlacement::NESTED)
        return;
      check_scalar(value, described, check);
      return;
  }
}

InputCheck check_input(const YAML::Node & input, const InputReference & reference)
{
  InputCheck check;
  if (input.IsNull())
    return check;
  check_input_value(input, reference.root(), check);
  return check;
}

#endif

}
