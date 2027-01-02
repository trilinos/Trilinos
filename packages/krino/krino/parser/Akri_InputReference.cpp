// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputReference.hpp>
#include <Akri_YAML.hpp>

#include <algorithm>
#include <cctype>
#include <array>
#include <functional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace krino {

namespace {

constexpr std::array<std::pair<InputType, const char *>, 8> inputTypeNames{{
    {InputType::STRING, "string"},
    {InputType::REAL, "real"},
    {InputType::INTEGER, "integer"},
    {InputType::BOOLEAN, "boolean"},
    {InputType::ENUM, "enum"},
    {InputType::SEQUENCE, "sequence"},
    {InputType::MAP, "map"},
    {InputType::ONE_OF, "one_of"}}};

std::size_t edit_distance(const std::string & a, const std::string & b)
{
  std::vector<std::size_t> previous(b.size() + 1);
  std::vector<std::size_t> current(b.size() + 1);
  for (std::size_t j = 0; j <= b.size(); ++j)
    previous[j] = j;
  for (std::size_t i = 1; i <= a.size(); ++i)
  {
    current[0] = i;
    for (std::size_t j = 1; j <= b.size(); ++j)
    {
      const std::size_t substitution = previous[j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1);
      current[j] = std::min({previous[j] + 1, current[j - 1] + 1, substitution});
    }
    std::swap(previous, current);
  }
  return previous[b.size()];
}

// The maps a keyword's own keywords can be in: itself, its items, or its forms, following same_as.
void append_maps_of(const InputKeyword & keyword, std::vector<const InputKeyword *> & maps)
{
  const InputKeyword & described = keyword.described();
  if (described.type == InputType::MAP)
    maps.push_back(&described);
  else if (described.type == InputType::SEQUENCE && described.items)
    append_maps_of(*described.items, maps);
  else if (described.type == InputType::ONE_OF)
    for (const InputKeyword & form : described.forms)
      append_maps_of(form, maps);
}

const InputKeyword * find_child(const InputKeyword & keyword, const std::string & name)
{
  std::vector<const InputKeyword *> maps;
  append_maps_of(keyword, maps);
  for (const InputKeyword * map : maps)
    if (const InputKeyword * child = map->find_keyword(name))
      return child;
  return nullptr;
}

#ifdef KRINO_HAVE_YAML

[[noreturn]] void throw_reference_error(const std::string & path, const std::string & message)
{
  throw std::runtime_error("Input reference entry '" + (path.empty() ? std::string("(root)") : path) + "': " + message);
}

// The date a keyword was deprecated or removed, the value of the field: YYYY-MM-DD.
std::string retirement_date(const std::string & path, const std::string & field, const YAML::Node & node)
{
  const std::string date = node.IsScalar() ? node.as<std::string>() : std::string();
  const bool isDate = date.size() == 10 && date[4] == '-' && date[7] == '-' &&
      std::all_of(date.begin(), date.end(), [](const char c) { return c == '-' || std::isdigit(static_cast<unsigned char>(c)); });
  if (!isDate)
    throw_reference_error(path, field + " is the date it was " + field + ", as YYYY-MM-DD, not '" + date + "'.");
  return date;
}

InputType input_type_from_name(const std::string & path, const std::string & typeName)
{
  for (const auto & [type, name] : inputTypeNames)
    if (typeName == name && type != InputType::ONE_OF)
      return type;
  std::string names;
  for (const auto & [type, name] : inputTypeNames)
    if (type != InputType::ONE_OF)
      names += std::string(names.empty() ? "" : ", ") + name;
  throw_reference_error(path, "type '" + typeName + "' is not one of " + names + " (alternatives are 'forms').");
}

std::string scalar_as_string(const std::string & path, const std::string & field, const YAML::Node & node)
{
  if (!node.IsScalar())
    throw_reference_error(path, "'" + field + "' must be a scalar.");
  return node.as<std::string>();
}

double scalar_as_double(const std::string & path, const std::string & field, const YAML::Node & node)
{
  try
  {
    return node.as<double>();
  }
  catch (const YAML::Exception &)
  {
    throw_reference_error(path, "'" + field + "' must be a number.");
  }
}

std::vector<std::string> sequence_of_strings(const std::string & path, const std::string & field, const YAML::Node & node)
{
  if (!node.IsSequence())
    throw_reference_error(path, "'" + field + "' must be a sequence.");
  std::vector<std::string> strings;
  for (const YAML::Node & item : node)
    strings.push_back(scalar_as_string(path, field, item));
  return strings;
}

OptionsPlacement options_placement_from_name(const std::string & path, const std::string & name)
{
  if (name == "nested") return OptionsPlacement::NESTED;
  if (name == "beside") return OptionsPlacement::BESIDE;
  if (name == "either") return OptionsPlacement::EITHER;
  throw_reference_error(path, "options '" + name + "' is not one of nested, beside, either.");
}

const std::set<std::string> & reference_fields()
{
  static const std::set<std::string> fields{"type", "description", "default", "values", "minimum",
      "exclusive_minimum", "maximum", "exclusive_maximum", "length", "required", "deprecated", "removed", "replaced_by",
      "aliases", "examples", "options", "keywords", "items", "forms", "same_as"};
  return fields;
}

// A named keyword needs a description; a form or the items of a sequence can leave it to the keyword they are of.
void check_keyword_consistency(const InputKeyword & keyword, const bool isNamed)
{
  const std::string & path = keyword.path;
  if (keyword.sameAsPath)
    return;
  if (isNamed && keyword.description.empty())
    throw_reference_error(path, "it needs a description.");
  if ((keyword.type == InputType::ENUM) != !keyword.values.empty())
    throw_reference_error(path, "an enum needs 'values', and only an enum has them.");
  if (keyword.type == InputType::MAP && keyword.keywords.empty())
    throw_reference_error(path, "a map needs 'keywords'.");
  if (!keyword.keywords.empty() && keyword.type != InputType::MAP && keyword.options == OptionsPlacement::NESTED)
    throw_reference_error(path, "only a map, or a keyword with its options beside it, has 'keywords'.");
  if ((keyword.type == InputType::SEQUENCE) != bool(keyword.items))
    throw_reference_error(path, "a sequence needs 'items', and only a sequence has them.");
  if ((keyword.type == InputType::ONE_OF) == keyword.forms.empty())
    throw_reference_error(path, "alternatives need 'forms' instead of a type.");
  if (keyword.type == InputType::ONE_OF && keyword.forms.size() < 2)
    throw_reference_error(path, "'forms' needs at least two forms.");
  const bool isNumeric = keyword.type == InputType::REAL || keyword.type == InputType::INTEGER ||
      (keyword.type == InputType::SEQUENCE && keyword.items &&
          (keyword.items->type == InputType::REAL || keyword.items->type == InputType::INTEGER));
  if (!isNumeric && (keyword.minimum || keyword.exclusiveMinimum || keyword.maximum || keyword.exclusiveMaximum))
    throw_reference_error(path, "only a real, an integer or a sequence of them has bounds.");
  if ((keyword.minimum && keyword.exclusiveMinimum) || (keyword.maximum && keyword.exclusiveMaximum))
    throw_reference_error(path, "a bound is either inclusive or exclusive, not both.");
  if (keyword.length && keyword.type != InputType::SEQUENCE)
    throw_reference_error(path, "only a sequence has a length.");
  if (keyword.replacedBy && !keyword.deprecated)
    throw_reference_error(path, "only a deprecated keyword is replaced_by another.");
  if (keyword.options != OptionsPlacement::NESTED && keyword.keywords.empty())
    throw_reference_error(path, "options beside a keyword need its 'keywords'.");
  if (keyword.options == OptionsPlacement::EITHER && keyword.type != InputType::MAP)
    throw_reference_error(path, "only a map has its options either nested or beside it.");
}

void read_entry(InputKeyword & keyword, const YAML::Node & node, const bool isNamed);

std::vector<InputKeyword> keywords_from_yaml(const std::string & parentPath, const YAML::Node & node)
{
  if (!node.IsMap())
    throw_reference_error(parentPath, "'keywords' must be a map of keyword names to their entries.");
  std::vector<InputKeyword> keywords;
  std::set<std::string> names;
  for (const auto & entry : node)
  {
    InputKeyword keyword;
    keyword.name = entry.first.as<std::string>();
    keyword.path = parentPath.empty() ? keyword.name : parentPath + '/' + keyword.name;
    if (!names.insert(keyword.name).second)
      throw_reference_error(keyword.path, "it is documented twice.");
    read_entry(keyword, entry.second, true);
    keywords.push_back(std::move(keyword));
  }
  return keywords;
}

void read_entry(InputKeyword & keyword, const YAML::Node & node, const bool isNamed)
{
  const std::string & path = keyword.path;
  if (!node.IsMap())
    throw_reference_error(path, "an entry must be a map of its fields.");
  for (const auto & entry : node)
  {
    const std::string field = entry.first.as<std::string>();
    if (reference_fields().count(field) == 0)
      throw_reference_error(path, "'" + field + "' is not a field of an entry.");
  }

  if (node["description"])
  {
    keyword.description = scalar_as_string(path, "description", node["description"]);
    keyword.description.erase(keyword.description.find_last_not_of(" \n") + 1);
  }
  if (node["same_as"])
  {
    for (const auto & entry : node)
      if (entry.first.as<std::string>() != "same_as" && entry.first.as<std::string>() != "description")
        throw_reference_error(path, "an entry with 'same_as' has only a description besides it.");
    keyword.sameAsPath = scalar_as_string(path, "same_as", node["same_as"]);
    return;
  }

  if (node["removed"])
  {
    keyword.removed = true;
    keyword.retiredOn = retirement_date(path, "removed", node["removed"]);
    for (const auto & entry : node)
    {
      const std::string field = entry.first.as<std::string>();
      if (field != "removed" && field != "replaced_by" && field != "description")
        throw_reference_error(path, "a removed keyword has only a description and replaced_by.");
    }
    if (node["replaced_by"])
      keyword.replacedBy = scalar_as_string(path, "replaced_by", node["replaced_by"]);
    if (isNamed && keyword.description.empty())
      throw_reference_error(path, "it needs a description.");
    return;
  }

  if (node["forms"])
  {
    if (node["type"])
      throw_reference_error(path, "alternatives need 'forms' instead of a type.");
    if (!node["forms"].IsSequence())
      throw_reference_error(path, "'forms' must be a sequence of entries.");
    keyword.type = InputType::ONE_OF;
    for (const YAML::Node & formNode : node["forms"])
    {
      InputKeyword form;
      form.name = keyword.name;
      form.path = path;
      read_entry(form, formNode, false);
      keyword.forms.push_back(std::move(form));
    }
  }
  else if (node["type"])
    keyword.type = input_type_from_name(path, scalar_as_string(path, "type", node["type"]));
  else
    throw_reference_error(path, "it needs a type, or 'forms'.");

  if (node["default"])
  {
    keyword.defaultValue = scalar_as_string(path, "default", node["default"]);
    keyword.defaultValue->erase(keyword.defaultValue->find_last_not_of(" \n") + 1);
  }
  if (node["values"])
    keyword.values = sequence_of_strings(path, "values", node["values"]);
  if (node["minimum"])
    keyword.minimum = scalar_as_double(path, "minimum", node["minimum"]);
  if (node["exclusive_minimum"])
    keyword.exclusiveMinimum = scalar_as_double(path, "exclusive_minimum", node["exclusive_minimum"]);
  if (node["maximum"])
    keyword.maximum = scalar_as_double(path, "maximum", node["maximum"]);
  if (node["exclusive_maximum"])
    keyword.exclusiveMaximum = scalar_as_double(path, "exclusive_maximum", node["exclusive_maximum"]);
  if (node["length"])
    keyword.length = node["length"].as<unsigned>();
  if (node["required"])
    keyword.required = node["required"].as<bool>();
  if (node["deprecated"])
  {
    keyword.deprecated = true;
    keyword.retiredOn = retirement_date(path, "deprecated", node["deprecated"]);
  }
  if (node["replaced_by"])
    keyword.replacedBy = scalar_as_string(path, "replaced_by", node["replaced_by"]);
  if (node["aliases"])
    keyword.aliases = sequence_of_strings(path, "aliases", node["aliases"]);
  if (node["examples"])
    keyword.examples = sequence_of_strings(path, "examples", node["examples"]);
  if (node["options"])
    keyword.options = options_placement_from_name(path, scalar_as_string(path, "options", node["options"]));
  if (node["keywords"])
    keyword.keywords = keywords_from_yaml(path, node["keywords"]);
  if (node["items"])
  {
    keyword.items = std::make_shared<InputKeyword>();
    keyword.items->name = keyword.name;
    keyword.items->path = path;
    read_entry(*keyword.items, node["items"], false);
  }

  check_keyword_consistency(keyword, isNamed);
}

// Points each same_as at the keyword it names, which must have a description of its own.
void resolve_same_as(InputKeyword & keyword, const std::function<const InputKeyword *(const std::string &)> & find)
{
  if (keyword.sameAsPath)
  {
    const InputKeyword * target = find(*keyword.sameAsPath);
    if (target == nullptr)
      throw_reference_error(keyword.path, "same_as '" + *keyword.sameAsPath + "' is not a keyword of the reference.");
    if (target->sameAsPath)
      throw_reference_error(keyword.path, "same_as '" + *keyword.sameAsPath + "' is itself the same as another.");
    keyword.sameAs = target;
  }
  for (InputKeyword & child : keyword.keywords)
    resolve_same_as(child, find);
  for (InputKeyword & form : keyword.forms)
    resolve_same_as(form, find);
  if (keyword.items)
    resolve_same_as(*keyword.items, find);
}

#endif

}

std::string input_type_name(const InputType type)
{
  for (const auto & [inputType, name] : inputTypeNames)
    if (inputType == type)
      return name;
  return "unknown";
}

const InputKeyword * InputKeyword::find_keyword(const std::string & keywordName) const
{
  for (const InputKeyword & keyword : keywords)
    if (keyword.name == keywordName ||
        std::find(keyword.aliases.begin(), keyword.aliases.end(), keywordName) != keyword.aliases.end())
      return &keyword;
  return nullptr;
}

const InputKeyword * InputKeyword::find_keyword_or_option_beside(const std::string & keywordName) const
{
  if (const InputKeyword * keyword = find_keyword(keywordName))
    return keyword;
  for (const InputKeyword & keyword : keywords)
  {
    const InputKeyword & described = keyword.described();
    std::vector<const InputKeyword *> withOptionsBeside{&described};
    for (const InputKeyword & form : described.forms)
      withOptionsBeside.push_back(&form);
    for (const InputKeyword * candidate : withOptionsBeside)
      if (candidate->options != OptionsPlacement::NESTED)
        if (const InputKeyword * option = candidate->find_keyword(keywordName))
          return option;
  }
  return nullptr;
}

InputReference InputReference::from_yaml(const std::string & referenceText)
{
#ifdef KRINO_HAVE_YAML
  YAML::Node document;
  try
  {
    document = YAML::Load(referenceText);
  }
  catch (const YAML::Exception & e)
  {
    throw std::runtime_error(std::string("The input reference is not valid YAML: ") + e.what());
  }
  // The document is the description of the root's keywords.
  auto root = std::make_shared<InputKeyword>();
  root->type = InputType::MAP;
  root->description = "The input.";
  root->keywords = keywords_from_yaml("", document);
  InputReference reference(root);
  resolve_same_as(*root, [&reference](const std::string & path) { return reference.find(path); });
  return reference;
#else
  (void)referenceText;
  throw std::runtime_error("The input reference needs krino built with YAML.");
#endif
}

const InputKeyword * InputReference::find(const std::string & path) const
{
  const InputKeyword * keyword = myRoot.get();
  std::istringstream names(path);
  std::string name;
  while (keyword != nullptr && std::getline(names, name, '/'))
    keyword = find_child(*keyword, name);
  return keyword;
}

const InputKeyword * child_keyword(const InputKeyword & keyword, const std::string & name)
{
  const InputKeyword & described = keyword.described();
  if (const InputKeyword * child = described.find_keyword_or_option_beside(name))
    return child;
  for (const InputKeyword & form : described.forms)
    if (const InputKeyword * child = child_keyword(form, name))
      return child;
  return nullptr;
}

const InputKeyword * items_keyword(const InputKeyword & keyword)
{
  const InputKeyword & described = keyword.described();
  if (described.type == InputType::SEQUENCE)
    return described.items ? &described.items->described() : nullptr;
  for (const InputKeyword & form : described.forms)
    if (const InputKeyword * items = items_keyword(form))
      return items;
  return nullptr;
}

std::string retirement_text(const InputKeyword & keyword)
{
  return keyword.retiredOn ? " (" + *keyword.retiredOn + ")" : std::string();
}

const InputKeyword * keywords_of(const InputKeyword & keyword)
{
  std::vector<const InputKeyword *> maps;
  append_maps_of(keyword, maps);
  return maps.empty() ? nullptr : maps.front();
}

std::optional<std::string> nearest_keyword(const InputKeyword & map, const std::string & name)
{
  std::optional<std::string> nearest;
  std::size_t nearestDistance = 0;
  for (const InputKeyword & keyword : map.keywords)
  {
    const std::size_t distance = edit_distance(name, keyword.name);
    const std::size_t closeEnough = std::max<std::size_t>(2, std::max(name.size(), keyword.name.size()) / 3);
    if (distance <= closeEnough && (!nearest || distance < nearestDistance))
    {
      nearest = keyword.name;
      nearestDistance = distance;
    }
  }
  return nearest;
}

}
