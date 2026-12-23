// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InputReferenceOutput.hpp>

#include <algorithm>
#include <functional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace krino {

namespace {

constexpr size_t helpLineWidth = 100;

std::string number_text(const double number)
{
  std::ostringstream text;
  text << number;
  return text.str();
}

std::string words_joined(const std::vector<std::string> & words, const std::string & separator)
{
  std::string text;
  for (size_t i = 0; i < words.size(); ++i)
    text += (i == 0 ? "" : separator) + words[i];
  return text;
}

// The words of the text in lines of at most width characters, each starting with prefix.
std::vector<std::string> wrapped(const std::string & text, const std::string & prefix, const size_t width)
{
  std::vector<std::string> lines;
  std::istringstream words(text);
  std::string word;
  std::string line = prefix;
  while (words >> word)
  {
    if (line.size() > prefix.size() && line.size() + 1 + word.size() > width)
    {
      lines.push_back(line);
      line = prefix;
    }
    line += (line.size() > prefix.size() ? " " : "") + word;
  }
  if (line.size() > prefix.size())
    lines.push_back(line);
  return lines;
}

void append_lines(std::string & out, const std::vector<std::string> & lines)
{
  for (const std::string & line : lines)
    out += line + '\n';
}

std::string bounds_summary(const InputKeyword & keyword)
{
  std::vector<std::string> bounds;
  if (keyword.minimum) bounds.push_back("at least " + number_text(*keyword.minimum));
  if (keyword.exclusiveMinimum) bounds.push_back("more than " + number_text(*keyword.exclusiveMinimum));
  if (keyword.maximum) bounds.push_back("at most " + number_text(*keyword.maximum));
  if (keyword.exclusiveMaximum) bounds.push_back("less than " + number_text(*keyword.exclusiveMaximum));
  return bounds.empty() ? "" : ", " + words_joined(bounds, " and ");
}

std::string type_summary(const InputKeyword & keyword)
{
  const InputKeyword & described = keyword.described();
  switch (described.type)
  {
    case InputType::STRING: return "string";
    case InputType::REAL: return "real" + bounds_summary(described);
    case InputType::INTEGER: return "integer" + bounds_summary(described);
    case InputType::BOOLEAN: return "on or off";
    case InputType::ENUM: return "one of " + words_joined(described.values, " | ");
    case InputType::MAP:
      if (described.options == OptionsPlacement::BESIDE) return "map, its keywords beside it";
      if (described.options == OptionsPlacement::EITHER) return "map, its keywords nested or beside it";
      return "map";
    case InputType::SEQUENCE:
    {
      const InputKeyword & items = described.items->described();
      const std::string count = described.length ? std::to_string(*described.length) + " " : "";
      const bool isPlural = !described.length || *described.length != 1;
      if (items.type == InputType::MAP) return "sequence of " + count + (isPlural ? "maps" : "map");
      if (items.type == InputType::REAL || items.type == InputType::INTEGER || items.type == InputType::STRING)
        return "sequence of " + count + type_summary(items) + (isPlural ? "s" : "") + bounds_summary(described);
      return "sequence of " + count + "items, each " + type_summary(items);
    }
    case InputType::ONE_OF:
    {
      std::vector<std::string> forms;
      for (const InputKeyword & form : described.forms)
        forms.push_back(type_summary(form));
      return "one of: " + words_joined(forms, " | ");
    }
  }
  return "";
}

// The maps whose keywords are a keyword's own: itself, its items, or its forms (not following same_as).
std::vector<const InputKeyword *> own_maps(const InputKeyword & keyword)
{
  std::vector<const InputKeyword *> maps;
  std::function<void(const InputKeyword &)> collect = [&](const InputKeyword & entry)
  {
    if (entry.sameAs) return;
    if (!entry.keywords.empty()) maps.push_back(&entry);
    if (entry.items) collect(*entry.items);
    for (const InputKeyword & form : entry.forms)
      collect(form);
  };
  collect(keyword);
  return maps;
}

// A default that can stand as the value in the annotated YAML: a single word.
bool is_simple_default(const InputKeyword & keyword)
{
  return keyword.defaultValue && keyword.defaultValue->find_first_of(" ,") == std::string::npos;
}

void append_keyword_help(std::string & out, const InputKeyword & keyword, const std::string & indent,
    const std::string & firstIndent);

void append_keywords_of_map_help(std::string & out, const InputKeyword & map, const std::string & indent,
    const bool isSequenceItem)
{
  bool isFirst = true;
  for (const InputKeyword & child : map.keywords)
  {
    if (child.described().removed)
      continue;
    const std::string firstIndent = (isSequenceItem && isFirst) ? indent.substr(0, indent.size() - 2) + "- " : indent;
    append_keyword_help(out, child, indent, firstIndent);
    isFirst = false;
  }
}

void append_keyword_help(std::string & out, const InputKeyword & keyword, const std::string & indent,
    const std::string & firstIndent)
{
  const std::string commentIndent = indent + "  # ";
  if (keyword.sameAs)
  {
    out += firstIndent + keyword.name + ":\n";
    append_lines(out, wrapped("Same as " + keyword.sameAs->path + " (krino --input_help " + keyword.sameAs->path + ").",
        commentIndent, helpLineWidth));
    return;
  }

  const InputKeyword & described = keyword.described();
  out += firstIndent + keyword.name + ":" + (is_simple_default(described) ? " " + *described.defaultValue : "") + "\n";
  std::string summary = input_value_summary(described);
  if (described.defaultValue && !is_simple_default(described))
    summary += "; default " + *described.defaultValue;
  append_lines(out, wrapped(summary, commentIndent, helpLineWidth));
  append_lines(out, wrapped(described.description, commentIndent, helpLineWidth));
  for (const std::string & example : described.examples)
  {
    out += commentIndent + "Example:\n";
    std::istringstream lines(example);
    std::string line;
    while (std::getline(lines, line))
      out += commentIndent + "  " + line + "\n";
  }

  const std::string childIndent = indent + "  ";
  if (described.type == InputType::MAP)
    append_keywords_of_map_help(out, described, childIndent, false);
  else if (described.type == InputType::SEQUENCE && described.items->described().type == InputType::MAP &&
      !described.items->sameAs)
    append_keywords_of_map_help(out, described.items->described(), childIndent + "  ", true);
  else if (described.type == InputType::SEQUENCE && described.items->sameAs)
    append_lines(out, wrapped("Each item is the same as " + described.items->sameAs->path + ".", commentIndent, helpLineWidth));
  else if (described.type == InputType::ONE_OF || (described.type == InputType::SEQUENCE && described.items->described().type == InputType::ONE_OF))
  {
    const InputKeyword & withForms = described.type == InputType::ONE_OF ? described : described.items->described();
    const bool areItems = described.type == InputType::SEQUENCE;
    for (const InputKeyword & form : withForms.forms)
    {
      const InputKeyword & formDescribed = form.described();
      append_lines(out, wrapped(std::string(areItems ? "An item can be " : "Or ") + type_summary(formDescribed) +
          (formDescribed.description.empty() ? "" : ": " + formDescribed.description), commentIndent, helpLineWidth));
      if (formDescribed.type == InputType::MAP)
        append_keywords_of_map_help(out, formDescribed, areItems ? childIndent + "  " : childIndent, areItems);
      else if (formDescribed.type == InputType::SEQUENCE && formDescribed.items->described().type == InputType::MAP)
        append_keywords_of_map_help(out, formDescribed.items->described(), childIndent + "  ", true);
    }
  }
}

std::string rst_label(const std::string & path)
{
  std::string label = "input-" + path;
  std::replace(label.begin(), label.end(), '/', '-');
  return label;
}

// A link target, once: the forms of a keyword can have keywords of the same name and path.
void append_rst_label(std::string & out, const std::string & label, std::set<std::string> & labels)
{
  if (labels.insert(label).second)
    out += ".. _" + label + ":\n\n";
}

void append_rst_section(std::string & out, const InputKeyword & keyword, std::set<std::string> & labels)
{
  const std::string title = keyword.path.empty() ? std::string("The input") : keyword.path;
  if (keyword.path.empty())
    append_rst_label(out, rst_label("root"), labels);
  out += title + "\n" + std::string(title.size(), '-') + "\n\n";
  if (!keyword.path.empty())
    out += "*" + input_value_summary(keyword) + (keyword.defaultValue ? "; default " + *keyword.defaultValue : "") + "*\n\n";
  if (!keyword.description.empty())
    out += keyword.description + "\n\n";
  for (const std::string & example : keyword.examples)
  {
    out += ".. code-block:: yaml\n\n";
    std::istringstream lines(example);
    std::string line;
    while (std::getline(lines, line))
      out += "   " + line + "\n";
    out += "\n";
  }

  const std::vector<const InputKeyword *> maps = own_maps(keyword);
  for (const InputKeyword * map : maps)
  {
    if (maps.size() > 1)
      out += "**As a " + type_summary(*map) + ":**\n\n";
    if (map != &keyword && !map->description.empty())
      out += map->description + "\n\n";
    for (const InputKeyword & child : map->keywords)
    {
      const InputKeyword & described = child.described();
      append_rst_label(out, rst_label(child.path), labels);
      out += "``" + child.name + "``\n";
      if (child.sameAs)
      {
        out += "   Same as :ref:`" + rst_label(child.sameAs->path) + "`.\n\n";
        continue;
      }
      out += "   *" + input_value_summary(described) +
          (described.defaultValue ? "; default " + *described.defaultValue : "") + "*\n\n";
      if (!described.description.empty())
        out += "   " + described.description + "\n\n";
      if (!own_maps(described).empty())
        out += "   Its keywords: :ref:`" + rst_label(child.path) + "-keywords`.\n\n";
      else
        for (const std::string & example : described.examples)
        {
          out += "   .. code-block:: yaml\n\n";
          std::istringstream lines(example);
          std::string line;
          while (std::getline(lines, line))
            out += "      " + line + "\n";
          out += "\n";
        }
    }
  }
}

void append_rst_sections(std::string & out, const InputKeyword & keyword, std::set<std::string> & labels)
{
  if (keyword.sameAs)
    return;
  const std::vector<const InputKeyword *> maps = own_maps(keyword);
  if (maps.empty())
    return;
  if (!keyword.path.empty())
  {
    if (labels.count(rst_label(keyword.path) + "-keywords") > 0)
      return; // the same keyword of another form, already written
    append_rst_label(out, rst_label(keyword.path) + "-keywords", labels);
  }
  append_rst_section(out, keyword, labels);
  for (const InputKeyword * map : maps)
    for (const InputKeyword & child : map->keywords)
      append_rst_sections(out, child, labels);
}

}

std::string input_value_summary(const InputKeyword & keyword)
{
  const InputKeyword & described = keyword.described();
  if (described.removed)
    return std::string("removed") + retirement_text(described) +
        (described.replacedBy ? "; use " + *described.replacedBy : "");
  std::string summary = type_summary(described);
  if (described.required) summary += "; required";
  if (described.deprecated)
    summary += "; deprecated" + retirement_text(described) +
        (described.replacedBy ? ", use " + *described.replacedBy : std::string());
  return summary;
}

std::vector<const InputKeyword *> keywords_named(const InputReference & reference, const std::string & pathOrName)
{
  if (const InputKeyword * keyword = reference.find(pathOrName))
    return {keyword};
  std::vector<const InputKeyword *> named;
  std::function<void(const InputKeyword &)> collect = [&](const InputKeyword & keyword)
  {
    for (const InputKeyword * map : own_maps(keyword))
      for (const InputKeyword & child : map->keywords)
      {
        if (child.name == pathOrName && !child.sameAs)
          named.push_back(&child);
        collect(child);
      }
  };
  collect(reference.root());
  return named;
}

std::string input_help_text(const InputKeyword & keyword)
{
  std::string out;
  if (keyword.path.empty())
    append_keywords_of_map_help(out, keyword, "", false);
  else
    append_keyword_help(out, keyword, "", "");
  return out;
}

std::string input_reference_rst(const InputReference & reference, const std::string & header)
{
  std::string out;
  for (const std::string & line : wrapped(header, ".. ", helpLineWidth))
    out += line + '\n';
  out += "\n";
  std::set<std::string> labels;
  append_rst_sections(out, reference.root(), labels);
  return out;
}

}
