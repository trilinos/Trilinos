// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "MueLu_AutotuneJson.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <Teuchos_Array.hpp>
#include <Teuchos_ParameterEntry.hpp>
#include <Teuchos_any.hpp>

#include "MueLu_MasterList.hpp"

namespace MueLu {
namespace Autotune {

namespace {

struct JsonValue {
  enum class Kind { Null,
                    Bool,
                    Number,
                    String,
                    Array,
                    Object };

  Kind kind             = Kind::Null;
  bool boolValue        = false;
  double numberValue    = 0.0;
  bool isIntegerLiteral = false;  // number written without '.' or exponent
  std::string stringValue;
  std::vector<JsonValue> arrayValue;
  std::map<std::string, JsonValue> objectValue;
};

class JsonParser {
 public:
  explicit JsonParser(const std::string& text)
    : text_(text) {}

  JsonValue parse() {
    auto value = parseValue();
    skipWhitespace();
    if (pos_ != text_.size()) {
      throw std::runtime_error("Trailing characters in tuning worker JSON message");
    }
    return value;
  }

 private:
  void skipWhitespace() {
    while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
  }

  char peek() {
    skipWhitespace();
    if (pos_ >= text_.size()) throw std::runtime_error("Unexpected end of tuning worker JSON message");
    return text_[pos_];
  }

  char consume() {
    if (pos_ >= text_.size()) throw std::runtime_error("Unexpected end of tuning worker JSON message");
    return text_[pos_++];
  }

  void expect(char expected) {
    skipWhitespace();
    const char actual = consume();
    if (actual != expected) {
      throw std::runtime_error("Malformed tuning worker JSON message");
    }
  }

  JsonValue parseValue() {
    const char c = peek();
    if (c == '{') return parseObject();
    if (c == '[') return parseArray();
    if (c == '"') return parseStringValue();
    if (c == 't' || c == 'f') return parseBool();
    if (c == 'n') return parseNull();
    return parseNumber();
  }

  JsonValue parseObject() {
    JsonValue value;
    value.kind = JsonValue::Kind::Object;
    expect('{');
    skipWhitespace();
    if (peek() == '}') {
      consume();
      return value;
    }
    while (true) {
      auto key = parseString();
      expect(':');
      value.objectValue[key] = parseValue();
      skipWhitespace();
      const char c = consume();
      if (c == '}') break;
      if (c != ',') throw std::runtime_error("Malformed tuning worker JSON object");
    }
    return value;
  }

  JsonValue parseArray() {
    JsonValue value;
    value.kind = JsonValue::Kind::Array;
    expect('[');
    skipWhitespace();
    if (peek() == ']') {
      consume();
      return value;
    }
    while (true) {
      value.arrayValue.push_back(parseValue());
      skipWhitespace();
      const char c = consume();
      if (c == ']') break;
      if (c != ',') throw std::runtime_error("Malformed tuning worker JSON array");
    }
    return value;
  }

  std::string parseString() {
    expect('"');
    std::string out;
    while (true) {
      const char c = consume();
      if (c == '"') return out;
      if (c != '\\') {
        out.push_back(c);
        continue;
      }

      const char esc = consume();
      switch (esc) {
        case '"': out.push_back('"'); break;
        case '\\': out.push_back('\\'); break;
        case '/': out.push_back('/'); break;
        case 'b': out.push_back('\b'); break;
        case 'f': out.push_back('\f'); break;
        case 'n': out.push_back('\n'); break;
        case 'r': out.push_back('\r'); break;
        case 't': out.push_back('\t'); break;
        case 'u': appendUtf8(out, parseUnicodeEscape()); break;
        default:
          throw std::runtime_error("Unsupported escape sequence in tuning worker JSON string");
      }
    }
  }

  unsigned parseHex4() {
    unsigned code = 0;
    for (int i = 0; i < 4; ++i) {
      const char h = consume();
      code <<= 4;
      if (h >= '0' && h <= '9')
        code |= static_cast<unsigned>(h - '0');
      else if (h >= 'a' && h <= 'f')
        code |= static_cast<unsigned>(h - 'a' + 10);
      else if (h >= 'A' && h <= 'F')
        code |= static_cast<unsigned>(h - 'A' + 10);
      else
        throw std::runtime_error("Malformed \\u escape in tuning worker JSON string");
    }
    return code;
  }

  unsigned parseUnicodeEscape() {
    unsigned code = parseHex4();
    if (code >= 0xD800 && code <= 0xDBFF) {
      // Surrogate pair.
      if (consume() != '\\' || consume() != 'u')
        throw std::runtime_error("Unpaired surrogate in tuning worker JSON string");
      const unsigned low = parseHex4();
      if (low < 0xDC00 || low > 0xDFFF)
        throw std::runtime_error("Unpaired surrogate in tuning worker JSON string");
      code = 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
    }
    return code;
  }

  static void appendUtf8(std::string& out, unsigned code) {
    if (code < 0x80) {
      out.push_back(static_cast<char>(code));
    } else if (code < 0x800) {
      out.push_back(static_cast<char>(0xC0 | (code >> 6)));
      out.push_back(static_cast<char>(0x80 | (code & 0x3F)));
    } else if (code < 0x10000) {
      out.push_back(static_cast<char>(0xE0 | (code >> 12)));
      out.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3F)));
      out.push_back(static_cast<char>(0x80 | (code & 0x3F)));
    } else {
      out.push_back(static_cast<char>(0xF0 | (code >> 18)));
      out.push_back(static_cast<char>(0x80 | ((code >> 12) & 0x3F)));
      out.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3F)));
      out.push_back(static_cast<char>(0x80 | (code & 0x3F)));
    }
  }

  JsonValue parseStringValue() {
    JsonValue value;
    value.kind        = JsonValue::Kind::String;
    value.stringValue = parseString();
    return value;
  }

  JsonValue parseBool() {
    JsonValue value;
    value.kind = JsonValue::Kind::Bool;
    if (text_.compare(pos_, 4, "true") == 0) {
      pos_ += 4;
      value.boolValue = true;
      return value;
    }
    if (text_.compare(pos_, 5, "false") == 0) {
      pos_ += 5;
      value.boolValue = false;
      return value;
    }
    throw std::runtime_error("Malformed boolean in tuning worker JSON message");
  }

  JsonValue parseNull() {
    JsonValue value;
    if (text_.compare(pos_, 4, "null") != 0) {
      throw std::runtime_error("Malformed null in tuning worker JSON message");
    }
    pos_ += 4;
    return value;
  }

  JsonValue parseNumber() {
    skipWhitespace();
    const std::size_t start = pos_;
    bool integer            = true;
    if (pos_ < text_.size() && text_[pos_] == '-') ++pos_;
    while (pos_ < text_.size() && std::isdigit(static_cast<unsigned char>(text_[pos_]))) ++pos_;
    if (pos_ < text_.size() && (text_[pos_] == '.' || text_[pos_] == 'e' || text_[pos_] == 'E')) integer = false;
    if (pos_ < text_.size() && text_[pos_] == '.') {
      ++pos_;
      while (pos_ < text_.size() && std::isdigit(static_cast<unsigned char>(text_[pos_]))) ++pos_;
    }
    if (pos_ < text_.size() && (text_[pos_] == 'e' || text_[pos_] == 'E')) {
      ++pos_;
      if (pos_ < text_.size() && (text_[pos_] == '+' || text_[pos_] == '-')) ++pos_;
      while (pos_ < text_.size() && std::isdigit(static_cast<unsigned char>(text_[pos_]))) ++pos_;
    }
    if (start == pos_) throw std::runtime_error("Malformed number in tuning worker JSON message");

    JsonValue value;
    value.kind             = JsonValue::Kind::Number;
    value.numberValue      = std::strtod(text_.substr(start, pos_ - start).c_str(), nullptr);
    value.isIntegerLiteral = integer;
    return value;
  }

  const std::string& text_;
  std::size_t pos_ = 0;
};

std::string quote(const std::string& s) {
  std::ostringstream os;
  os << '"';
  for (const char c : s) {
    switch (c) {
      case '"': os << "\\\""; break;
      case '\\': os << "\\\\"; break;
      case '\n': os << "\\n"; break;
      case '\r': os << "\\r"; break;
      case '\t': os << "\\t"; break;
      default:
        if (static_cast<unsigned char>(c) < 0x20) {
          os << "\\u" << std::hex << std::setw(4) << std::setfill('0') << static_cast<int>(c) << std::dec;
        } else {
          os << c;
        }
        break;
    }
  }
  os << '"';
  return os.str();
}

std::string numberToJson(double value) {
  if (!std::isfinite(value)) return "null";
  std::ostringstream os;
  os << std::setprecision(17) << value;
  return os.str();
}

std::string elementToJson(int v) { return std::to_string(v); }
std::string elementToJson(double v) { return numberToJson(v); }
std::string elementToJson(const std::string& v) { return quote(v); }

template <class T>
std::string arrayToJson(const Teuchos::Array<T>& values) {
  std::string out = "[";
  for (std::size_t i = 0; i < static_cast<std::size_t>(values.size()); ++i) {
    if (i != 0) out += ',';
    out += elementToJson(values[i]);
  }
  return out + "]";
}

std::string anyToJson(const Teuchos::any& value) {
  std::ostringstream os;
  os << std::setprecision(17);
  if (value.type() == typeid(std::string)) return quote(Teuchos::any_cast<std::string>(value));
  if (value.type() == typeid(int)) {
    os << Teuchos::any_cast<int>(value);
    return os.str();
  }
  if (value.type() == typeid(double)) return numberToJson(Teuchos::any_cast<double>(value));
  if (value.type() == typeid(bool)) return Teuchos::any_cast<bool>(value) ? "true" : "false";
  if (IsRemoval(value)) return "null";
  if (value.type() == typeid(Teuchos::Array<int>)) return arrayToJson(Teuchos::any_cast<Teuchos::Array<int>>(value));
  if (value.type() == typeid(Teuchos::Array<double>)) return arrayToJson(Teuchos::any_cast<Teuchos::Array<double>>(value));
  if (value.type() == typeid(Teuchos::Array<std::string>)) return arrayToJson(Teuchos::any_cast<Teuchos::Array<std::string>>(value));
  throw std::runtime_error("Unsupported tuning worker JSON value type");
}

std::string paramTypeName(ParamType type) {
  if (type == ParamType::Categorical) return "categorical";
  if (type == ParamType::Integer) return "integer";
  return "real";
}

std::string objectiveName(Objective objective) {
  switch (objective) {
    case Objective::SetupTime: return "setup time";
    case Objective::SolveTime: return "solve time";
    case Objective::TotalTime: return "total time";
    case Objective::IterationCount: return "iteration count";
    case Objective::AmortizedSolveTime: return "amortized solve time";
  }
  return "unknown";
}

std::string candidateToJson(const Candidate& candidate) {
  std::ostringstream os;
  os << '{';
  bool first = true;
  for (const auto& kv : candidate) {
    if (!first) os << ',';
    first = false;
    os << quote(kv.first) << ':' << anyToJson(kv.second);
  }
  os << '}';
  return os.str();
}

const JsonValue* findMember(const JsonValue& value, const std::string& key) {
  if (value.kind != JsonValue::Kind::Object) return nullptr;
  const auto it = value.objectValue.find(key);
  if (it == value.objectValue.end()) return nullptr;
  return &it->second;
}

std::string getStringMember(const JsonValue& value, const std::string& key, const std::string& defaultValue = std::string()) {
  const auto* member = findMember(value, key);
  if (member == nullptr) return defaultValue;
  if (member->kind != JsonValue::Kind::String) throw std::runtime_error("Expected string field '" + key + "' in tuning worker message");
  return member->stringValue;
}

double getNumberMember(const JsonValue& value, const std::string& key, double defaultValue = 0.0) {
  const auto* member = findMember(value, key);
  if (member == nullptr) return defaultValue;
  if (member->kind != JsonValue::Kind::Number) throw std::runtime_error("Expected number field '" + key + "' in tuning worker message");
  return member->numberValue;
}

int getIntMember(const JsonValue& value, const std::string& key, int defaultValue = 0) {
  return static_cast<int>(getNumberMember(value, key, static_cast<double>(defaultValue)));
}

Teuchos::any jsonToAny(const JsonValue& value, const SearchParameter& param) {
  if (param.type == ParamType::Categorical) {
    if (value.kind == JsonValue::Kind::String) return Teuchos::any(value.stringValue);
    if (value.kind == JsonValue::Kind::Number) {
      std::ostringstream os;
      os << std::setprecision(17) << value.numberValue;
      return Teuchos::any(os.str());
    }
  } else if (param.type == ParamType::Integer) {
    if (value.kind == JsonValue::Kind::Number) return Teuchos::any(static_cast<int>(value.numberValue));
  } else {
    if (value.kind == JsonValue::Kind::Number) return Teuchos::any(value.numberValue);
  }
  if (value.kind == JsonValue::Kind::Bool) return Teuchos::any(value.boolValue);
  throw std::runtime_error("tuning worker candidate field has an incompatible type for '" + param.muelu_key + "'");
}

Candidate parseCandidateObject(const JsonValue& object, const ParsedSpec& spec) {
  if (object.kind != JsonValue::Kind::Object) {
    throw std::runtime_error("tuning worker candidate must be a JSON object");
  }

  Candidate candidate;
  for (const auto& param : spec.search_parameters) {
    const auto it = object.objectValue.find(param.muelu_key);
    if (it != object.objectValue.end()) {
      candidate[param.muelu_key] = jsonToAny(it->second, param);
    }
  }
  return candidate;
}

// ---------------------------------------------------------------------------
// Open mode: nested JSON <-> flattened '||' candidate paths.

struct NestedNode {
  bool hasValue = false;
  std::string valueJson;
  std::map<std::string, NestedNode> children;
};

std::string nestedToJson(const NestedNode& node) {
  if (node.hasValue && node.children.empty()) return node.valueJson;
  std::string out = "{";
  bool first      = true;
  for (const auto& kv : node.children) {
    if (!first) out += ',';
    first = false;
    out += quote(kv.first) + ':' + nestedToJson(kv.second);
  }
  return out + "}";
}

// Values as nested JSON; removals are listed separately.
void candidateToNestedJson(const Candidate& candidate, std::string& values, std::string& removed) {
  NestedNode root;
  std::vector<std::string> removedPaths;
  for (const auto& kv : candidate) {
    if (IsRemoval(kv.second)) {
      removedPaths.push_back(kv.first);
      continue;
    }
    NestedNode* node = &root;
    for (const auto& part : SplitParameterPath(kv.first)) node = &node->children[part];
    node->hasValue  = true;
    node->valueJson = anyToJson(kv.second);
  }
  values  = nestedToJson(root);
  removed = "[";
  for (std::size_t i = 0; i < removedPaths.size(); ++i) {
    if (i != 0) removed += ',';
    removed += quote(removedPaths[i]);
  }
  removed += "]";
}

std::string stringListToJson(const std::vector<std::string>& values) {
  std::string out = "[";
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i != 0) out += ',';
    out += quote(values[i]);
  }
  return out + "]";
}

std::string jsonKindName(const JsonValue& v) {
  switch (v.kind) {
    case JsonValue::Kind::Null: return "null";
    case JsonValue::Kind::Bool: return "a boolean";
    case JsonValue::Kind::Number: return "a number";
    case JsonValue::Kind::String: return "a string";
    case JsonValue::Kind::Array: return "an array";
    case JsonValue::Kind::Object: return "an object";
  }
  return "unknown";
}

std::string openTypeName(OpenValueType t) {
  switch (t) {
    case OpenValueType::String: return "string";
    case OpenValueType::Int: return "int";
    case OpenValueType::Double: return "double";
    case OpenValueType::Bool: return "bool";
    case OpenValueType::ArrayInt: return "Array(int)";
    case OpenValueType::ArrayDouble: return "Array(double)";
    case OpenValueType::ArrayString: return "Array(string)";
    case OpenValueType::Sublist: return "sublist";
    case OpenValueType::Unknown: return "unknown";
  }
  return "unknown";
}

bool isIntegral(const JsonValue& v) {
  if (v.kind != JsonValue::Kind::Number) return false;
  if (!std::isfinite(v.numberValue) || std::floor(v.numberValue) != v.numberValue) return false;
  return v.numberValue >= static_cast<double>(std::numeric_limits<int>::min()) &&
         v.numberValue <= static_cast<double>(std::numeric_limits<int>::max());
}

template <class T, class Convert>
Teuchos::Array<T> convertArray(const JsonValue& v, const std::string& path, const std::string& typeName, Convert convert) {
  Teuchos::Array<T> out;
  for (const auto& e : v.arrayValue) {
    T value;
    if (!convert(e, value))
      throw std::runtime_error("Parameter '" + path + "' expects " + typeName + "; an element is " + jsonKindName(e));
    out.push_back(value);
  }
  return out;
}

Teuchos::any convertOpenValue(const JsonValue& v, OpenValueType type, const std::string& path) {
  auto mismatch = [&]() {
    return std::runtime_error("Parameter '" + path + "' expects type " + openTypeName(type) + " but the proposal gives " + jsonKindName(v));
  };
  auto toInt    = [](const JsonValue& e, int& out) { if (!isIntegral(e)) return false; out = static_cast<int>(e.numberValue); return true; };
  auto toDouble = [](const JsonValue& e, double& out) { if (e.kind != JsonValue::Kind::Number) return false; out = e.numberValue; return true; };
  auto toString = [](const JsonValue& e, std::string& out) { if (e.kind != JsonValue::Kind::String) return false; out = e.stringValue; return true; };

  switch (type) {
    case OpenValueType::String:
      if (v.kind != JsonValue::Kind::String) throw mismatch();
      return Teuchos::any(v.stringValue);
    case OpenValueType::Int:
      if (!isIntegral(v)) throw mismatch();
      return Teuchos::any(static_cast<int>(v.numberValue));
    case OpenValueType::Double:
      if (v.kind != JsonValue::Kind::Number) throw mismatch();
      return Teuchos::any(v.numberValue);
    case OpenValueType::Bool:
      if (v.kind != JsonValue::Kind::Bool) throw mismatch();
      return Teuchos::any(v.boolValue);
    case OpenValueType::ArrayInt:
      if (v.kind != JsonValue::Kind::Array) throw mismatch();
      return Teuchos::any(convertArray<int>(v, path, "Array(int)", toInt));
    case OpenValueType::ArrayDouble:
      if (v.kind != JsonValue::Kind::Array) throw mismatch();
      return Teuchos::any(convertArray<double>(v, path, "Array(double)", toDouble));
    case OpenValueType::ArrayString:
      if (v.kind != JsonValue::Kind::Array) throw mismatch();
      return Teuchos::any(convertArray<std::string>(v, path, "Array(string)", toString));
    case OpenValueType::Sublist:
      throw std::runtime_error("Parameter '" + path + "' is a sublist; give a JSON object");
    case OpenValueType::Unknown:
      break;
  }

  // No schema describes this key: infer the type from the JSON value.
  switch (v.kind) {
    case JsonValue::Kind::String: return Teuchos::any(v.stringValue);
    case JsonValue::Kind::Bool: return Teuchos::any(v.boolValue);
    case JsonValue::Kind::Number:
      if (v.isIntegerLiteral && isIntegral(v)) return Teuchos::any(static_cast<int>(v.numberValue));
      return Teuchos::any(v.numberValue);
    case JsonValue::Kind::Array: {
      if (v.arrayValue.empty()) throw std::runtime_error("Cannot infer the type of empty array '" + path + "'");
      const auto& first = v.arrayValue.front();
      if (first.kind == JsonValue::Kind::String) return convertOpenValue(v, OpenValueType::ArrayString, path);
      const bool allInt = std::all_of(v.arrayValue.begin(), v.arrayValue.end(),
                                      [](const JsonValue& e) { return e.isIntegerLiteral && isIntegral(e); });
      return convertOpenValue(v, allInt ? OpenValueType::ArrayInt : OpenValueType::ArrayDouble, path);
    }
    default: break;
  }
  throw std::runtime_error("Unsupported value for parameter '" + path + "'");
}

void flattenOpenCandidate(const JsonValue& object, const std::string& prefix,
                          const Teuchos::ParameterList& baseParams, Candidate& out) {
  for (const auto& kv : object.objectValue) {
    if (kv.first.empty()) throw std::runtime_error("Empty parameter name in proposal");
    const std::string path = prefix.empty() ? kv.first : prefix + "||" + kv.first;

    bool found      = false;
    const auto type = ResolveOpenParameterType(path, baseParams, found);
    if (!found) {
      const auto top        = SplitParameterPath(path).front();
      const auto suggestion = SuggestMueLuParameter(top);
      throw std::runtime_error("Unknown MueLu parameter '" + top + "'" +
                               (suggestion.empty() ? std::string() : "; did you mean '" + suggestion + "'?"));
    }

    const auto& value = kv.second;
    if (value.kind == JsonValue::Kind::Null) {
      out[path] = RemoveParameter();
    } else if (value.kind == JsonValue::Kind::Object) {
      if (type != OpenValueType::Sublist && type != OpenValueType::Unknown)
        throw std::runtime_error("Parameter '" + path + "' has type " + openTypeName(type) + ", not a sublist");
      flattenOpenCandidate(value, path, baseParams, out);
    } else {
      out[path] = convertOpenValue(value, type, path);
    }
  }
}

// Convert an open-mode proposal; on failure 'error' describes why.
Candidate convertOpenCandidate(const JsonValue& object, const ParsedSpec& spec,
                               const Teuchos::ParameterList& baseParams, std::string& error) {
  Candidate candidate;
  error.clear();
  try {
    if (object.kind != JsonValue::Kind::Object)
      throw std::runtime_error("'parameters' must be a JSON object");
    flattenOpenCandidate(object, std::string(), baseParams, candidate);
    if (candidate.empty())
      throw std::runtime_error("The proposal does not change any parameter");

    // A changed smoother or coarse type makes the base deck's type-specific
    // params sublist stale; drop it unless the proposal handles it.
    std::map<std::string, std::string> implied;
    for (const auto& kv : candidate) {
      const auto stale = StaleParamsSublistForTypeKey(kv.first);
      if (stale.empty() || !baseParams.isSublist(stale) || candidate.count(stale)) continue;
      if (kv.second.type() != typeid(std::string)) continue;
      std::string current;
      if (baseParams.isType<std::string>(kv.first))
        current = baseParams.get<std::string>(kv.first);
      else if (MueLu::MasterList::List()->isType<std::string>(kv.first))
        current = MueLu::MasterList::getDefault<std::string>(kv.first);
      if (Teuchos::any_cast<std::string>(kv.second) != current) implied[stale] = kv.first;
    }
    for (const auto& kv : implied) candidate[kv.first] = RemoveParameter();

    error = CheckCandidatePermissions(candidate, spec);
    if (!error.empty()) {
      for (const auto& kv : implied) {
        if (error.find("'" + kv.first + "'") != std::string::npos) {
          error += " (changing '" + kv.second + "' discards the base deck's '" + kv.first + "')";
          break;
        }
      }
    }
  } catch (const std::exception& exc) {
    error = exc.what();
  }
  return candidate;
}

void appendParameterListJson(std::ostringstream& os, const Teuchos::ParameterList& params) {
  os << '{';
  bool first = true;
  for (auto it = params.begin(); it != params.end(); ++it) {
    const auto& name  = params.name(it);
    const auto& entry = params.entry(it);
    if (name == "autotune" || name == "user data") continue;

    std::string valueJson;
    if (entry.isList()) {
      std::ostringstream sub;
      appendParameterListJson(sub, Teuchos::getValue<Teuchos::ParameterList>(entry));
      valueJson = sub.str();
    } else {
      Teuchos::any value;
      if (entry.isType<std::string>())
        value = Teuchos::getValue<std::string>(entry);
      else if (entry.isType<int>())
        value = Teuchos::getValue<int>(entry);
      else if (entry.isType<double>())
        value = Teuchos::getValue<double>(entry);
      else if (entry.isType<bool>())
        value = Teuchos::getValue<bool>(entry);
      else if (entry.isType<Teuchos::Array<int>>())
        value = Teuchos::getValue<Teuchos::Array<int>>(entry);
      else if (entry.isType<Teuchos::Array<double>>())
        value = Teuchos::getValue<Teuchos::Array<double>>(entry);
      else if (entry.isType<Teuchos::Array<std::string>>())
        value = Teuchos::getValue<Teuchos::Array<std::string>>(entry);
      else
        continue;  // non-serializable (RCPs etc.)
      valueJson = anyToJson(value);
    }
    if (!first) os << ',';
    first = false;
    os << quote(name) << ':' << valueJson;
  }
  os << '}';
}

std::string problemFactsToJson(const ProblemFacts& facts) {
  std::ostringstream os;
  os << "{\"description\":" << quote(facts.description);
  if (facts.available) {
    os << ",\"global_rows\":" << numberToJson(facts.globalRows)
       << ",\"global_nnz\":" << numberToJson(facts.globalNnz)
       << ",\"nnz_per_row\":{\"mean\":" << numberToJson(facts.nnzPerRowMean)
       << ",\"max\":" << numberToJson(facts.nnzPerRowMax) << '}'
       << ",\"block_size\":" << facts.blockSize
       << ",\"symmetry_estimate\":" << (facts.hasSymmetryEstimate ? numberToJson(facts.symmetryEstimate) : std::string("null"))
       << ",\"user_data\":" << stringListToJson(facts.userData)
       << ",\"num_ranks\":" << facts.numRanks
       << ",\"execution_space\":" << quote(facts.executionSpace);
  }
  os << '}';
  return os.str();
}

std::string hierarchyStatsToJson(const HierarchyStats& h) {
  std::ostringstream os;
  os << "{\"levels\":" << h.levels << ",\"rows_per_level\":[";
  for (std::size_t i = 0; i < h.rowsPerLevel.size(); ++i) os << (i ? "," : "") << numberToJson(h.rowsPerLevel[i]);
  os << "],\"nnz_per_level\":[";
  for (std::size_t i = 0; i < h.nnzPerLevel.size(); ++i) os << (i ? "," : "") << numberToJson(h.nnzPerLevel[i]);
  os << "],\"operator_complexity\":" << numberToJson(h.operatorComplexity)
     << ",\"coarse_solver\":" << quote(h.coarseSolver) << '}';
  return os.str();
}

std::string baselineToJson(const EvaluationResult& r) {
  std::ostringstream os;
  os << "{\"status\":" << quote(r.status)
     << ",\"objective\":" << numberToJson(r.objective)
     << ",\"message\":" << quote(r.message)
     << ",\"metrics\":{\"setup_time\":" << numberToJson(r.metrics.setupTime)
     << ",\"solve_time\":" << numberToJson(r.metrics.solveTime)
     << ",\"total_time\":" << numberToJson(r.metrics.totalTime)
     << ",\"iteration_count\":" << r.metrics.iterationCount
     << ",\"converged\":" << (r.metrics.converged ? "true" : "false") << '}';
  if (r.hierarchy.available) os << ",\"hierarchy\":" << hierarchyStatsToJson(r.hierarchy);
  os << '}';
  return os.str();
}

}  // namespace

std::string ModeName(SearchMode mode) {
  return mode == SearchMode::Open ? "open" : "declared";
}

std::string ParameterListToJson(const Teuchos::ParameterList& params) {
  std::ostringstream os;
  os << std::setprecision(17);
  appendParameterListJson(os, params);
  return os.str();
}

std::string BuildWorkerInitMessage(const ParsedSpec& spec) {
  return BuildWorkerInitMessage(spec, Teuchos::ParameterList(), ProblemFacts());
}

std::string BuildWorkerInitMessage(const ParsedSpec& spec,
                                   const Teuchos::ParameterList& baseParams,
                                   const ProblemFacts& facts,
                                   const EvaluationResult* baseline) {
  std::ostringstream os;
  os << std::setprecision(17);
  os << "{\"type\":\"init\",\"protocol\":\"muelu-tuning-worker\",\"version\":" << kWorkerProtocolVersion;
  os << ",\"mode\":" << quote(ModeName(spec.search_mode));
  os << ",\"max_evaluations\":" << spec.max_evaluations;
  os << ",\"seed\":" << spec.seed;
  os << ",\"objective\":" << quote(objectiveName(spec.objective));
  os << ",\"max_seconds_per_candidate\":" << numberToJson(spec.max_seconds_per_candidate);
  if (baseline != nullptr) os << ",\"baseline\":" << baselineToJson(*baseline);

  if (spec.search_mode == SearchMode::Open) {
    os << ",\"max_consecutive_invalid\":" << spec.max_consecutive_invalid;
    os << ",\"base_parameters\":" << ParameterListToJson(baseParams);
    os << ",\"allowed\":" << stringListToJson(spec.allowed_parameters);
    os << ",\"frozen\":" << stringListToJson(EffectiveFrozenParameters(spec));
    ProblemFacts withDescription(facts);
    if (withDescription.description.empty()) withDescription.description = spec.problem_description;
    os << ",\"problem\":" << problemFactsToJson(withDescription);
    os << '}';
    return os.str();
  }

  os << ",\"search_space\":[";
  for (std::size_t i = 0; i < spec.search_parameters.size(); ++i) {
    const auto& param = spec.search_parameters[i];
    if (i != 0) os << ',';
    os << "{\"name\":" << quote(param.muelu_key)
       << ",\"type\":" << quote(paramTypeName(param.type));
    if (param.type == ParamType::Categorical) {
      os << ",\"values\":[";
      for (std::size_t j = 0; j < param.categorical_values.size(); ++j) {
        if (j != 0) os << ',';
        os << quote(param.categorical_values[j]);
      }
      os << ']';
    } else if (param.type == ParamType::Integer) {
      os << ",\"min\":" << param.int_min << ",\"max\":" << param.int_max << ",\"step\":" << param.int_step;
    } else {
      os << ",\"min\":" << param.real_min << ",\"max\":" << param.real_max << ",\"step\":" << param.real_step
         << ",\"transform\":" << quote(param.transform == Transform::Log ? "log" : "none");
    }
    if (param.has_initial_value) {
      os << ",\"initial_value\":" << anyToJson(param.initial_value);
    }
    os << '}';
  }
  os << "]}";
  return os.str();
}

std::string BuildWorkerTellMessage(const std::string& candidateId,
                                   const Candidate& candidate,
                                   const EvaluationResult& result,
                                   SearchMode mode) {
  std::ostringstream os;
  os << std::setprecision(17);
  os << "{\"type\":\"tell\",\"candidate_id\":" << quote(candidateId);
  if (mode == SearchMode::Open) {
    if (result.status != "invalid") {
      std::string values, removed;
      candidateToNestedJson(candidate, values, removed);
      os << ",\"applied_parameters\":" << values << ",\"removed_parameters\":" << removed;
    }
  } else {
    os << ",\"candidate\":" << candidateToJson(candidate);
  }
  os << ",\"objective\":" << numberToJson(result.objective)
     << ",\"status\":" << quote(result.status)
     << ",\"message\":" << quote(result.message)
     << ",\"metrics\":{\"setup_time\":" << numberToJson(result.metrics.setupTime)
     << ",\"solve_time\":" << numberToJson(result.metrics.solveTime)
     << ",\"total_time\":" << numberToJson(result.metrics.totalTime)
     << ",\"iteration_count\":" << result.metrics.iterationCount
     << ",\"converged\":" << (result.metrics.converged ? "true" : "false") << '}';
  if (result.hierarchy.available) {
    os << ",\"hierarchy\":" << hierarchyStatsToJson(result.hierarchy);
  }
  os << '}';
  return os.str();
}

std::string BuildWorkerShutdownMessage() {
  return "{\"type\":\"shutdown\"}";
}

WorkerMessage ParseWorkerMessage(const std::string& line,
                                 const ParsedSpec& spec,
                                 const Teuchos::ParameterList* baseParams) {
  JsonParser parser(line);
  const auto root = parser.parse();
  if (root.kind != JsonValue::Kind::Object) {
    throw std::runtime_error("tuning worker message must be a JSON object");
  }

  WorkerMessage message;
  message.type                 = getStringMember(root, "type");
  message.candidateId          = getStringMember(root, "candidate_id");
  message.status               = getStringMember(root, "status");
  message.message              = getStringMember(root, "message");
  message.bestObjective        = getNumberMember(root, "best_objective", 0.0);
  message.evaluationsPerformed = getIntMember(root, "evaluations_performed", 0);
  message.version              = getIntMember(root, "version", 0);

  if (const auto* modes = findMember(root, "modes")) {
    if (modes->kind != JsonValue::Kind::Array) throw std::runtime_error("Expected array field 'modes' in tuning worker message");
    message.hasModes = true;
    for (const auto& m : modes->arrayValue) {
      if (m.kind != JsonValue::Kind::String) throw std::runtime_error("Expected strings in tuning worker field 'modes'");
      message.modes.push_back(m.stringValue);
    }
  }

  if (spec.search_mode == SearchMode::Open) {
    const Teuchos::ParameterList empty;
    const Teuchos::ParameterList& base = baseParams != nullptr ? *baseParams : empty;
    if (message.type == "candidate") {
      const auto* params = findMember(root, "parameters");
      if (params == nullptr) params = findMember(root, "candidate");
      if (params == nullptr) {
        message.candidateInvalid = true;
        message.invalidReason    = "Open-mode candidate is missing the 'parameters' object";
      } else {
        message.candidate        = convertOpenCandidate(*params, spec, base, message.invalidReason);
        message.candidateInvalid = !message.invalidReason.empty();
      }
    }
    if (const auto* best = findMember(root, "best_parameters")) {
      // Only used as a fallback when MueLu kept no best candidate itself.
      std::string error;
      auto bestCandidate = convertOpenCandidate(*best, spec, base, error);
      if (error.empty()) message.bestCandidate = bestCandidate;
    }
    return message;
  }

  if (const auto* candidate = findMember(root, "candidate")) {
    message.candidate = parseCandidateObject(*candidate, spec);
  }
  if (const auto* best = findMember(root, "best_candidate")) {
    message.bestCandidate = parseCandidateObject(*best, spec);
  }

  return message;
}

}  // namespace Autotune
}  // namespace MueLu
