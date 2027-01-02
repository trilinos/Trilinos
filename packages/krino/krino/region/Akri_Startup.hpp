// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_Startup_h
#define Akri_Startup_h

#include <optional>
#include <string>


namespace krino{
  
class Startup
{
 public:

  Startup(int argc, char ** argv);
  ~Startup();

  bool exit_early() const { return my_flag_exit_early; }

  // --input_help [keyword]: the keyword (or path) to describe, empty for the whole input.
  const std::optional<std::string> & input_help_keyword() const { return myInputHelpKeyword; }
  // --input_reference yaml|rst: the format to write the input reference in.
  const std::optional<std::string> & input_reference_format() const { return myInputReferenceFormat; }
  // --check_input: check the input file against the input reference, and stop.
  bool check_input_only() const { return myCheckInputOnly; }
  void handle_exception(const char * what, const bool is_parsing);

  static void setup_commandline_options();
  static void report_handler(const char *message, int type);

private:
  int my_flag_exit_early;
  std::optional<std::string> myInputHelpKeyword;
  std::optional<std::string> myInputReferenceFormat;
  bool myCheckInputOnly{false};
};

} // namespace krino

#endif // Akri_Startup_h
