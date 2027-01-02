// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARALLEL_UTILS_AKRI_PARALLELERRORMESSAGE_HPP_
#define KRINO_KRINO_PARALLEL_UTILS_AKRI_PARALLELERRORMESSAGE_HPP_

#include <stk_util/parallel/Parallel.hpp>
#include <sstream>
#include <string>

namespace krino
{

class ParallelErrorMessage
{
public:
  ParallelErrorMessage(const stk::Parallel & c, const unsigned precision=16);

  template <typename T> ParallelErrorMessage & operator<<(const T & t)
  {
    local_message << t;
    return *this;
  }

  // This will gather the messages from all ranks to rank 0 where it can be output.
  // and additionally return a parallel-consistent bool for whether or not any errors
  // were logged.
  std::pair<bool, std::string> gather_message() const;

  // Gather messages across ranks and throw (parallel-consistently) if any rank
  // logged an error, prefixing the gathered detail with context.
  void require_empty(const std::string & context) const;

  bool have_local_error() const { return !local_message.str().empty(); }

private:
  const stk::Parallel comm;
  std::ostringstream local_message;
};

std::pair<bool, std::string> gather_messages(const stk::ParallelMachine comm, const std::string & localMsg);

void RequireEmptyErrorMsg(const stk::ParallelMachine comm, const std::string & localMsg, const std::string & errorHeaderMsg);

#ifdef NDEBUG
#  define AssertEmptyErrorMsg(comm, localMsg, errorHeaderMsg)                (static_cast<void>(0))
#else
#  define AssertEmptyErrorMsg(comm, localMsg, errorHeaderMsg)                RequireEmptyErrorMsg(comm, localMsg, errorHeaderMsg)
#endif

}

#endif /* KRINO_KRINO_PARALLEL_UTILS_AKRI_PARALLELERRORMESSAGE_HPP_ */
