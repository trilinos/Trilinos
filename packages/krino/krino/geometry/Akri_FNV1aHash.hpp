// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_GEOMETRY_AKRI_FNV1AHASH_HPP_
#define KRINO_KRINO_GEOMETRY_AKRI_FNV1AHASH_HPP_

#include <cstddef>

namespace krino {

// The FNV-1a hash of a sequence of values, added one at a time: the same on every processor for the same values, as
// for choosing the rendezvous processor of a key (hash % number of processors).
class FNV1aHash
{
public:
  void add(const size_t value)
  {
    myHash ^= value;
    myHash *= 1099511628211ull;
  }
  size_t value() const { return myHash; }

private:
  size_t myHash{1469598103934665603ull};
};

// The FNV-1a hash of the values of a sequence, each converted to size_t.
template <class VALUES>
size_t fnv1a_hash(const VALUES & values)
{
  FNV1aHash hash;
  for (auto value : values)
    hash.add(static_cast<size_t>(value));
  return hash.value();
}

}

#endif /* KRINO_KRINO_GEOMETRY_AKRI_FNV1AHASH_HPP_ */
