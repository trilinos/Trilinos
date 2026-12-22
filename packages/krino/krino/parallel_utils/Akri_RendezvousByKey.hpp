// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_PARALLEL_UTILS_AKRI_RENDEZVOUSBYKEY_HPP_
#define KRINO_KRINO_PARALLEL_UTILS_AKRI_RENDEZVOUSBYKEY_HPP_

#include <array>
#include <cstddef>
#include <map>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/util/ReportHandler.hpp>

namespace krino
{

// Communication through rendezvous processors: each processor sends records under keys to the processor that a
// function of the key names, which then has every record of its keys, whichever processors sent them, so it can
// decide for each key what holds there and send answers back.  The records and answers are packed with pack_value
// and unpack_value: trivially copyable values and stk::math::Vec as they are, std::array, std::vector and std::variant
// element by element.  Other types overload them in their own namespace, so that argument-dependent lookup finds
// them: in namespace krino for types nested in krino classes.  Inside an unnamed namespace that has its own
// overloads, call the ones here as krino::pack_value, since the unnamed namespace's hide them.

template <class T>
  requires std::is_trivially_copyable_v<T>
void pack_value(stk::CommBuffer & buffer, const T & value)
{
  buffer.pack(value);
}
template <class T>
  requires std::is_trivially_copyable_v<T>
void unpack_value(stk::CommBuffer & buffer, T & value)
{
  buffer.unpack(value);
}

// stk::math::Vec has a user-provided copy, so it is not trivially copyable, but it packs as its values.
template <class T, unsigned N> void pack_value(stk::CommBuffer & buffer, const stk::math::Vec<T, N> & value)
{
  buffer.pack(value);
}
template <class T, unsigned N> void unpack_value(stk::CommBuffer & buffer, stk::math::Vec<T, N> & value)
{
  buffer.unpack(value);
}

template <class T, size_t N> void pack_value(stk::CommBuffer & buffer, const std::array<T, N> & values);
template <class T, size_t N> void unpack_value(stk::CommBuffer & buffer, std::array<T, N> & values);
template <class T> void pack_value(stk::CommBuffer & buffer, const std::vector<T> & values);
template <class T> void unpack_value(stk::CommBuffer & buffer, std::vector<T> & values);
template <class... Ts> void pack_value(stk::CommBuffer & buffer, const std::variant<Ts...> & value);
template <class... Ts> void unpack_value(stk::CommBuffer & buffer, std::variant<Ts...> & value);

template <class T, size_t N> void pack_value(stk::CommBuffer & buffer, const std::array<T, N> & values)
{
  for (const T & value : values)
    pack_value(buffer, value);
}
template <class T, size_t N> void unpack_value(stk::CommBuffer & buffer, std::array<T, N> & values)
{
  for (T & value : values)
    unpack_value(buffer, value);
}

template <class T> void pack_value(stk::CommBuffer & buffer, const std::vector<T> & values)
{
  buffer.pack(values.size());
  for (const T & value : values)
    pack_value(buffer, value);
}
template <class T> void unpack_value(stk::CommBuffer & buffer, std::vector<T> & values)
{
  size_t size = 0;
  buffer.unpack(size);
  values.resize(size);
  for (T & value : values)
    unpack_value(buffer, value);
}

template <class... Ts> void pack_value(stk::CommBuffer & buffer, const std::variant<Ts...> & value)
{
  buffer.pack(value.index());
  std::visit([&](const auto & alternative) { pack_value(buffer, alternative); }, value);
}

namespace detail
{
template <class VARIANT, size_t I = 0>
void unpack_variant_alternative(stk::CommBuffer & buffer, VARIANT & value, const size_t index)
{
  if constexpr (I < std::variant_size_v<VARIANT>)
  {
    if (index == I)
    {
      std::variant_alternative_t<I, VARIANT> alternative{};
      unpack_value(buffer, alternative);
      value = std::move(alternative);
      return;
    }
    unpack_variant_alternative<VARIANT, I + 1>(buffer, value, index);
  }
  else
  {
    STK_ThrowRequireMsg(false, "Unpacking a variant with alternative " << index << " of " << I << ".");
  }
}
} // namespace detail

template <class... Ts> void unpack_value(stk::CommBuffer & buffer, std::variant<Ts...> & value)
{
  size_t index = 0;
  buffer.unpack(index);
  detail::unpack_variant_alternative(buffer, value, index);
}

// A record at its rendezvous processor: the processor that sent it, its position among the records that processor
// sent, and the record.
template <class RECORD> struct RendezvousContribution
{
  int proc;
  size_t position;
  RECORD record;
};

// Collective.  Each (key, record) goes to the processor keyToProc(key), which must give the same processor each time
// it is called for a key (it is called twice per record, as stk::pack_and_communicate packs twice).  Returns, on each processor, the records of the
// keys it is the rendezvous for, by key, each key's records ordered by (proc, position): the order they arrive in, so
// it does not depend on anything but what each processor sends.
template <class KEY, class RECORD, class KEY_TO_PROC>
std::map<KEY, std::vector<RendezvousContribution<RECORD>>> gather_at_rendezvous(const stk::ParallelMachine comm,
    const std::vector<std::pair<KEY, RECORD>> & keysAndRecords,
    const KEY_TO_PROC & keyToProc)
{
  stk::CommSparse toRendezvous(comm);
  stk::pack_and_communicate(toRendezvous,
      [&]()
      {
        for (size_t position = 0; position < keysAndRecords.size(); ++position)
        {
          const auto & [key, record] = keysAndRecords[position];
          stk::CommBuffer & buffer = toRendezvous.send_buffer(keyToProc(key));
          pack_value(buffer, key);
          buffer.pack(position);
          pack_value(buffer, record);
        }
      });
  std::map<KEY, std::vector<RendezvousContribution<RECORD>>> atKeys;
  stk::unpack_communications(toRendezvous,
      [&](int proc)
      {
        stk::CommBuffer & buffer = toRendezvous.recv_buffer(proc);
        while (buffer.remaining())
        {
          KEY key{};
          RendezvousContribution<RECORD> contribution{proc, 0, RECORD{}};
          unpack_value(buffer, key);
          buffer.unpack(contribution.position);
          unpack_value(buffer, contribution.record);
          atKeys[key].push_back(std::move(contribution));
        }
      });
  return atKeys;
}

// Collective.  Each processor sends values through send(proc, value), called from packValues, which, as for
// stk::pack_and_communicate, must send the same values each of the two times it is called.  Returns the values received,
// ordered by the sending processor, then the order sent.
template <class VALUE, class PACK_VALUES>
std::vector<VALUE> exchange_values(const stk::ParallelMachine comm, const PACK_VALUES & packValues)
{
  stk::CommSparse commSparse(comm);
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        packValues([&](const int proc, const VALUE & value) { pack_value(commSparse.send_buffer(proc), value); });
      });
  std::vector<VALUE> received;
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          VALUE value{};
          unpack_value(buffer, value);
          received.push_back(std::move(value));
        }
      });
  return received;
}

// Collective.  Each processor sends values to local indices of processors through send(proc, index, value), called
// from packValues as for exchange_values.  Returns, for each local index from 0 to numLocalIndices-1, the values sent
// to it, ordered by the sending processor, then the order sent.
template <class VALUE, class PACK_VALUES>
std::vector<std::vector<VALUE>> send_to_local_indices(
    const stk::ParallelMachine comm, const size_t numLocalIndices, const PACK_VALUES & packValues)
{
  stk::CommSparse commSparse(comm);
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        packValues(
            [&](const int proc, const size_t index, const VALUE & value)
            {
              stk::CommBuffer & buffer = commSparse.send_buffer(proc);
              buffer.pack(index);
              pack_value(buffer, value);
            });
      });
  std::vector<std::vector<VALUE>> received(numLocalIndices);
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          size_t index = 0;
          VALUE value{};
          buffer.unpack(index);
          unpack_value(buffer, value);
          STK_ThrowAssert(index < numLocalIndices);
          received[index].push_back(std::move(value));
        }
      });
  return received;
}

} // namespace krino

#endif /* KRINO_KRINO_PARALLEL_UTILS_AKRI_RENDEZVOUSBYKEY_HPP_ */
