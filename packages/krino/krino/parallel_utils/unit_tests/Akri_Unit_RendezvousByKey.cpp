// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_RendezvousByKey.hpp>

#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

#include <array>
#include <variant>
#include <vector>

namespace krino
{

namespace
{

// A record of variable size, packed with the overloads for std::vector and std::variant.
using RendezvousTestRecord = std::variant<int, std::vector<std::array<int, 2>>>;

} // namespace

// Every processor sends keys 0 to 4, each twice, to processor key % numProcs.  Each key's records arrive from every
// processor, in order of processor, then position.
TEST(RendezvousByKey, gather_recordsOfEachKeyFromEveryProcessorInOrder)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  const int numProcs = stk::parallel_machine_size(comm);
  const int me = stk::parallel_machine_rank(comm);
  std::vector<std::pair<int, int>> keysAndRecords;
  for (int copy = 0; copy < 2; ++copy)
    for (int key = 0; key < 5; ++key)
      keysAndRecords.push_back({key, 100 * me + 10 * copy + key});

  const auto atKeys = gather_at_rendezvous(comm, keysAndRecords, [&](const int key) { return key % numProcs; });
  size_t numKeys = 0;
  for (auto & [key, contributions] : atKeys)
  {
    EXPECT_EQ(me, key % numProcs);
    ++numKeys;
    ASSERT_EQ(size_t(2 * numProcs), contributions.size());
    for (size_t i = 0; i < contributions.size(); ++i)
    {
      const int proc = i / 2;
      const int copy = i % 2;
      EXPECT_EQ(proc, contributions[i].proc);
      EXPECT_EQ(size_t(5 * copy + key), contributions[i].position);
      EXPECT_EQ(100 * proc + 10 * copy + key, contributions[i].record);
    }
  }
  EXPECT_EQ(5u, stk::get_global_sum(comm, numKeys));
}

TEST(RendezvousByKey, gather_variableSizeRecords)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  const int me = stk::parallel_machine_rank(comm);
  const std::vector<std::pair<int, RendezvousTestRecord>> keysAndRecords{
      {7, RendezvousTestRecord(me)}, {7, RendezvousTestRecord(std::vector<std::array<int, 2>>(me + 1, {{me, 3}}))}};
  const auto atKeys = gather_at_rendezvous(comm, keysAndRecords, [](const int) { return 0; });
  if (me != 0)
  {
    EXPECT_TRUE(atKeys.empty());
    return;
  }
  const auto & contributions = atKeys.at(7);
  ASSERT_EQ(size_t(2 * stk::parallel_machine_size(comm)), contributions.size());
  for (auto & contribution : contributions)
  {
    if (contribution.position == 0)
    {
      EXPECT_EQ(contribution.proc, std::get<int>(contribution.record));
    }
    else
    {
      const auto & pairs = std::get<1>(contribution.record);
      ASSERT_EQ(size_t(contribution.proc + 1), pairs.size());
      for (auto & pair : pairs)
        EXPECT_EQ((std::array<int, 2>{{contribution.proc, 3}}), pair);
    }
  }
}

// Each processor sends its rank to every processor's local index (rank + 1) % 3.
TEST(RendezvousByKey, sendToLocalIndices_valuesByIndexInProcessorOrder)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  const int numProcs = stk::parallel_machine_size(comm);
  const int me = stk::parallel_machine_rank(comm);
  const auto received = send_to_local_indices<int>(comm,
      3,
      [&](const auto & send)
      {
        for (int proc = 0; proc < numProcs; ++proc)
          send(proc, size_t((me + 1) % 3), me);
      });
  ASSERT_EQ(3u, received.size());
  std::vector<std::vector<int>> expected(3);
  for (int proc = 0; proc < numProcs; ++proc)
    expected[(proc + 1) % 3].push_back(proc);
  EXPECT_EQ(expected, received);
}

TEST(RendezvousByKey, exchangeValues_inProcessorOrder)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  const int numProcs = stk::parallel_machine_size(comm);
  const int me = stk::parallel_machine_rank(comm);
  const std::vector<int> received = exchange_values<int>(comm,
      [&](const auto & send)
      {
        send((me + 1) % numProcs, 10 * me);
        send((me + 1) % numProcs, 10 * me + 1);
      });
  const int from = (me + numProcs - 1) % numProcs;
  EXPECT_EQ((std::vector<int>{10 * from, 10 * from + 1}), received);
}

// Only the last processor sends records, under array keys, as stk::math::Vector3d, to processor 0: the others send
// nothing and, but for processor 0, receive nothing.
TEST(RendezvousByKey, gather_fromOneProcessorToAnother_vectorRecordsUnderArrayKeys)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  const int numProcs = stk::parallel_machine_size(comm);
  const int me = stk::parallel_machine_rank(comm);
  std::vector<std::pair<std::array<int, 2>, stk::math::Vector3d>> keysAndRecords;
  if (me == numProcs - 1)
    keysAndRecords = {{{{1, 2}}, stk::math::Vector3d(0.5, 1., 1.5)}, {{{1, 2}}, stk::math::Vector3d(-1., 0., 1.e-17)},
        {{{3, 0}}, stk::math::Vector3d(2., 3., 4.)}};
  const auto atKeys = gather_at_rendezvous(comm, keysAndRecords, [](const std::array<int, 2> &) { return 0; });
  if (me != 0)
  {
    EXPECT_TRUE(atKeys.empty());
    return;
  }
  ASSERT_EQ(2u, atKeys.size());
  const auto & atFirst = atKeys.at({{1, 2}});
  ASSERT_EQ(2u, atFirst.size());
  for (size_t i = 0; i < 2; ++i)
  {
    EXPECT_EQ(numProcs - 1, atFirst[i].proc);
    EXPECT_EQ(i, atFirst[i].position);
  }
  EXPECT_EQ(stk::math::Vector3d(0.5, 1., 1.5), atFirst[0].record);
  EXPECT_EQ(stk::math::Vector3d(-1., 0., 1.e-17), atFirst[1].record);
  const auto & atSecond = atKeys.at({{3, 0}});
  ASSERT_EQ(1u, atSecond.size());
  EXPECT_EQ(stk::math::Vector3d(2., 3., 4.), atSecond[0].record);
}

// Only processor 0 sends, and only to the last processor: the others get nothing at their indices.
TEST(RendezvousByKey, sendToLocalIndices_fromOneProcessorToAnother)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  const int numProcs = stk::parallel_machine_size(comm);
  const int me = stk::parallel_machine_rank(comm);
  const auto received = send_to_local_indices<std::array<double, 2>>(comm,
      2,
      [&](const auto & send)
      {
        if (me == 0) send(numProcs - 1, size_t(1), std::array<double, 2>{{0.25, -3.}});
      });
  ASSERT_EQ(2u, received.size());
  EXPECT_TRUE(received[0].empty());
  if (me == numProcs - 1)
  {
    EXPECT_EQ((std::vector<std::array<double, 2>>{{{0.25, -3.}}}), received[1]);
  }
  else
  {
    EXPECT_TRUE(received[1].empty());
  }
}

} // namespace krino
