// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <algorithm>
#include <memory>
#include <set>
#include <vector>
#include <stk_mesh/base/MeshBuilder.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/GetEntities.hpp>

#include <Akri_MeshCommunication.hpp>
#include <Akri_Unit_MeshHelpers.hpp>

namespace krino {

/*  A strip of quads, one per processor: quad i on processor i, with bottom nodes i+1, i+2 and top
 *  nodes n+2+i, n+3+i for n processors.  So processor i shares nodes i+2 and n+3+i with processor i+1.
 *    n+2 -- n+3 -- ... -- 2n+2
 *     | 0    | 1   ...  n-1 |
 *     1  --  2  -- ... -- n+1
 */
class MeshCommunicationStrip : public ::testing::Test
{
protected:
  void SetUp() override
  {
    numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
    rank = stk::parallel_machine_rank(MPI_COMM_WORLD);
    meshPtr = stk::mesh::MeshBuilder(MPI_COMM_WORLD).set_spatial_dimension(2).set_aura_option(stk::mesh::BulkData::NO_AUTO_AURA).create();
    stk::mesh::MetaData & meta = mesh().mesh_meta_data();
    stk::mesh::Part & block_1 = meta.declare_part_with_topology("block_1", stk::topology::QUAD_4_2D);
    meta.commit();

    std::vector<stk::mesh::EntityIdVector> elemNodes;
    std::vector<int> elemProcs;
    std::vector<stk::mesh::PartVector> elemParts;
    const stk::mesh::EntityId n = numProcs;
    for (int i=0; i<numProcs; ++i)
    {
      const stk::mesh::EntityId id = i;
      elemNodes.push_back({id+1, id+2, n+3+id, n+2+id});
      elemProcs.push_back(i);
      elemParts.push_back({&block_1});
    }
    build_mesh(mesh(), elemNodes, elemProcs, elemParts);
  }

  stk::mesh::BulkData & mesh() { return *meshPtr; }
  stk::mesh::Entity node(const stk::mesh::EntityId id) { return mesh().get_entity(stk::topology::NODE_RANK, id); }

  std::unique_ptr<stk::mesh::BulkData> meshPtr;
  int numProcs = 0;
  int rank = 0;
};

TEST_F(MeshCommunicationStrip, communicateSharedNodesToSharingProcs_eachProcessorGetsTheNodesItsSharersHave)
{
  if (numProcs < 2) return;

  // Each processor has the bottom node it shares with the next processor, and processor 0 also has its
  // unshared node 1.
  std::set<stk::mesh::Entity> nodes;
  if (rank < numProcs-1) nodes.insert(node(rank+2));
  if (rank == 0) nodes.insert(node(1));

  communicate_shared_nodes_to_sharing_procs(mesh(), nodes);

  std::set<stk::mesh::Entity> expectedNodes;
  if (rank < numProcs-1) expectedNodes.insert(node(rank+2));
  if (rank > 0) expectedNodes.insert(node(rank+1));
  if (rank == 0) expectedNodes.insert(node(1));
  EXPECT_EQ(expectedNodes, nodes);
}

TEST_F(MeshCommunicationStrip, communicateEntitiesToOwningProc_ownerGetsTheNodesOthersSend)
{
  if (numProcs < 2) return;

  // Each processor sends all its nodes, so owners get each shared node from its other sharer.
  std::vector<stk::mesh::Entity> nodesToSend;
  stk::mesh::get_entities(mesh(), stk::topology::NODE_RANK, nodesToSend);

  std::vector<stk::mesh::Entity> nodesReceived;
  communicate_entities_to_owning_proc(mesh(), nodesToSend, nodesReceived);

  std::vector<stk::mesh::Entity> expectedNodes;
  stk::mesh::get_entities(mesh(), stk::topology::NODE_RANK, mesh().mesh_meta_data().locally_owned_part() & mesh().mesh_meta_data().globally_shared_part(), expectedNodes);

  std::sort(nodesReceived.begin(), nodesReceived.end());
  std::sort(expectedNodes.begin(), expectedNodes.end());
  EXPECT_EQ(expectedNodes, nodesReceived);
}

}
