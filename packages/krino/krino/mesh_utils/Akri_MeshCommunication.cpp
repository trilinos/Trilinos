// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshCommunication.hpp>

#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/FieldParallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_mesh/base/FieldBase.hpp>
#include <set>
#include <vector>

namespace krino {

void fill_node_ids_for_nodes(const stk::mesh::BulkData & mesh, const std::vector<stk::mesh::Entity> & parentNodes, std::vector<stk::mesh::EntityId> & parentNodeIds)
{
  parentNodeIds.clear();
  parentNodeIds.reserve(parentNodes.size());
  for (auto parent : parentNodes)
    parentNodeIds.push_back(mesh.identifier(parent));
}

size_t get_global_num_entities(const stk::mesh::BulkData& mesh, stk::mesh::EntityRank entityRank)
{
  size_t numEntities = stk::mesh::count_selected_entities(mesh.mesh_meta_data().locally_owned_part(), mesh.buckets(entityRank));
  const size_t localNumEntities = numEntities;
  stk::all_reduce_sum(mesh.parallel(), &localNumEntities, &numEntities, 1);
  return numEntities;
}

size_t get_global_num_entities(const stk::mesh::BulkData& mesh, const stk::mesh::Part & part)
{
  size_t numEntities = stk::mesh::count_selected_entities(mesh.mesh_meta_data().locally_owned_part() & part, mesh.buckets(part.primary_entity_rank()));
  const size_t localNumEntities = numEntities;
  stk::all_reduce_sum(mesh.parallel(), &localNumEntities, &numEntities, 1);
  return numEntities;
}

void fill_procs_owning_or_sharing_or_ghosting_node(const stk::mesh::BulkData& bulkData, stk::mesh::Entity node, std::vector<int> & procsOwningSharingOrGhostingNode)
{
    STK_ThrowAssert(bulkData.parallel_owner_rank(node)==bulkData.parallel_rank());
    bulkData.comm_procs(node, procsOwningSharingOrGhostingNode);
    procsOwningSharingOrGhostingNode.push_back(bulkData.parallel_rank());
}

void pack_entities_for_sharing_procs(const stk::mesh::BulkData & mesh,
    const std::vector<stk::mesh::Entity> & entities,
    stk::CommSparse &commSparse)
{
  std::vector<int> sharingProcs;
  stk::pack_and_communicate(commSparse,[&]()
  {
    for (auto entity : entities)
    {
      if (mesh.bucket(entity).shared())
      {
        mesh.comm_shared_procs(entity, sharingProcs);
        for (int procId : sharingProcs)
          commSparse.send_buffer(procId).pack(mesh.entity_key(entity));
      }
    }
  });
}

std::vector<stk::mesh::Entity> unpack_entities_from_other_procs(const stk::mesh::BulkData & mesh,
    stk::CommSparse &commSparse)
{
  std::vector<stk::mesh::Entity> entities;
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);

    while ( buffer.remaining() )
    {
      stk::mesh::EntityKey entityKey;
      commSparse.recv_buffer(procId).unpack(entityKey);
      stk::mesh::Entity entity = mesh.get_entity(entityKey);
      STK_ThrowRequire(mesh.is_valid(entity));
      entities.push_back(entity);
    }
  });
  return entities;
}

void unpack_entities_from_other_procs(const stk::mesh::BulkData & mesh,
    std::set<stk::mesh::Entity> & entities,
    stk::CommSparse &commSparse)
{
  entities.clear();
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);

    while ( buffer.remaining() )
    {
      stk::mesh::EntityKey entityKey;
      commSparse.recv_buffer(procId).unpack(entityKey);
      entities.insert(mesh.get_entity(entityKey));
    }
  });
}

void communicate_entities_to_owning_proc(const stk::mesh::BulkData & mesh, const std::vector<stk::mesh::Entity> & entitiesToSend, std::vector<stk::mesh::Entity> & entitiesReceived)
{
  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_owning_proc(mesh, entitiesToSend, commSparse);
  entitiesReceived = unpack_entities_from_other_procs(mesh, commSparse);
}

void communicate_shared_nodes_to_sharing_procs(const stk::mesh::BulkData & mesh, std::set<stk::mesh::Entity> & nodes)
{
  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_sharing_procs(mesh, std::vector<stk::mesh::Entity>(nodes.begin(), nodes.end()), commSparse);
  for (auto node : unpack_entities_from_other_procs(mesh, commSparse))
    nodes.insert(node);
}

void parallel_sync_fields(const stk::mesh::BulkData & mesh, const std::vector<const stk::mesh::FieldBase *> & fields)
{
  for (auto && f : fields)
  {
    f->sync_to_host();
    f->modify_on_host();
  }
  stk::mesh::communicate_field_data(mesh, fields);
}

void parallel_sync_fields(const stk::mesh::BulkData & mesh, const stk::mesh::FieldVector & fields)
{
  const std::vector<const stk::mesh::FieldBase *> constFields(fields.begin(), fields.end());
  parallel_sync_fields(mesh, constFields);
}

void parallel_sync_all_fields(const stk::mesh::BulkData & mesh)
{
  parallel_sync_fields(mesh, mesh.mesh_meta_data().get_fields());
}

} // namespace krino
