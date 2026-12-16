// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SmallElementDeletion.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_ElementMeasures.hpp>
#include <Akri_TopologyData.hpp>
#include <Akri_MeshCommunication.hpp>

#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <Akri_FieldRef.hpp>
#include <stk_util/environment/Env.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Bucket.hpp>
#include <stk_topology/topology.hpp>
#include <vector>

namespace krino {

static std::vector<stk::mesh::Entity> get_owned_vertex_nodes_with_nodal_volume_below_threshold(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & blockSelector, const double threshold)
{
  STK_ThrowRequireMsg(mesh.is_automatic_aura_on() || mesh.parallel_size() == 1, "Method requires automatic aura.");

  // This would be more efficient if a nodal field was used because it could compute the element volume only once.
  std::vector<stk::mesh::Entity> ownedNodesWithNodalVolBelowThreshold;

  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
  std::vector<stk::math::Vector3d> elementNodeCoords;

  stk::mesh::Selector ownedBlockSelector = mesh.mesh_meta_data().locally_owned_part() & blockSelector;

  const stk::mesh::BucketVector & buckets = mesh.get_buckets( stk::topology::NODE_RANK, ownedBlockSelector );

  for ( auto && bucket : buckets )
  {
    for ( auto && node : *bucket )
    {
      double nodalVolume = 0.;
      bool isVertexNodeOfSelectedElem = false;
      const StkMeshEntities nodeElems{mesh.begin_elements(node), mesh.end_elements(node)};
      const stk::mesh::ConnectivityOrdinal* nodeElemOrds = mesh.begin_element_ordinals(node);
      for (size_t iElem=0; iElem<nodeElems.size(); ++iElem)
      {
        const stk::mesh::Entity element = nodeElems[iElem];
        const stk::mesh::Bucket & elemBucket = mesh.bucket(element);
        if (blockSelector(elemBucket) && is_vertex_node_of_element(elemBucket.topology(), nodeElemOrds[iElem]))
        {
          isVertexNodeOfSelectedElem = true;
          nodalVolume += compute_element_volume(mesh, element, coordsField);
        }

        if (nodalVolume >= threshold)
          break;
      }
      if (isVertexNodeOfSelectedElem && nodalVolume < threshold)
        ownedNodesWithNodalVolBelowThreshold.push_back(node);
    }
  }
  return ownedNodesWithNodalVolBelowThreshold;
}

static std::vector<stk::mesh::Entity> get_nodes_with_no_attached_elements(const stk::mesh::BulkData & mesh)
{
  STK_ThrowRequireMsg(mesh.is_automatic_aura_on() || mesh.parallel_size() == 1, "Method requires automatic aura.");

  std::vector<stk::mesh::Entity> nodesWithNoAttachedElements;

  for ( auto && bucket : mesh.buckets(stk::topology::NODE_RANK) )
    for ( auto && node : *bucket )
      if (mesh.num_elements(node) == 0)
        nodesWithNoAttachedElements.push_back(node);

  return nodesWithNoAttachedElements;
}

static
void append_shared_entities_to_owned_ones(const stk::mesh::BulkData & mesh,
    std::vector<stk::mesh::Entity> & entities)
{
  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_sharing_procs(mesh, entities, commSparse);

  const std::vector<stk::mesh::Entity> sharedEntities = unpack_entities_from_other_procs(mesh, commSparse);
  entities.insert(entities.end(), sharedEntities.begin(), sharedEntities.end());
}

//--------------------------------------------------------------------------------

void delete_node_and_all_entities_using_it(stk::mesh::BulkData & mesh, const stk::mesh::Entity node)
{
  std::vector<stk::mesh::Entity> relatives;

  const stk::mesh::EntityRank highestEntityRank = static_cast<stk::mesh::EntityRank>(mesh.mesh_meta_data().entity_rank_count()-1);
  for (stk::mesh::EntityRank irank = highestEntityRank; irank != stk::topology::NODE_RANK; --irank)
  {
    relatives.assign(mesh.begin(node, irank), mesh.end(node, irank));
    for (auto && relative : relatives)
      STK_ThrowRequire(mesh.destroy_entity(relative));
  }
  STK_ThrowRequire(mesh.destroy_entity(node));
}

static void delete_nodes_and_all_entities_using_them(stk::mesh::BulkData & mesh, const std::vector<stk::mesh::Entity> & nodesToDelete)
{
  mesh.modification_begin();
  for (auto && node : nodesToDelete)
    delete_node_and_all_entities_using_it(mesh, node);
  mesh.modification_end();
}

static size_t delete_vertex_nodes_with_nodal_volume_below_threshold_and_all_entities_using_them(stk::mesh::BulkData & mesh, const stk::mesh::Selector & blockSelector, const double threshold)
{
  std::vector<stk::mesh::Entity> nodesToDelete = get_owned_vertex_nodes_with_nodal_volume_below_threshold(mesh, blockSelector, threshold);
  const size_t globalNumNodesToDelete = stk::get_global_sum(mesh.parallel(), nodesToDelete.size());

  if (globalNumNodesToDelete > 0)
  {
    append_shared_entities_to_owned_ones(mesh, nodesToDelete);
    delete_nodes_and_all_entities_using_them(mesh, nodesToDelete);
  }
  return globalNumNodesToDelete;
}

static size_t delete_nodes_with_no_attached_elements(stk::mesh::BulkData & mesh)
{
  const std::vector<stk::mesh::Entity> nodesToDelete = get_nodes_with_no_attached_elements(mesh);
  const size_t globalNumNodesToDelete = stk::get_global_sum(mesh.parallel(), nodesToDelete.size());

  if (globalNumNodesToDelete > 0)
    delete_nodes_and_all_entities_using_them(mesh, nodesToDelete);

  return globalNumNodesToDelete;
}

void delete_all_entities_using_vertex_nodes_with_nodal_volume_below_threshold(stk::mesh::BulkData & mesh, const stk::mesh::Selector & blockSelector, const double threshold)
{
  const int maxIterations = 10;
  int iteration = 0;
  bool deletedAll = false;
  while (!deletedAll && ++iteration <= maxIterations)
  {
    const size_t numNodesDeletedWithSmallVolume = delete_vertex_nodes_with_nodal_volume_below_threshold_and_all_entities_using_them(mesh, blockSelector, threshold);
    if (numNodesDeletedWithSmallVolume > 0)
    {
      sierra::Env::outputP0() << "Iteration " << iteration << ":" << std::endl;
      sierra::Env::outputP0() << "  Deleted " << numNodesDeletedWithSmallVolume << " node(s) with a nodal volume less than " << threshold << " (and all attached entities)." << std::endl;
      const size_t numNodesDeletedWithNoElements = delete_nodes_with_no_attached_elements(mesh);
      sierra::Env::outputP0() << "  Deleted " << numNodesDeletedWithNoElements << " node(s) that have no attached elements." << std::endl;
    }
    else
      deletedAll = true;
  }
  if (deletedAll)
    sierra::Env::outputP0() << "Successfully deleted all nodes with a nodal volume less than " << threshold << "." << std::endl;
  else
    sierra::Env::outputP0() << "Terminating after performing max iterations.  There still may be nodes with a nodal volume less than " << threshold << "." << std::endl;
}

} // namespace krino
