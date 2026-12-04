// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshParts.hpp>
#include <Akri_ParallelErrorMessage.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshDebug.hpp>

#include <stk_io/IossBridge.hpp>
#include <Akri_ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_mesh/base/Bucket.hpp>
#include <stk_topology/topology.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <sstream>
#include <vector>

namespace krino {

void connect_all_surfaces_to_all_blocks(stk::mesh::MetaData & meta)
{
  std::vector<const stk::mesh::Part*> blocks;
  for (auto && volumePart : meta.get_mesh_parts())
    if (volumePart->primary_entity_rank() == stk::topology::ELEMENT_RANK)
      blocks.push_back(volumePart);

  for (auto && surfacePart : meta.get_mesh_parts())
    if (surfacePart->primary_entity_rank() == meta.side_rank())
      meta.set_surface_to_block_mapping(surfacePart, blocks);
}

stk::mesh::PartVector get_all_block_parts(const stk::mesh::MetaData & meta)
{
  stk::mesh::PartVector blockParts;
  for (auto * part : meta.get_parts())
    if (part->primary_entity_rank() == stk::topology::ELEMENT_RANK &&
        part->subsets().empty() &&
        part->topology() != stk::topology::INVALID_TOPOLOGY &&
        !stk::mesh::is_auto_declared_part(*part))
      blockParts.push_back(part);
  return blockParts;
}

//--------------------------------------------------------------------------------

const stk::mesh::Part &
find_element_part(const stk::mesh::BulkData& mesh, stk::mesh::Entity elem)
{
  STK_ThrowAssert(mesh.entity_rank(elem) == stk::topology::ELEMENT_RANK);
  const stk::mesh::Part * elem_io_part = nullptr;

  const stk::mesh::PartVector & elem_parts = mesh.bucket(elem).supersets();
  for(stk::mesh::PartVector::const_iterator part_iter = elem_parts.begin(); part_iter != elem_parts.end(); ++part_iter)
  {
    const stk::mesh::Part * const part = *part_iter;
    if (part->primary_entity_rank() == stk::topology::ELEMENT_RANK && part->subsets().empty() && part->topology() != stk::topology::INVALID_TOPOLOGY)
    {
      // there should only be one element rank part without subsets with topology on the element
      STK_ThrowRequireMsg(nullptr == elem_io_part, "For element " << mesh.identifier(elem) << ", more than one element rank part was found: " << elem_io_part->name() << " " << part->name());
      elem_io_part = part;
    }
  }
  STK_ThrowRequire(NULL != elem_io_part);

  return *elem_io_part;
}

void
activate_all_entities(stk::mesh::BulkData & mesh, stk::mesh::Part & activePart)
{
  stk::mesh::PartVector addParts = {&activePart};
  stk::mesh::PartVector removeParts = {};
  std::vector<stk::mesh::Entity> entities;

  stk::mesh::Selector inactiveLocallyOwned = mesh.mesh_meta_data().locally_owned_part() & !activePart;

  for (stk::mesh::EntityRank entity_rank = stk::topology::NODE_RANK; entity_rank <= stk::topology::ELEMENT_RANK; ++entity_rank)
    for (auto&& bucketPtr : mesh.get_buckets(entity_rank, inactiveLocallyOwned))
      entities.insert(entities.end(), bucketPtr->begin(), bucketPtr->end());

  mesh.batch_change_entity_parts(entities, addParts, removeParts);
}

//--------------------------------------------------------------------------------

stk::mesh::PartVector filter_non_io_parts(const stk::mesh::PartVector & all_parts)
{
  stk::mesh::PartVector io_parts;

  for(stk::mesh::PartVector::const_iterator it = all_parts.begin(); it != all_parts.end(); ++it)
  {
    if( stk::io::is_part_io_part(**it) )
    {
      io_parts.push_back(*it);
    }
  }

  return io_parts;
}

static bool entity_has_any_active_element(const stk::mesh::BulkData & mesh, const stk::mesh::Part & activePart, const stk::mesh::Entity entity)
{
  // Requires AURA for parallel consistent answer
  for (auto elem : StkMeshEntities{mesh.begin_elements(entity), mesh.end_elements(entity)})
    if (mesh.bucket(elem).member(activePart))
      return true;
  return false;
}

static void fill_selected_entities_that_need_to_be_made_active_or_inactive(const stk::mesh::BulkData & mesh,
    const stk::mesh::EntityRank entityRank,
    const stk::mesh::Selector & entitySelector,
    const stk::mesh::Part & activePart,
    std::vector<stk::mesh::Entity> & entitiesToMakeActive,
    std::vector<stk::mesh::Entity> & entitiesToMakeInactive)
{
  // Uses entity_has_any_active_element, which requires AURA for parallel consistent answer

  entitiesToMakeActive.clear();
  entitiesToMakeInactive.clear();

  stk::mesh::Selector selectLocallyOwned = entitySelector & mesh.mesh_meta_data().locally_owned_part();
  const stk::mesh::BucketVector & buckets = mesh.get_buckets( entityRank, selectLocallyOwned );

  for ( auto && bucket : buckets )
  {
    const bool isBucketActive = bucket->member(activePart);
    for (auto entity : *bucket)
    {
      if (entity_has_any_active_element(mesh, activePart, entity))
      {
        if (!isBucketActive)
          entitiesToMakeActive.push_back(entity);
      }
      else
      {
        if (isBucketActive)
          entitiesToMakeInactive.push_back(entity);
      }
    }
  }
}

static void check_for_possible_parallel_inconsistency_in_activity(const stk::mesh::BulkData & mesh,
    const stk::mesh::EntityRank entityRank,
    const stk::mesh::Selector & entitySelector,
    const stk::mesh::Part & activePart)
{
  std::ostringstream errLog;
  stk::mesh::Selector selectUnowned = entitySelector & !mesh.mesh_meta_data().locally_owned_part();

  for (auto && bucket : mesh.get_buckets(entityRank, selectUnowned))
  {
    const bool isBucketActive = bucket->member(activePart);
    for (auto entity : *bucket)
      if (isBucketActive != entity_has_any_active_element(mesh, activePart, entity))
        errLog << "Possible parallel inconsistency for " << debug_entity_1line(mesh, entity) << "\n";
  }
  RequireEmptyErrorMsg(mesh.parallel(), errLog.str(), "Cannot determine if active part is parallel consistent.  Contact the krino team.");
}

void
activate_selected_entities_touching_active_elements(stk::mesh::BulkData & mesh,
    const stk::mesh::EntityRank entityRank,
    const stk::mesh::Selector & entitySelector,
    stk::mesh::Part & activePart)
{
  // This method requires AURA to guarantee a parallel consistent result.
  // Otherwise, we must have nested active and inactive elements on each proc for the result
  // to be parallel consistent.
  // I think that CDFEM and krino adaptivity satisfy this nesting requirement.
  // Traditional element death would not, however.
  // So it would be unnecessarily expensive to do the extra communication all the time
  // when we don't have aura.
  // And the usage of krino with traditional element death is possibly rare?
  // So our current strategy is to call check_for_possible_parallel_inconsistency_in_activity
  // at the end if we don't have aura and error out if there is a possible inconsistency.

  std::vector<stk::mesh::Entity> entitiesToMakeActive;
  std::vector<stk::mesh::Entity> entitiesToMakeInactive;

  fill_selected_entities_that_need_to_be_made_active_or_inactive(mesh, entityRank, entitySelector, activePart, entitiesToMakeActive, entitiesToMakeInactive);

  stk::mesh::PartVector activeParts = {&activePart};
  stk::mesh::PartVector inactiveParts;

  const size_t numChanges = entitiesToMakeActive.size() + entitiesToMakeInactive.size();

  if(stk::is_true_on_any_proc(mesh.parallel(), numChanges > 0))
  {
    std::vector<stk::mesh::Entity> entities;
    std::vector<stk::mesh::PartVector> addParts;
    std::vector<stk::mesh::PartVector> removeParts;
    entities.reserve(numChanges);
    addParts.reserve(numChanges);
    removeParts.reserve(numChanges);

    for (auto entity : entitiesToMakeActive)
    {
      entities.push_back(entity);
      addParts.push_back(activeParts);
      removeParts.push_back(inactiveParts);
    }
    for (auto entity : entitiesToMakeInactive)
    {
      entities.push_back(entity);
      addParts.push_back(inactiveParts);
      removeParts.push_back(activeParts);
    }

    mesh.batch_change_entity_parts(entities, addParts, removeParts);
  }

  if (!mesh.is_automatic_aura_on() && mesh.parallel_size() > 1)
    check_for_possible_parallel_inconsistency_in_activity(mesh, entityRank, entitySelector, activePart);
}

stk::mesh::PartVector get_removable_parts(const stk::mesh::BulkData & /*mesh*/, const stk::mesh::Bucket & bucket)
{
  stk::mesh::PartVector removable_parts;
  for ( auto&& part : bucket.supersets() )
  {
    stk::mesh::EntityRank part_rank = part->primary_entity_rank();
    if ((part_rank == stk::topology::INVALID_RANK || part_rank == bucket.entity_rank()) &&
        (!stk::mesh::is_auto_declared_part(*part) || stk::mesh::is_topology_root_part(*part)))
    {
      removable_parts.push_back(part);
    }
  }
  return removable_parts;
}

stk::mesh::PartVector get_removable_parts(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity)
{
  return get_removable_parts(mesh, mesh.bucket(entity));
}

} // namespace krino
