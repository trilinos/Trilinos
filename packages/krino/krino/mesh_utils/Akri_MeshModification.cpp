// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshModification.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshConnectivity.hpp>
#include <Akri_RelationPermutation.hpp>
#include <Akri_MeshCommunication.hpp>
#include <Akri_MeshChecks.hpp>
#include <Akri_MeshDebug.hpp>

#include <stk_mesh/base/Relation.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/EntityLess.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_topology/topology.hpp>
#include <stk_util/util/SortAndUnique.hpp>
#include <map>
#include <utility>
#include <vector>

namespace krino {

void populate_stk_local_ids(stk::mesh::BulkData & mesh)
{
  stk::mesh::Selector selector = mesh.mesh_meta_data().universal_part();
  for (auto rank = stk::topology::NODE_RANK; rank <= stk::topology::ELEMENT_RANK; ++rank)
  {
    unsigned localId = 0;
    auto buckets = mesh.get_buckets(rank, selector);
    for (auto && b : buckets)
    {
      for (unsigned i = 0; i < b->size(); ++i)
      {
        mesh.set_local_id((*b)[i], localId);
        localId++;
      }
    }
  }
}

void
batch_create_sides(stk::mesh::BulkData & mesh, const std::vector<SideDescription> & sideDescriptions)
{
  if (!mesh.has_face_adjacent_element_graph())
  {
    mesh.initialize_face_adjacent_element_graph();
  }

  mesh.modification_begin();
  for (auto && sideDescription : sideDescriptions)
  {
    if (mesh.is_valid(sideDescription.element))
    {
      STK_ThrowAssertMsg(mesh.bucket(sideDescription.element).owned(), "Expecting owned entity");
      if (!mesh.is_valid(stk::mesh::get_side_entity_for_elem_side_pair(mesh, sideDescription.element, sideDescription.elementSideOrdinal)))
      {
        mesh.declare_element_side(sideDescription.element, sideDescription.elementSideOrdinal, sideDescription.sideParts);
      }
    }
  }
  mesh.modification_end();

  ParallelThrowAssert(mesh.parallel(), check_face_and_edge_ownership(mesh));
  ParallelThrowAssert(mesh.parallel(), check_face_and_edge_relations(mesh));
}

//--------------------------------------------------------------------------------

void
disconnect_entity(stk::mesh::BulkData & mesh, stk::mesh::Entity entity)
{
  stk::mesh::EntityRank entity_rank = mesh.entity_rank(entity);
  std::vector<stk::mesh::Entity> relatives;
  std::vector<stk::mesh::ConnectivityOrdinal> relative_ordinals;

  const stk::mesh::EntityRank highest_entity_rank = static_cast<stk::mesh::EntityRank>(mesh.mesh_meta_data().entity_rank_count()-1);
  for (stk::mesh::EntityRank irank = highest_entity_rank; irank != entity_rank; --irank)
  {
    // Previously this attempted to delete forward or backward and still the list got corrupted,
    // so just copy into vector and delete from there.
    relatives.assign(mesh.begin(entity, irank),mesh.end(entity, irank));
    relative_ordinals.assign(mesh.begin_ordinals(entity, irank), mesh.end_ordinals(entity, irank));

    for (size_t irel = 0; irel < relatives.size(); ++irel)
    {
      mesh.destroy_relation( relatives[irel], entity, relative_ordinals[irel]);
    }
  }
}

//--------------------------------------------------------------------------------

bool
disconnect_and_destroy_entity(stk::mesh::BulkData & mesh, stk::mesh::Entity entity)
{
  disconnect_entity(mesh, entity);
  return mesh.destroy_entity(entity);
}

void
attach_sides_to_elements(stk::mesh::BulkData & mesh)
{
  stk::mesh::MetaData & meta = mesh.mesh_meta_data();

  std::vector<stk::mesh::Entity> entities;
  stk::mesh::get_entities( mesh, meta.side_rank(), entities );

  mesh.modification_begin();
  for (auto&& entity : entities)
  {
    attach_entity_to_elements(mesh, entity);
  }
  mesh.modification_end();
}

static bool is_entity_attached_to_element(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity element)
{
  const stk::mesh::EntityRank entityRank = mesh.bucket(entity).topology().rank();
  for (auto && elemEntity : StkMeshEntities{mesh.begin(element, entityRank), mesh.end(element, entityRank)})
    if (elemEntity == entity)
      return true;
  return false;
}

void
attach_entity_to_element_if_not_already_attached(stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity element)
{
  if (!is_entity_attached_to_element(mesh, entity, element))
    attach_entity_to_element(mesh, entity, element);
}

void
attach_entity_to_element(stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity element)
{
  //Sorry! Passing these scratch vectors into stk's declare_relation function is
  //a performance improvement (fewer allocations). But stk will try to clean up
  //this ugliness soon. (i.e., find a better way to get the performance.)
  stk::mesh::OrdinalVector scratch1, scratch2, scratch3;

  const auto & [ordinal, permutation] = determine_ordinal_and_permutation(mesh, element, entity);

  mesh.declare_relation( element, entity, ordinal, permutation, scratch1, scratch2, scratch3 );
  STK_ThrowRequireMsg(is_entity_attached_to_element(mesh, entity, element),  "Could not attach " << debug_entity_1line(mesh,entity) << "  to element " << debug_entity_1line(mesh,element));
}

void
attach_entity_to_elements(stk::mesh::BulkData & mesh, stk::mesh::Entity entity)
{
  //Sorry! Passing these scratch vectors into stk's declare_relation function is
  //a performance improvement (fewer allocations). But stk will try to clean up
  //this ugliness soon. (i.e., find a better way to get the performance.)
  stk::mesh::OrdinalVector scratch1, scratch2, scratch3;

  stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  stk::topology entity_topology = mesh.bucket(entity).topology();
  stk::mesh::EntityRank entity_rank = entity_topology.rank();
  std::vector<stk::mesh::Entity> entity_nodes(mesh.begin_nodes(entity), mesh.end_nodes(entity));
  std::vector<stk::mesh::Entity> entity_elems;
  stk::mesh::get_entities_through_relations(mesh, entity_nodes, stk::topology::ELEMENT_RANK, entity_elems);

  bool have_coincident_shell = false;
  std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation> shell_relationship(stk::mesh::INVALID_CONNECTIVITY_ORDINAL, stk::mesh::INVALID_PERMUTATION);
  for (auto&& elem : entity_elems)
  {
    stk::topology elem_topology = mesh.bucket(elem).topology();
    if (elem_topology.is_shell() && elem_topology.num_nodes() == entity_topology.num_nodes())
    {
      have_coincident_shell = true;
      shell_relationship = determine_shell_side_ordinal_and_permutation(mesh, elem, entity);
      break;
    }
  }

  for (auto&& elem : entity_elems)
  {
    if (!mesh.bucket(elem).member(meta.locally_owned_part()))
    {
      continue;
    }
    const bool alreadyAttached = is_entity_attached_to_element(mesh, entity, elem);
    if (!alreadyAttached)
    {
      std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation> relationship(stk::mesh::INVALID_CONNECTIVITY_ORDINAL, stk::mesh::INVALID_PERMUTATION);
      if (!have_coincident_shell)
      {
        relationship = determine_ordinal_and_permutation(mesh, elem, entity);
      }
      else
      {
        stk::topology elem_topology = mesh.bucket(elem).topology();
        if (elem_topology.is_shell() && elem_topology.num_nodes() == entity_topology.num_nodes())
        {
          STK_ThrowAssertMsg(shell_relationship.second == determine_permutation(mesh, elem, entity, shell_relationship.first), "All shells should have same permutation for side.");
          relationship = shell_relationship;
        }
        else
        {
          relationship = determine_ordinal_and_permutation(mesh, elem, entity);
          const bool elem_polarity = entity_topology.is_positive_polarity(relationship.second);
          const bool shell_polarity = entity_topology.is_positive_polarity(shell_relationship.second);
          if (elem_polarity == shell_polarity)
          {
            // Side does not touch volume element;
            continue;
          }
        }
      }

      mesh.declare_relation( elem, entity, relationship.first, relationship.second, scratch1, scratch2, scratch3 );
      const bool successfullyAttached = (stk::mesh::find_by_ordinal(elem, entity_rank, relationship.first, mesh) == entity);
      if (!successfullyAttached)
      {
        krinolog << "Could not attach " << debug_entity_1line(mesh,entity) << "\n";
        krinolog << "  to element " << debug_entity_1line(mesh,elem) << stk::diag::dendl;
      }
      else if (krinolog.shouldPrint(LOG_DEBUG))
      {
        krinolog << "Attached " << debug_entity_1line(mesh,entity) << "\n";
        krinolog << "  to element " << debug_entity_1line(mesh,elem) << stk::diag::dendl;
      }
      STK_ThrowRequire(successfullyAttached);
    }
  }
}

//--------------------------------------------------------------------------------

void destroy_custom_ghostings(stk::mesh::BulkData & mesh)
{
  const std::vector<stk::mesh::Ghosting *> & ghostings = mesh.ghostings();
  for(unsigned i = stk::mesh::BulkData::AURA+1; i < ghostings.size(); ++i)
  {
    mesh.destroy_ghosting(*ghostings[i]);
  }
}

static void fill_part_changes_to_convert_entity(const stk::mesh::BulkData & mesh,
    const std::map<int,int> & partOrdinalMapping,
    const stk::mesh::Entity entity,
    stk::mesh::PartVector & addParts,
    stk::mesh::PartVector & removeParts)
{
  addParts.clear();
  removeParts.clear();
  const stk::mesh::EntityRank entityRank = mesh.bucket(entity).entity_rank();
  for (auto * part : mesh.bucket(entity).supersets())
  {
    if (part->primary_entity_rank() == entityRank)
    {
      const auto iter = partOrdinalMapping.find(part->mesh_meta_data_ordinal());
      if (iter != partOrdinalMapping.end())
      {
        removeParts.push_back(part);
        if (iter->second >= 0) // Negative part ordinal used to indicate invalid mapping
        {
          addParts.push_back(&mesh.mesh_meta_data().get_part(iter->second));
        }
      }
    }
  }
}

static void append_part_changes_to_convert_entity(const stk::mesh::BulkData & mesh,
    const std::map<int,int> & partOrdinalMapping,
    const stk::mesh::Entity entity,
    std::vector<stk::mesh::Entity> & entitiesToChange,
    std::vector<stk::mesh::PartVector> & addParts,
    std::vector<stk::mesh::PartVector> & removeParts)
{
  stk::mesh::PartVector entityAddParts;
  stk::mesh::PartVector entityRemoveParts;
  fill_part_changes_to_convert_entity(mesh, partOrdinalMapping, entity, entityAddParts, entityRemoveParts);
  entitiesToChange.push_back(entity);
  addParts.push_back(entityAddParts);
  removeParts.push_back(entityRemoveParts);
}

static std::vector<stk::mesh::Entity> get_owned_sides_of_elements(const stk::mesh::BulkData & mesh,
    const std::vector<stk::mesh::Entity> & elements)
{
  const stk::mesh::EntityRank sideRank = mesh.mesh_meta_data().side_rank();
  std::vector<stk::mesh::Entity> ownedElementSides;
  std::vector<stk::mesh::Entity> unownedElementSides;
  for (auto elem : elements)
  {
    for (auto side : StkMeshEntities{mesh.begin(elem, sideRank), mesh.end(elem, sideRank)})
    {
      if (mesh.bucket(side).owned())
        ownedElementSides.push_back(side);
      else
        unownedElementSides.push_back(side);
    }
  }

  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_owning_proc(mesh, unownedElementSides, commSparse);
  const std::vector<stk::mesh::Entity> ownedSidesFromUnownedElements = unpack_entities_from_other_procs(mesh, commSparse);
  ownedElementSides.insert(ownedElementSides.end(), ownedSidesFromUnownedElements.begin(), ownedSidesFromUnownedElements.end());
  stk::util::sort_and_unique(ownedElementSides, stk::mesh::EntityLess(mesh));

  return ownedElementSides;
}

void batch_convert_elements_and_their_sides(stk::mesh::BulkData & mesh, const std::map<int,int> & partOrdinalMapping, const std::vector<stk::mesh::Entity> & elements)
{
  const std::vector<stk::mesh::Entity> ownedSidesToConvert = get_owned_sides_of_elements(mesh, elements);

  std::vector<stk::mesh::Entity> entitiesToChange;
  std::vector<stk::mesh::PartVector> addParts;
  std::vector<stk::mesh::PartVector> removeParts;

  for (auto elem : elements)
    append_part_changes_to_convert_entity(mesh, partOrdinalMapping, elem, entitiesToChange, addParts, removeParts);

  for (auto side : ownedSidesToConvert)
    append_part_changes_to_convert_entity(mesh, partOrdinalMapping, side, entitiesToChange, addParts, removeParts);

  mesh.batch_change_entity_parts(entitiesToChange, addParts, removeParts);
}

} // namespace krino
