// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshOwnership.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshConnectivity.hpp>
#include <Akri_MeshCommunication.hpp>

#include <stk_mesh/base/GetEntities.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <Akri_ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/EntityLess.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_topology/topology.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <algorithm>
#include <vector>

namespace krino {

bool
fix_coincident_element_ownership(stk::mesh::BulkData & mesh)
{
  // This method exploits aura to choose which processor the faces and edges should be owned by
  if (!mesh.is_automatic_aura_on())
  {
    // Make no changes, hope for the best.
    return false;
  }

  stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  stk::mesh::Selector locally_owned_selector(meta.locally_owned_part());

  std::vector<stk::mesh::Entity> elems;
  std::vector<stk::mesh::Entity> coincident_elems;

  std::vector<stk::mesh::EntityProc> entities_to_move;

  stk::mesh::get_selected_entities( locally_owned_selector, mesh.buckets(stk::topology::ELEMENT_RANK), elems );

  for (auto && elem : elems)
  {
    get_partially_and_fully_coincident_elements(mesh, elem, coincident_elems);

    int new_owner = mesh.parallel_owner_rank(elem);
    for (auto && nbr : coincident_elems)
    {
      const int elem_owner = mesh.parallel_owner_rank(nbr);
      if (elem_owner < new_owner) new_owner = elem_owner;
    }

    if (new_owner != mesh.parallel_owner_rank(elem))
    {
      entities_to_move.push_back(stk::mesh::EntityProc(elem, new_owner));
    }
  }

  const int local_made_moves = !entities_to_move.empty();
  int global_made_moves = false;
  stk::all_reduce_max(mesh.parallel(), &local_made_moves, &global_made_moves, 1);

  if (global_made_moves)
  {
    mesh.change_entity_owner(entities_to_move);
  }
  return global_made_moves;
}

static bool is_coincident_shell(const stk::topology elemTopology, const stk::topology entityTopology)
{
  return elemTopology.is_shell() && elemTopology.num_nodes() == entityTopology.num_nodes();
}

static bool has_coincident_shell(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const StkMeshEntities & entityElements)
{
  const stk::topology entityTopology = mesh.bucket(entity).topology();
  for (auto elem : entityElements)
    if (is_coincident_shell(mesh.bucket(elem).topology(), entityTopology))
      return true;
   return false;
}

static int determine_new_owner_for_owned_face_or_edge_to_assure_selected_owned_element(const stk::mesh::BulkData & mesh, const stk::mesh::Entity faceOrEdge, const stk::mesh::Selector & elementSelector)
{
  const int currentOwner = mesh.parallel_rank();
  int newOwner = mesh.parallel_size();
  const StkMeshEntities entityElements{mesh.begin_elements(faceOrEdge), mesh.end_elements(faceOrEdge)};
  const bool hasCoincidentShell = has_coincident_shell(mesh, faceOrEdge, entityElements);
  const stk::topology entityTopology = mesh.bucket(faceOrEdge).topology();
  for (auto elem : entityElements)
  {
    const bool doConsiderElement = (!hasCoincidentShell || is_coincident_shell(mesh.bucket(elem).topology(), entityTopology)) &&
        is_entity_selected(mesh, elementSelector, elem);
    if (doConsiderElement)
    {
      const int elemOwner = mesh.parallel_owner_rank(elem);
      if (elemOwner == currentOwner) return currentOwner;
      if (elemOwner < newOwner) newOwner = elemOwner;
    }
  }
  if (newOwner == mesh.parallel_size()) // No better owner found
    return currentOwner;
  return newOwner;
}

static bool fix_face_and_edge_ownership_to_assure_selected_owned_element_without_using_aura(
    stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector);

bool fix_face_and_edge_ownership_to_assure_selected_owned_element(stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector)
{
  if (mesh.parallel_size() == 1) return false;
  if (!mesh.is_automatic_aura_on())
    return fix_face_and_edge_ownership_to_assure_selected_owned_element_without_using_aura(
        mesh, elementSelector);

  // This method exploits aura to choose which processor the faces and edges should be owned by

  const int parallelRank = mesh.parallel_rank();
  stk::mesh::Selector faceEdgeSelector = mesh.mesh_meta_data().locally_owned_part() & elementSelector;

  std::vector<stk::mesh::EntityProc> entitiesToMove;

  for (auto && edgeOrFaceRank : {stk::topology::EDGE_RANK, stk::topology::FACE_RANK})
  {
    for (auto && bucket : mesh.get_buckets( edgeOrFaceRank, faceEdgeSelector ))
    {
      for ( auto && faceOrEdge : *bucket )
      {
        const int newOwner = determine_new_owner_for_owned_face_or_edge_to_assure_selected_owned_element(mesh, faceOrEdge, elementSelector);
        if (newOwner != parallelRank)
          entitiesToMove.push_back(stk::mesh::EntityProc(faceOrEdge, newOwner));
      }
    }
  }

  if(stk::is_true_on_any_proc(mesh.parallel(), !entitiesToMove.empty()))
  {
    mesh.change_entity_owner(entitiesToMove);
    return true;
  }

  return false;
}

bool fix_face_and_edge_ownership(stk::mesh::BulkData & mesh)
{
  return fix_face_and_edge_ownership_to_assure_selected_owned_element(mesh, mesh.mesh_meta_data().universal_part());
}

static int determine_new_owner_for_owned_node_to_assure_selected_owned_element(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node, const stk::mesh::Selector & elementSelector)
{
  const int currentOwner = mesh.parallel_rank();
  int newOwner = mesh.parallel_size();
  for (auto elem : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
  {
    if (is_entity_selected(mesh, elementSelector, elem))
    {
      const int elemOwner = mesh.parallel_owner_rank(elem);
      if (elemOwner == currentOwner)
        return currentOwner;
      if (elemOwner < newOwner)
        newOwner = elemOwner;
    }
  }
  if (newOwner == mesh.parallel_size()) // No better owner found
    return currentOwner;
  return newOwner;
}

static bool fix_node_ownership_to_assure_selected_owned_element_using_aura(stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector)
{
  // This method exploits aura to choose which processor should own each node.
  STK_ThrowRequireMsg(mesh.is_automatic_aura_on() || mesh.parallel_size() == 1, "Method requires automatic aura.");

  const int parallelRank = mesh.parallel_rank();
  stk::mesh::Selector nodeSelector = mesh.mesh_meta_data().locally_owned_part();

  std::vector<stk::mesh::EntityProc> entitiesToMove;

  for (auto && bucket : mesh.get_buckets( stk::topology::NODE_RANK, nodeSelector ))
  {
    for ( auto && node : *bucket )
    {
      const int newOwner = determine_new_owner_for_owned_node_to_assure_selected_owned_element(mesh, node, elementSelector);
      if (newOwner != parallelRank)
        entitiesToMove.push_back(stk::mesh::EntityProc(node, newOwner));
    }
  }

  if(stk::is_true_on_any_proc(mesh.parallel(), !entitiesToMove.empty()))
  {
    mesh.change_entity_owner(entitiesToMove);
    return true;
  }

  return false;
}

static bool node_has_selected_element(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node, const stk::mesh::Selector & elementSelector)
{
  for (auto elem : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
    if (is_entity_selected(mesh, elementSelector, elem))
      return true;
  return false;
}

static std::vector<int> unpack_procs_that_have_selected_elements(const stk::mesh::BulkData & mesh,
    const std::vector<stk::mesh::Entity> & sortedEntities,
    stk::CommSparse & commSparse)
{
  std::vector<int> procsWithSelectedElem(sortedEntities.size(), mesh.parallel_size());
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);

    while ( buffer.remaining() )
    {
      stk::mesh::EntityKey entityKey;
      commSparse.recv_buffer(procId).unpack(entityKey);
      stk::mesh::Entity entity = mesh.get_entity(entityKey);
      STK_ThrowRequire(mesh.is_valid(entity));
      const auto iter = std::lower_bound(
          sortedEntities.begin(), sortedEntities.end(), entity, stk::mesh::EntityLess(mesh));
      if (iter != sortedEntities.end() && *iter == entity)
      {
        const size_t index = std::distance(sortedEntities.begin(), iter);
        procsWithSelectedElem[index] = std::min(procsWithSelectedElem[index], procId);
      }
    }
  });
  return procsWithSelectedElem;
}

static bool fix_node_ownership_to_assure_selected_owned_element_without_using_aura(stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector)
{
  std::vector<stk::mesh::Entity> ownedNodesWithoutSelectedElems;
  std::vector<stk::mesh::Entity> unownedNodesWithSelectedElems;

  for (auto && bucket : mesh.buckets(stk::topology::NODE_RANK))
  {
    if (bucket->owned())
    {
      for (auto && node : *bucket)
        if (!node_has_selected_element(mesh, node, elementSelector))
          ownedNodesWithoutSelectedElems.push_back(node);
    }
    else
    {
      for (auto && node : *bucket)
        if (node_has_selected_element(mesh, node, elementSelector))
          unownedNodesWithSelectedElems.push_back(node);
    }
  }

  if(stk::is_true_on_all_procs(mesh.parallel(), ownedNodesWithoutSelectedElems.empty()))
    return false;

  std::sort(ownedNodesWithoutSelectedElems.begin(), ownedNodesWithoutSelectedElems.end(), stk::mesh::EntityLess(mesh));

  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_owning_proc(mesh, unownedNodesWithSelectedElems, commSparse);
  const std::vector<int> newOwners =
      unpack_procs_that_have_selected_elements(mesh, ownedNodesWithoutSelectedElems, commSparse);

  std::vector<stk::mesh::EntityProc> entitiesToMove;
  STK_ThrowRequire(newOwners.size() == ownedNodesWithoutSelectedElems.size());
  entitiesToMove.reserve(ownedNodesWithoutSelectedElems.size());
  for (size_t i=0; i<ownedNodesWithoutSelectedElems.size(); ++i)
    if (newOwners[i] < mesh.parallel_size()) // otherwise no processor has a selected element of the node, so it stays, as with aura
      entitiesToMove.emplace_back(ownedNodesWithoutSelectedElems[i], newOwners[i]);

  if (stk::is_true_on_any_proc(mesh.parallel(), !entitiesToMove.empty()))
  {
    mesh.change_entity_owner(entitiesToMove);
    return true;
  }
  return false;
}

// Whether this processor owns an element of the face or edge that would keep it as owner in the
// aura version: a selected element, and a coincident shell if the face or edge has one.
static bool face_or_edge_has_locally_owned_selected_element(const stk::mesh::BulkData & mesh,
    const stk::mesh::Entity faceOrEdge,
    const stk::mesh::Selector & elementSelector)
{
  const StkMeshEntities entityElements{
      mesh.begin_elements(faceOrEdge), mesh.end_elements(faceOrEdge)};
  const bool hasCoincidentShell = has_coincident_shell(mesh, faceOrEdge, entityElements);
  const stk::topology entityTopology = mesh.bucket(faceOrEdge).topology();
  for (auto elem : entityElements)
    if (mesh.bucket(elem).owned() &&
        (!hasCoincidentShell ||
            is_coincident_shell(mesh.bucket(elem).topology(), entityTopology)) &&
        is_entity_selected(mesh, elementSelector, elem))
      return true;
  return false;
}

// Without aura, the owner of a face or edge does not see the elements of other processors, so the
// processors that own a selected element of a shared face or edge tell its owner, which moves it to
// the lowest of them if it does not own one itself.
static bool fix_face_and_edge_ownership_to_assure_selected_owned_element_without_using_aura(
    stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector)
{
  std::vector<stk::mesh::Entity> ownedWithoutSelectedElems;
  std::vector<stk::mesh::Entity> sharedUnownedWithSelectedElems;

  for (auto && edgeOrFaceRank : {stk::topology::EDGE_RANK, stk::topology::FACE_RANK})
  {
    for (auto && bucket : mesh.buckets(edgeOrFaceRank))
    {
      if (bucket->owned())
      {
        for (auto && faceOrEdge : *bucket)
          if (!face_or_edge_has_locally_owned_selected_element(mesh, faceOrEdge, elementSelector))
            ownedWithoutSelectedElems.push_back(faceOrEdge);
      }
      else if (bucket->shared())
      {
        for (auto && faceOrEdge : *bucket)
          if (face_or_edge_has_locally_owned_selected_element(mesh, faceOrEdge, elementSelector))
            sharedUnownedWithSelectedElems.push_back(faceOrEdge);
      }
    }
  }

  if (stk::is_true_on_all_procs(mesh.parallel(), ownedWithoutSelectedElems.empty())) return false;

  std::sort(ownedWithoutSelectedElems.begin(),
      ownedWithoutSelectedElems.end(),
      stk::mesh::EntityLess(mesh));

  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_owning_proc(mesh, sharedUnownedWithSelectedElems, commSparse);
  const std::vector<int> newOwners =
      unpack_procs_that_have_selected_elements(mesh, ownedWithoutSelectedElems, commSparse);

  std::vector<stk::mesh::EntityProc> entitiesToMove;
  for (size_t i = 0; i < ownedWithoutSelectedElems.size(); ++i)
    if (newOwners[i] < mesh.parallel_size()) // otherwise no processor has a better claim
      entitiesToMove.emplace_back(ownedWithoutSelectedElems[i], newOwners[i]);

  if (stk::is_true_on_any_proc(mesh.parallel(), !entitiesToMove.empty()))
  {
    mesh.change_entity_owner(entitiesToMove);
    return true;
  }
  return false;
}

bool fix_node_ownership_to_assure_selected_owned_element(stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector)
{
  if (mesh.parallel_size() == 1)
    return false;
  if (mesh.is_automatic_aura_on())
    return fix_node_ownership_to_assure_selected_owned_element_using_aura(mesh, elementSelector);
  return fix_node_ownership_to_assure_selected_owned_element_without_using_aura(mesh, elementSelector);
  return false;
}

} // namespace krino
