// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshChecks.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshConnectivity.hpp>
#include <Akri_RelationPermutation.hpp>
#include <Akri_MeshDebug.hpp>

#include <stk_mesh/base/Relation.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_ParallelErrorMessage.hpp>
#include <Akri_RendezvousByKey.hpp>
#include <Akri_ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_mesh/base/Bucket.hpp>
#include <stk_topology/topology.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <algorithm>
#include <utility>
#include <vector>

namespace krino {

//--------------------------------------------------------------------------------

bool
check_induced_parts(const stk::mesh::BulkData & mesh)
{

  // This method requires aura to work correctly.
  if (!mesh.is_automatic_aura_on() && mesh.parallel_size() > 1)
  {
    // Skip check if we don't have aura
    return true;
  }

  bool success = true;

  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  stk::mesh::Selector not_ghost_selector(meta.locally_owned_part() | meta.globally_shared_part());

  std::vector< stk::mesh::Entity> entities;

  for (stk::mesh::EntityRank entity_rank = stk::topology::NODE_RANK; entity_rank <= stk::topology::ELEMENT_RANK; ++entity_rank)
  {
    stk::mesh::get_selected_entities( not_ghost_selector, mesh.buckets(entity_rank), entities );

    for (unsigned i=0; i<entities.size(); ++i)
    {
      stk::mesh::Entity entity = entities[i];
      const stk::mesh::PartVector & entity_parts = mesh.bucket(entity).supersets();

      // Make sure all entity_rank parts parts are found on the lower rank entities
      for (stk::mesh::EntityRank relative_rank = stk::topology::NODE_RANK; relative_rank < entity_rank; ++relative_rank)
      {
        for(stk::mesh::PartVector::const_iterator part_iter = entity_parts.begin(); part_iter != entity_parts.end(); ++part_iter)
        {
          const stk::mesh::Part * const entity_part = *part_iter;
          if (entity_part->primary_entity_rank() == entity_rank && !entity_part->force_no_induce())
          {
            bool have_relative_missing_part = false;
            const unsigned num_relatives = mesh.num_connectivity(entity, relative_rank);
            const stk::mesh::Entity* relatives = mesh.begin(entity, relative_rank);
            for (unsigned it_rel=0; it_rel<num_relatives && !have_relative_missing_part; ++it_rel)
            {
              stk::mesh::Entity relative = relatives[it_rel];
              if (!mesh.is_valid(relative)) continue;
              const stk::mesh::PartVector & relative_parts = mesh.bucket(relative).supersets();
              if (std::find(relative_parts.begin(), relative_parts.end(), entity_part) == relative_parts.end())
              {
                have_relative_missing_part = true;
              }
            }

            if (have_relative_missing_part)
            {
              success = false;
              krinolog << "Missing induction. Part " << entity_part->name() << " is found on " << mesh.entity_key(entity) << " but is missing from relatives: ";
              for (unsigned it_rel=0; it_rel<num_relatives; ++it_rel)
              {
                stk::mesh::Entity relative = relatives[it_rel];
                if (!mesh.is_valid(relative)) continue;
                const stk::mesh::PartVector & relative_parts = mesh.bucket(relative).supersets();
                if (std::find(relative_parts.begin(), relative_parts.end(), entity_part) == relative_parts.end())
                {
                  krinolog << mesh.entity_key(relative) << " ";
                }
              }
              krinolog << stk::diag::dendl;
            }
          }
        }
      }

      // Make sure higher ranked parts are found on an actual higher ranked entity
      for (stk::mesh::EntityRank relative_rank = stk::mesh::EntityRank(entity_rank+1); relative_rank <= stk::topology::ELEMENT_RANK; ++relative_rank)
      {
        for(stk::mesh::PartVector::const_iterator part_iter = entity_parts.begin(); part_iter != entity_parts.end(); ++part_iter)
        {
          const stk::mesh::Part * const entity_part = *part_iter;
          if (entity_part->primary_entity_rank() == relative_rank)
          {
            bool found_relative_with_part = false;
            const unsigned num_relatives = mesh.num_connectivity(entity, relative_rank);
            const stk::mesh::Entity* relatives = mesh.begin(entity, relative_rank);
            for (unsigned it_rel=0; it_rel<num_relatives && !found_relative_with_part; ++it_rel)
            {
              stk::mesh::Entity relative = relatives[it_rel];
              if (!mesh.is_valid(relative)) continue;
              const stk::mesh::PartVector & relative_parts = mesh.bucket(relative).supersets();
              if (std::find(relative_parts.begin(), relative_parts.end(), entity_part) != relative_parts.end())
              {
                found_relative_with_part = true;
              }
            }

            if (!found_relative_with_part)
            {
              success = false;
              krinolog << "Extraneous induction. Part " << entity_part->name() << " is found on " << mesh.entity_key(entity) << " but not on any of its relatives: ";
              for (unsigned it_rel=0; it_rel<num_relatives; ++it_rel)
              {
                stk::mesh::Entity relative = relatives[it_rel];
                if (!mesh.is_valid(relative)) continue;
                krinolog << mesh.entity_key(relative) << " ";
              }
              krinolog << stk::diag::dendl;
            }
          }
        }
      }
    }
  }

  return success;
}

//--------------------------------------------------------------------------------

bool
check_shared_entity_nodes(const stk::mesh::BulkData & mesh, stk::mesh::EntityKey remote_entity_key, std::vector<stk::mesh::EntityId> & remote_entity_node_ids)
{
  stk::mesh::Entity entity = mesh.get_entity(remote_entity_key);
  if (!mesh.is_valid(entity))
  {
    if (!mesh.is_automatic_aura_on())
      return true; // This is definitely an error if aura is enabled, but it's not so return true and hope for the best
    krinolog << "Shared entity error, local entity does not exist, remote entity: " << remote_entity_key << stk::diag::dendl;
    return false;
  }

  std::vector<stk::mesh::Entity> entity_nodes(mesh.begin_nodes(entity), mesh.end_nodes(entity));
  if (entity_nodes.size() != remote_entity_node_ids.size())
  {
    krinolog << "Shared entity error, number_of nodes don't match, number of remote nodes = " << remote_entity_node_ids.size() << stk::diag::dendl;
    krinolog << "Local entity: " << debug_entity(mesh, entity) << stk::diag::dendl;
    return false;
  }

  bool nodes_match = true;
  for (size_t node_index=0;node_index<entity_nodes.size();++node_index)
  {
    stk::mesh::Entity remote_entity_node = mesh.get_entity(stk::topology::NODE_RANK, remote_entity_node_ids[node_index]);
    if (remote_entity_node != entity_nodes[node_index]) nodes_match = false;
  }
  if (!nodes_match)
  {
    krinolog << "Shared entity error, node mismatch: " << stk::diag::dendl;
    krinolog << "Remote entity nodes: ";
    for (size_t node_index=0;node_index<entity_nodes.size();++node_index)
    {
      krinolog << remote_entity_node_ids[node_index] << " ";
    }
    krinolog << stk::diag::dendl;
    krinolog << "Local entity: " << debug_entity(mesh, entity) << stk::diag::dendl;
    return false;
  }

  return true;
}

bool
check_shared_entity_nodes(const stk::mesh::BulkData & mesh, std::vector<stk::mesh::Entity> & entities)
{
  bool success = true;

  std::vector<int> sharing_procs;
  stk::CommSparse comm_spec(mesh.parallel());

  for (int phase=0;phase<2;++phase)
  {
    for (std::vector<stk::mesh::Entity>::iterator it_entity = entities.begin(); it_entity != entities.end(); ++it_entity)
    {
      stk::mesh::Entity entity = *it_entity;
      std::vector<stk::mesh::Entity> entity_nodes(mesh.begin_nodes(entity), mesh.end_nodes(entity));
      stk::mesh::EntityKey entity_key = mesh.entity_key(entity);
      STK_ThrowRequire(mesh.bucket(entity).shared());

      mesh.shared_procs_intersection(entity_nodes, sharing_procs);
      for (size_t proc_index=0;proc_index<sharing_procs.size();++proc_index)
      {
        const int other_proc = sharing_procs[proc_index];
        if (other_proc != mesh.parallel_rank())
        {
          comm_spec.send_buffer(other_proc).pack(entity_key);
          const size_t num_nodes = entity_nodes.size();
          comm_spec.send_buffer(other_proc).pack(num_nodes);
          for (size_t node_index=0; node_index<entity_nodes.size(); ++node_index )
          {
            comm_spec.send_buffer(other_proc).pack(mesh.identifier(entity_nodes[node_index]));
          }
        }
      }
    }

    if ( phase == 0 )
    {
      comm_spec.allocate_buffers();
    }
    else
    {
      comm_spec.communicate();
    }
  }

  for(int i = 0; i < mesh.parallel_size(); ++i)
  {
    if(i != mesh.parallel_rank())
    {
      while(comm_spec.recv_buffer(i).remaining())
      {
        stk::mesh::EntityKey entity_key;
        comm_spec.recv_buffer(i).unpack(entity_key);
        size_t num_nodes;
        comm_spec.recv_buffer(i).unpack(num_nodes);
        std::vector<stk::mesh::EntityId> entity_node_ids(num_nodes);
        for (size_t node_index=0; node_index<num_nodes; ++node_index )
        {
          comm_spec.recv_buffer(i).unpack(entity_node_ids[node_index]);
        }

        if (!check_shared_entity_nodes(mesh, entity_key, entity_node_ids)) success = false;
      }
    }
  }
  return success;
}


bool
check_shared_entity_nodes(const stk::mesh::BulkData & mesh)
{
  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  std::vector<int> sharing_procs;
  stk::CommSparse comm_spec(mesh.parallel());

  bool success = true;
  stk::mesh::Selector shared_selector = meta.globally_shared_part();
  std::vector<stk::mesh::Entity> entities;

  for (stk::mesh::EntityRank entity_rank = stk::topology::EDGE_RANK; entity_rank < stk::topology::ELEMENT_RANK; ++entity_rank)
  {
    stk::mesh::get_selected_entities( shared_selector, mesh.buckets( entity_rank ), entities );

    if (!check_shared_entity_nodes(mesh, entities)) success = false;
  }
  return success;
}

//--------------------------------------------------------------------------------

bool check_face_and_edge_relations(
    const stk::mesh::BulkData & mesh, const bool doRequireThatEdgesAreFullyConnectedIn3d)
{
  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();

  bool success = true;
  stk::mesh::Selector not_ghost_selector = meta.locally_owned_part() | meta.globally_shared_part();

  for (stk::mesh::EntityRank entity_rank = stk::topology::EDGE_RANK; entity_rank <= stk::topology::FACE_RANK; ++entity_rank)
  {
    const bool doRequireFullyConnected = doRequireThatEdgesAreFullyConnectedIn3d ||
        entity_rank != stk::topology::EDGE_RANK || meta.side_rank() == stk::topology::EDGE_RANK;
    const stk::mesh::BucketVector & buckets = mesh.get_buckets( entity_rank, not_ghost_selector );

    stk::mesh::BucketVector::const_iterator ib = buckets.begin();
    stk::mesh::BucketVector::const_iterator ib_end = buckets.end();

    for ( ; ib != ib_end; ++ib )
    {
      const stk::mesh::Bucket & b = **ib;
      const size_t length = b.size();
      for (size_t it_entity = 0; it_entity < length; ++it_entity)
      {
        stk::mesh::Entity entity = b[it_entity];
        stk::topology entity_topology = mesh.bucket(entity).topology();
        std::vector<stk::mesh::Entity> entity_nodes(mesh.begin_nodes(entity), mesh.end_nodes(entity));
        std::vector<stk::mesh::Entity> entity_elems;
        stk::mesh::get_entities_through_relations(mesh, entity_nodes, stk::topology::ELEMENT_RANK, entity_elems);

        if (entity_elems.empty() || (!doRequireFullyConnected && mesh.num_elements(entity) == 0))
        {
          krinolog << "Relation error, entity not attached to any elements: " << stk::diag::dendl;
          krinolog << "Entity: " << debug_entity_1line(mesh, entity) << stk::diag::dendl;
          success = false;
        }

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
          stk::topology elem_topology = mesh.bucket(elem).topology();
          const bool is_coincident_shell = (elem_topology.is_shell() && elem_topology.num_nodes() == entity_topology.num_nodes());
          bool should_be_attached = true;
          if (have_coincident_shell && !is_coincident_shell)
          {
            // Volume elements should only be attached to inward pointing faces when the surface has a shell.
            std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation> relationship = determine_ordinal_and_permutation(mesh, elem, entity);
            const bool elem_polarity = entity_topology.is_positive_polarity(relationship.second);
            const bool shell_polarity = entity_topology.is_positive_polarity(shell_relationship.second);
            should_be_attached = elem_polarity != shell_polarity;
          }

          const unsigned num_elem_entities = mesh.num_connectivity(elem, entity_rank);
          const stk::mesh::Entity* elem_entities = mesh.begin(elem, entity_rank);
          const stk::mesh::ConnectivityOrdinal * elem_ordinals = mesh.begin_ordinals(elem, entity_rank);
          const stk::mesh::Permutation * elem_permutations = mesh.begin_permutations(elem, entity_rank);
          bool already_attached = false;
          for (unsigned it_s=0; it_s<num_elem_entities; ++it_s)
          {
            if (elem_entities[it_s] == entity)
            {
              if (!should_be_attached)
              {
                krinolog << "Relation error, entity is attached to element, but should not be (due to coincident shell on side): " << stk::diag::dendl;
                krinolog << "Entity: " << debug_entity_1line(mesh, entity) << stk::diag::dendl;
                krinolog << "Element: " << debug_entity_1line(mesh, elem) << stk::diag::dendl;
                success = false;
              }
              if (already_attached)
              {
                krinolog << "Relation error, entity attached to element more than once: " << stk::diag::dendl;
                krinolog << "Entity: " << debug_entity_1line(mesh, entity) << stk::diag::dendl;
                krinolog << "Element: " << debug_entity_1line(mesh, elem) << stk::diag::dendl;
                success = false;
              }
              else
              {
                already_attached = true;
                std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation> relationship =
                    is_coincident_shell ?
                    shell_relationship :
                    determine_ordinal_and_permutation(mesh, elem, entity);
                if (relationship.first != elem_ordinals[it_s])
                {
                  krinolog << "Relation error, ordinal is incorrect: " << relationship.first << "!=" << elem_ordinals[it_s] << stk::diag::dendl;
                  krinolog << "Entity: " << debug_entity_1line(mesh, entity) << stk::diag::dendl;
                  krinolog << "Element: " << debug_entity_1line(mesh, elem) << stk::diag::dendl;
                  success = false;
                }
                if (relationship.second != elem_permutations[it_s])
                {
                  krinolog << "Relation error, permutation is incorrect: " << relationship.second << "!=" << elem_permutations[it_s] << stk::diag::dendl;
                  krinolog << "Entity: " << debug_entity_1line(mesh, entity) << stk::diag::dendl;
                  krinolog << "Element: " << debug_entity_1line(mesh, elem) << stk::diag::dendl;
                  success = false;
                }
              }
            }
          }
          if (!already_attached && should_be_attached && doRequireFullyConnected)
          {

            krinolog << "Relation error, entity is not attached to element: " << stk::diag::dendl;
            krinolog << "Entity: " << debug_entity_1line(mesh, entity) << stk::diag::dendl;
            krinolog << "Element: " << debug_entity_1line(mesh, elem) << stk::diag::dendl;
            std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation> relationship = determine_ordinal_and_permutation(mesh, elem, entity);
            for (unsigned it_s=0; it_s<num_elem_entities; ++it_s)
            {
              if (elem_ordinals[it_s] == relationship.first)
              {
                krinolog << "Another side is already attached to this element with ordinal " << relationship.first << ": " << debug_entity_1line(mesh, elem_entities[it_s]) << stk::diag::dendl;
              }
            }
            success = false;
          }
        }
      }
    }
  }
  return success;
}

bool connectivity_of_side_with_nodes_is_good(const stk::mesh::BulkData & mesh,
    const stk::mesh::Part & active_part,
    const std::vector<stk::mesh::Entity> & sideNodes,
    std::vector<stk::mesh::Entity> & sideEntities,
    std::vector<stk::mesh::Entity> & activeSideElements)
{
  stk::mesh::get_entities_through_relations(mesh, sideNodes, stk::topology::ELEMENT_RANK, sideEntities); // empty for a side whose nodes no element has

  activeSideElements.clear();
  for (auto && sideElement : sideEntities)
    if (mesh.bucket(sideElement).member(active_part) &&
        mesh.num_nodes(sideElement) > sideNodes.size()) // Don't consider shells with same number of nodes as side, but do consider shell "edge sides"
      activeSideElements.push_back(sideElement);

  if (activeSideElements.size() != 2)
  {
    const auto sideRank = mesh.mesh_meta_data().side_rank();
    krinolog << stk::diag::dendl;
    krinolog << "Found mismatched internal side with " << activeSideElements.size()
        << " elements, from analysis of side with nodes ";
    for (auto && side_node : sideNodes) krinolog << mesh.identifier(side_node) << " ";
    krinolog << stk::diag::dendl;

    const bool doFilterEntitiesThatDontHaveNumSideNodes = true; // In case element is a shell with an "edge side"
    fill_sides_using_side_nodes(mesh, mesh.mesh_meta_data().side_rank(), sideNodes, doFilterEntitiesThatDontHaveNumSideNodes, sideEntities);
    if (!sideEntities.empty())
    {
      krinolog << "  Sides using side nodes: " << stk::diag::dendl;
      for (auto && side : sideEntities)
        krinolog << "    " << debug_entity_1line(mesh, side) << stk::diag::dendl;
    }

    krinolog << "  Elements using side nodes: " << stk::diag::dendl;
    for (auto && sideElement : activeSideElements)
    {
      krinolog << "    elem: " << debug_entity_1line(mesh, sideElement) << stk::diag::dendl;
      for (auto && elemSide : StkMeshEntities{mesh.begin(sideElement, sideRank), mesh.end(sideElement, sideRank)})
        krinolog << "      elem side: " << debug_entity_1line(mesh, elemSide) << stk::diag::dendl;
      for (auto && elemNode : StkMeshEntities{mesh.begin_nodes(sideElement), mesh.end_nodes(sideElement)})
        krinolog << "      elem node: " << debug_entity_1line(mesh, elemNode) << stk::diag::dendl;
    }

    if (activeSideElements.size() != 2)
    return false;
  }
  return true;
}

static bool is_shell_edge_side_topology(const stk::topology sideTopology)
{
  return sideTopology == stk::topology::SHELL_SIDE_BEAM_2 || sideTopology == stk::topology::SHELL_SIDE_BEAM_3;
}

static bool is_edge_side_of_shell(const stk::topology elementTopology, const unsigned sideOrdinal)
{
  // Any side of a shell other than its 2 coincident faces: SHELL_SIDE_BEAM_* sides of *_ALL_FACE_SIDES shells
  // and the edge-rank sides of the others.
  return elementTopology.is_shell() && elementTopology.side_topology(sideOrdinal).num_nodes() < elementTopology.num_nodes();
}

// Without aura: whether every side of an active, locally owned volume element that is not on the exterior boundary is a
// side of exactly two of them, counted at a rendezvous processor by the side's sorted node ids.
static bool do_all_interior_element_sides_have_two_active_elements_without_aura(const stk::mesh::BulkData & mesh,
    const stk::mesh::Part & exterior_boundary_part,
    const stk::mesh::Part & active_part)
{
  using SideKey = std::vector<stk::mesh::EntityId>;
  std::vector<std::pair<SideKey, stk::mesh::EntityId>> sideKeysAndElements;
  std::vector<stk::mesh::Entity> sideNodes;
  for (auto && bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, active_part & mesh.mesh_meta_data().locally_owned_part()))
  {
    const stk::topology elementTopology = bucket->topology();
    if (elementTopology.is_shell()) continue; // As for the check with aura, shells are not volume elements.
    for (auto && element : *bucket)
    {
      for (unsigned iside = 0; iside < elementTopology.num_sides(); ++iside)
      {
        const stk::mesh::Entity side = stk::mesh::get_side_entity_for_elem_side_pair(mesh, element, iside);
        if (mesh.is_valid(side) &&
            (mesh.bucket(side).member(exterior_boundary_part) || mesh.bucket(side).topology().is_shell()))
          continue;
        fill_side_nodes(mesh, elementTopology, mesh.begin_nodes(element), iside, sideNodes);
        SideKey key;
        for (auto && node : sideNodes)
          key.push_back(mesh.identifier(node));
        std::sort(key.begin(), key.end());
        sideKeysAndElements.emplace_back(std::move(key), mesh.identifier(element));
      }
    }
  }

  const int numProcs = mesh.parallel_size();
  const auto elementsOfSides = gather_at_rendezvous(mesh.parallel(), sideKeysAndElements,
      [numProcs](const SideKey & key) { return int(key.front() % numProcs); });

  bool found_mismatched_side = false;
  for (auto && [key, elements] : elementsOfSides)
  {
    if (elements.size() != 2)
    {
      found_mismatched_side = true;
      krinolog << "Found mismatched internal side with " << elements.size() << " elements (counted without aura), side nodes ";
      for (auto id : key) krinolog << id << " ";
      krinolog << ", elements ";
      for (auto && element : elements) krinolog << element.record << " ";
      krinolog << stk::diag::dendl;
    }
  }

  return !stk::is_true_on_any_proc(mesh.parallel(), found_mismatched_side);
}

bool
check_element_side_connectivity(const stk::mesh::BulkData & mesh, const stk::mesh::Part & exterior_boundary_part, const stk::mesh::Part & active_part)
{
  // This method exploits aura to make sure that there are exactly two active volume elements that support every side
  // that is not on the exterior boundary.  Without aura, in parallel, the elements of each side are counted at a
  // rendezvous processor instead.
  if (!mesh.is_automatic_aura_on() && mesh.parallel_size() > 1)
    return do_all_interior_element_sides_have_two_active_elements_without_aura(mesh, exterior_boundary_part, active_part);

  bool found_mismatched_side = false;

  std::vector<stk::mesh::Entity> elementNodes;
  std::vector<stk::mesh::Entity> sideNodes;
  std::vector<stk::mesh::Entity> sideEntities;
  std::vector<stk::mesh::Entity> activeSideElements;

  const stk::mesh::BucketVector & elemBuckets = mesh.get_buckets( stk::topology::ELEMENT_RANK, active_part & mesh.mesh_meta_data().locally_owned_part() );
  const bool useWorkroundForMissingExteriorBoundaryPartOnShellSides = true;

  for ( auto && bucket : elemBuckets )
  {
    stk::topology elementTopology = bucket->topology();
    const unsigned num_sides = elementTopology.num_sides();

    for ( auto && element : *bucket )
    {
      elementNodes.assign(mesh.begin_nodes(element), mesh.end_nodes(element));
      for (unsigned iside=0; iside<num_sides; ++iside)
      {
        // The "edge sides" of a shell are not volume element sides. Depending on the shell surface, they
        // legitimately have 1 (open rim), 2, or more shells, plus any volume elements sharing the nodes.
        if (is_edge_side_of_shell(elementTopology, iside))
          continue;

        stk::mesh::Entity existing_element_side = stk::mesh::get_side_entity_for_elem_side_pair(mesh, element, iside);
        if ((mesh.is_valid(existing_element_side) && mesh.bucket(existing_element_side).member(exterior_boundary_part)) ||
            (useWorkroundForMissingExteriorBoundaryPartOnShellSides && mesh.is_valid(existing_element_side) && mesh.bucket(existing_element_side).topology().is_shell()))
        {
          continue;
        }

        fill_side_nodes(mesh, elementTopology, elementNodes.data(), iside, sideNodes);

        if (!connectivity_of_side_with_nodes_is_good(mesh, active_part, sideNodes, sideEntities, activeSideElements))
          found_mismatched_side = true;
      }
    }
  }

  const stk::mesh::BucketVector & sideBuckets = mesh.get_buckets( mesh.mesh_meta_data().side_rank(), active_part & mesh.mesh_meta_data().locally_owned_part() & !exterior_boundary_part );

  for ( auto && bucket : sideBuckets )
  {
    for ( auto && side : *bucket )
    {
      if (useWorkroundForMissingExteriorBoundaryPartOnShellSides && mesh.bucket(side).topology().is_shell())
        continue;
      if (is_shell_edge_side_topology(mesh.bucket(side).topology()))
        continue;
      sideNodes.assign(mesh.begin_nodes(side), mesh.end_nodes(side));
      if (!connectivity_of_side_with_nodes_is_good(mesh, active_part, sideNodes, sideEntities, activeSideElements))
        found_mismatched_side = true;
    }
  }

  const int local_found_mismatched_side = found_mismatched_side;
  int global_found_mismatched_side = false;
  stk::all_reduce_max(mesh.parallel(), &local_found_mismatched_side, &global_found_mismatched_side, 1);
  return !global_found_mismatched_side;
}

bool
check_coincident_elements(const stk::mesh::BulkData & mesh, const stk::mesh::Part & active_part)
{
  // For this method to successfully detect issues, coincident elements must already exist on the same processor.

  std::vector< stk::mesh::Entity> elements;
  std::vector< stk::mesh::Entity> coincident_elements;
  std::vector< stk::mesh::Entity> element_nodes;

  ParallelErrorMessage err(mesh.parallel());

  stk::mesh::get_entities( mesh, stk::topology::ELEMENT_RANK, elements );
  for (auto && element : elements)
  {
    element_nodes.assign(mesh.begin_nodes(element), mesh.end_nodes(element));
    stk::mesh::get_entities_through_relations(mesh, element_nodes, stk::topology::ELEMENT_RANK, coincident_elements);
    STK_ThrowRequire(!coincident_elements.empty());
    stk::topology element_topology = mesh.bucket(element).topology();

    bool coincident_element_error = false;
    for (auto && coincident : coincident_elements)
    {
      if (coincident == element || element_topology != mesh.bucket(coincident).topology()) continue;
      if (!element_topology.is_shell())
      {
        err << "Non-shell elements " << mesh.entity_key(element) << " and "
            << mesh.entity_key(coincident) << " are fully coincident (overlapping).\n";
        coincident_element_error = true;
      }
      else
      {
        stk::EquivalentPermutation result = element_topology.is_equivalent(mesh.begin_nodes(coincident), element_nodes.data());
        if (!result.is_equivalent)
        {
          err << "Elements " << mesh.entity_key(element) << " and " << mesh.entity_key(coincident)
              << " are shell elements with the same nodes in orders that are not permutations of each other.\n";
          coincident_element_error = true;
        }
        else if (result.permutation_number != stk::mesh::DEFAULT_PERMUTATION)
        {
          err << "Elements " << mesh.entity_key(element) << " and " << mesh.entity_key(coincident)
              << " are fully coincident shell elements but have different node order.\n";
          coincident_element_error = true;
        }
      }
    }

    // Detect partially coincident, non-shell elements that are both active
    if (!coincident_element_error && mesh.bucket(element).member(active_part) && !element_topology.is_shell() && element_topology.base() != stk::topology::BEAM_2)
    {
      get_partially_and_fully_coincident_elements(mesh, element, coincident_elements);

      for (auto && coincident : coincident_elements)
      {
        if (mesh.bucket(coincident).member(active_part) && !mesh.bucket(coincident).topology().is_shell() &&
            mesh.bucket(coincident).topology().base() != stk::topology::BEAM_2)
        {
          err << "Non-shell elements " << mesh.entity_key(element) << " with topology "
              << element_topology.name() << " and " << mesh.entity_key(coincident)
              << " with topology " << mesh.bucket(coincident).topology().name()
              << " are partially coincident (overlapping) and active.\n";
          coincident_element_error = true;
        }
      }
    }
  }
  auto err_msg = err.gather_message();
  krinolog << err_msg.second;
  return !err_msg.first;
}

static int does_face_or_edge_have_an_element_with_the_same_owning_proc(const stk::mesh::BulkData & mesh, const stk::mesh::Entity faceOrEdge)
{
  int entityOwner = mesh.parallel_owner_rank(faceOrEdge);
  for (auto elem : StkMeshEntities{mesh.begin_elements(faceOrEdge), mesh.end_elements(faceOrEdge)})
    if (mesh.parallel_owner_rank(elem) == entityOwner)
      return true;
  return false;
}

bool
check_face_and_edge_ownership(const stk::mesh::BulkData & mesh)
{
  stk::mesh::Selector locallyOwnedSelector(mesh.mesh_meta_data().locally_owned_part());

  bool error = false;
  for (auto && edgeOrFaceRank : {stk::topology::EDGE_RANK, stk::topology::FACE_RANK})
  {
    for (auto && bucket : mesh.get_buckets( edgeOrFaceRank, locallyOwnedSelector ))
    {
      for ( auto && faceOrEdge : *bucket )
      {
        if (!does_face_or_edge_have_an_element_with_the_same_owning_proc(mesh, faceOrEdge))
        {
          error = true;
          krinolog << "Error: " << mesh.entity_key(faceOrEdge)
            << " is owned on processor " << mesh.parallel_owner_rank(faceOrEdge)
            << " but does not have any elements that are owned on this processor.\n";
          krinolog << debug_entity_1line(mesh, faceOrEdge) << "\n";
          for (auto elem : StkMeshEntities{mesh.begin_elements(faceOrEdge), mesh.end_elements(faceOrEdge)})
            krinolog << "  " << debug_entity_1line(mesh, elem) << "\n";
        }
      }
    }
  }
  return !(stk::is_true_on_any_proc(mesh.parallel(), error));
}

} // namespace krino
