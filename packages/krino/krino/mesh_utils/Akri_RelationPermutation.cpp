// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_RelationPermutation.hpp>
#include <Akri_MeshDebug.hpp>

#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_mesh/base/FindPermutation.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_topology/topology.hpp>
#include <utility>

namespace krino {

std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation>
determine_shell_side_ordinal_and_permutation(const stk::mesh::BulkData & mesh, stk::mesh::Entity shell, stk::mesh::Entity side)
{
  // The input shell may or may not be attached to side, but should be coincident with the side.
  // We will figure out what the ordinal for this shell-side relation based on the existing
  // connectivity of the side.
  const unsigned num_side_elems = mesh.num_elements(side);
  STK_ThrowRequireMsg(num_side_elems > 0, "Cannot determine shell_side_ordinal for completely disconnected side.");

  stk::mesh::EntityRank side_rank = mesh.mesh_meta_data().side_rank();
  stk::topology side_topology = mesh.bucket(side).topology();
  const stk::mesh::Entity * side_elems = mesh.begin_elements(side);
  const stk::mesh::ConnectivityOrdinal * side_elem_ordinals = mesh.begin_element_ordinals(side);
  const stk::mesh::Permutation * side_elem_permutations = mesh.begin_element_permutations(side);

  std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation> result(stk::mesh::INVALID_CONNECTIVITY_ORDINAL, stk::mesh::INVALID_PERMUTATION);
  for (unsigned it = 0; it<num_side_elems; ++it)
  {
    stk::mesh::Entity elem = side_elems[it];
    if (mesh.bucket(elem).topology().is_shell())
    {
      const auto shell_relationship = std::make_pair(side_elem_ordinals[it],side_elem_permutations[it]);
      STK_ThrowRequireMsg(0==it || shell_relationship == result, "Side is inconsistently attached to a shell.");
      result = shell_relationship;
    }
    else
    {
      const stk::mesh::ConnectivityOrdinal ordinal = side_elem_ordinals[it];
      stk::EquivalentPermutation equiv = stk::mesh::sub_rank_equivalent(mesh, elem, ordinal, side_rank, mesh.begin_nodes(shell));
      STK_ThrowRequireMsg(equiv.is_equivalent, "Logic error in figuring out element-side connectivity.");
      const stk::mesh::ConnectivityOrdinal shell_side_ordinal = (side_topology.is_positive_polarity(equiv.permutation_number)) ? stk::mesh::ConnectivityOrdinal(1) : stk::mesh::ConnectivityOrdinal(0);
      const stk::mesh::Permutation shell_side_perm = determine_permutation(mesh, shell, side, shell_side_ordinal);
      const auto shell_relationship = std::make_pair(shell_side_ordinal, shell_side_perm);
      STK_ThrowRequireMsg(0==it || shell_relationship == result, "Side is inconsistently attached to a volume element.");
      result = shell_relationship;
    }
  }
  return result;
}

stk::mesh::Permutation
determine_permutation(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity relative, const stk::mesh::ConnectivityOrdinal ordinal)
{
  const stk::mesh::Permutation perm = stk::mesh::find_permutation(mesh, mesh.bucket(entity).topology(), mesh.begin_nodes(entity), mesh.bucket(relative).topology(), mesh.begin_nodes(relative), ordinal);
  STK_ThrowAssert(stk::mesh::INVALID_PERMUTATION != perm);
  return perm;
}

static bool is_coincident_side_of_shell(const stk::topology entityTopology, const stk::topology relativeTopology)
{
  // A "coincident side" of a shell is one that has all the same nodes as the shell (with possibly differing order)
  return entityTopology.is_shell() && entityTopology.num_nodes() == relativeTopology.num_nodes();
}

std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation>
determine_ordinal_and_permutation(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity relative)
{
  const stk::mesh::EntityRank relativeRank = mesh.entity_rank(relative);
  STK_ThrowAssert(mesh.entity_rank(entity) > relativeRank);
  stk::topology relativeTopology = mesh.bucket(relative).topology();
  STK_ThrowAssert(relativeTopology.num_nodes() == mesh.num_nodes(relative));

  const stk::mesh::Entity * relative_nodes = mesh.begin_nodes(relative);

  stk::topology entityTopology = mesh.bucket(entity).topology();
  const bool isCoincidentShellSide = is_coincident_side_of_shell(entityTopology, relativeTopology);

  for(size_t i = 0; i < entityTopology.num_sub_topology(relativeRank); ++i)
  {
    if (entityTopology.sub_topology(relativeRank, i) == relativeTopology)
    {
      const stk::EquivalentPermutation equiv = stk::mesh::sub_rank_equivalent(mesh, entity, stk::mesh::ConnectivityOrdinal(i), relativeRank, relative_nodes);
      const bool match = equiv.is_equivalent && (!isCoincidentShellSide || equiv.permutation_number < relativeTopology.num_positive_permutations());
      if(match)
      {
        return std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation>(static_cast<stk::mesh::ConnectivityOrdinal>(i), static_cast<stk::mesh::Permutation>(equiv.permutation_number));
      }
    }
  }
  STK_ThrowErrorMsg("Could not find connection between " << mesh.entity_key(entity) << " and " << mesh.entity_key(relative) << "\n" << debug_entity(mesh, entity) << debug_entity(mesh, relative));
  return {}; // unreachable; STK_ThrowErrorMsg does not return
}

} // namespace krino
