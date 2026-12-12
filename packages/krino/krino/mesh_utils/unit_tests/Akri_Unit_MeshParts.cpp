// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <algorithm>
#include <vector>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/CreateEdges.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/SkinBoundary.hpp>

#include <Akri_AuxMetaData.hpp>
#include <Akri_MeshParts.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_StkMeshFixture.hpp>

namespace krino {

// TwoRightTets, tet 0 on processor 0 and tet 1 on processor 1 (or both on 1 processor), sharing the
// face of nodes 0, 2, 4, with all their faces and edges.  Only tet 0 is active at first.
class ActivateEntitiesTouchingActiveElements : public StkMeshTetFixture
{
protected:
  ActivateEntitiesTouchingActiveElements(const stk::mesh::BulkData::AutomaticAuraOption auraOption, const std::vector<int> & procSizes)
  {
    set_valid_proc_sizes_for_test(procSizes);
    mMesh.set_automatic_aura_option(auraOption);
    build_mesh_from_spec(meshSpec, {{2, {0, 1}}});
    if (is_valid_proc_size_for_test())
    {
      stk::mesh::create_all_sides(mMesh, mMesh.mesh_meta_data().universal_part());
      stk::mesh::create_edges(mMesh);
      make_only_element_active(0);
    }
  }

  stk::mesh::Part & active_part() { return get_aux_meta().active_part(); }

  void activate(const stk::mesh::EntityRank rank)
  {
    activate_selected_entities_touching_active_elements(mMesh, rank, mMesh.mesh_meta_data().universal_part(), active_part());
  }

  void make_only_element_active(const unsigned activeElemIndex)
  {
    mMesh.modification_begin();
    for (unsigned elemIndex : {0u, 1u})
    {
      if (is_owned_element(elemIndex))
      {
        const stk::mesh::Entity elem = get_assigned_element_for_index(elemIndex);
        if (elemIndex == activeElemIndex)
          mMesh.change_entity_parts(elem, stk::mesh::PartVector{&active_part()}, stk::mesh::PartVector{});
        else
          mMesh.change_entity_parts(elem, stk::mesh::PartVector{}, stk::mesh::PartVector{&active_part()});
      }
    }
    mMesh.modification_end();
  }

  // Whether each entity of the rank on this processor (owned, shared or ghosted) is active exactly
  // when all its nodes are nodes of the given tet.
  void expect_active_exactly_if_entity_of_element(const stk::mesh::EntityRank rank, const unsigned elemIndex)
  {
    std::vector<stk::mesh::EntityId> elemNodeIds;
    for (unsigned nodeIndex : meshSpec.allElementConn[elemIndex])
      elemNodeIds.push_back(get_assigned_node_global_ids()[nodeIndex]);
    auto is_node_of_element = [&](const stk::mesh::Entity node)
    { return std::find(elemNodeIds.begin(), elemNodeIds.end(), mMesh.identifier(node)) != elemNodeIds.end(); };

    std::vector<stk::mesh::Entity> entities;
    stk::mesh::get_entities(mMesh, rank, entities);
    for (auto entity : entities)
    {
      bool isOfElement = true;
      if (rank == stk::topology::NODE_RANK)
        isOfElement = is_node_of_element(entity);
      else
        for (auto node : StkMeshEntities{mMesh.begin_nodes(entity), mMesh.end_nodes(entity)})
          if (!is_node_of_element(node))
            isOfElement = false;
      EXPECT_EQ(isOfElement, mMesh.bucket(entity).member(active_part())) << mMesh.entity_key(entity);
    }
  }

  TwoRightTets meshSpec;
};

class ActivateEntitiesTouchingActiveElementsWithAura : public ActivateEntitiesTouchingActiveElements
{
protected:
  ActivateEntitiesTouchingActiveElementsWithAura() : ActivateEntitiesTouchingActiveElements(stk::mesh::BulkData::AUTO_AURA, {1, 2}) {}
};

class ActivateEntitiesTouchingActiveElementsWithoutAura : public ActivateEntitiesTouchingActiveElements
{
protected:
  ActivateEntitiesTouchingActiveElementsWithoutAura() : ActivateEntitiesTouchingActiveElements(stk::mesh::BulkData::NO_AUTO_AURA, {2}) {}
};

TEST_F(ActivateEntitiesTouchingActiveElementsWithAura, facesEdgesAndNodesActiveExactlyWhenTheyTouchAnActiveElement)
{
  if (!is_valid_proc_size_for_test()) return;

  const std::vector<stk::mesh::EntityRank> ranks{stk::topology::FACE_RANK, stk::topology::EDGE_RANK, stk::topology::NODE_RANK};
  for (auto rank : ranks)
    activate(rank);
  for (auto rank : ranks)
    expect_active_exactly_if_entity_of_element(rank, 0);

  // Then the other tet is the active one, so the faces, edges and nodes only of tet 0 become inactive.
  make_only_element_active(1);
  for (auto rank : ranks)
    activate(rank);
  for (auto rank : ranks)
    expect_active_exactly_if_entity_of_element(rank, 1);
}

TEST_F(ActivateEntitiesTouchingActiveElementsWithoutAura, otherProcessorCannotTell_throwsOnAllProcessors)
{
  // Without aura, processor 1 cannot see that the shared face touches the active tet 0.
  if (!is_valid_proc_size_for_test()) return;

  EXPECT_ANY_THROW(activate(stk::topology::FACE_RANK));
}

}
