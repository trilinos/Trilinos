// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <memory>
#include <stk_mesh/base/MeshBuilder.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_mesh/base/Relation.hpp>

#include <Akri_MeshChecks.hpp>
#include <Akri_MeshModification.hpp>
#include <Akri_Unit_MeshHelpers.hpp>

namespace krino {

// A shell quad's sides 0 and 1 are its faces and sides 2-5 are its edges 0-3, which stk stores at the
// edge (ranked side) ordinals 0-3.
class ShellQuadSides : public ::testing::Test
{
protected:
  void SetUp() override
  {
    meshPtr = stk::mesh::MeshBuilder(MPI_COMM_WORLD).set_spatial_dimension(3).create();
    stk::mesh::MetaData & meta = mesh().mesh_meta_data();
    stk::mesh::Part & block_1 = meta.declare_part_with_topology("block_1", stk::topology::SHELL_QUAD_4);
    edgePart = &meta.declare_part_with_topology("edges", stk::topology::LINE_2);
    meta.commit();

    std::vector<stk::mesh::PartVector> elemParts{{&block_1}};
    build_mesh(mesh(), {{1, 2, 3, 4}}, {0}, elemParts);
    shell = mesh().get_entity(stk::topology::ELEMENT_RANK, 1);
  }
  stk::mesh::BulkData & mesh() { return *meshPtr; }

  std::unique_ptr<stk::mesh::BulkData> meshPtr;
  stk::mesh::Part * edgePart = nullptr;
  stk::mesh::Entity shell;
};

TEST_F(ShellQuadSides, batchCreateEdgeSides_eachEdgeSideCreatedAtItsEdgeOrdinal)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) != 1) return;

  batch_create_sides(mesh(), {SideDescription(shell, 4, {edgePart})});
  batch_create_sides(mesh(), {SideDescription(shell, 2, {edgePart})});

  const stk::mesh::Entity side2 = stk::mesh::get_side_entity_for_elem_side_pair(mesh(), shell, 2);
  const stk::mesh::Entity side4 = stk::mesh::get_side_entity_for_elem_side_pair(mesh(), shell, 4);
  ASSERT_TRUE(mesh().is_valid(side2));
  ASSERT_TRUE(mesh().is_valid(side4));
  EXPECT_NE(side2, side4);
  EXPECT_EQ(2u, mesh().num_edges(shell));
  EXPECT_TRUE(check_face_and_edge_relations(mesh()));
}

TEST_F(ShellQuadSides, attachEdgeToElements_attachedAtItsEdgeOrdinal)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) != 1) return;

  mesh().modification_begin();
  const stk::mesh::Entity edge = mesh().declare_entity(stk::topology::EDGE_RANK, 1, stk::mesh::PartVector{edgePart});
  mesh().declare_relation(edge, mesh().get_entity(stk::topology::NODE_RANK, 2), 0);
  mesh().declare_relation(edge, mesh().get_entity(stk::topology::NODE_RANK, 3), 1);
  attach_entity_to_elements(mesh(), edge);
  mesh().modification_end();

  EXPECT_EQ(edge, stk::mesh::find_by_ordinal(shell, stk::topology::EDGE_RANK, 1, mesh()));
  EXPECT_EQ(edge, stk::mesh::get_side_entity_for_elem_side_pair(mesh(), shell, 3));
  EXPECT_TRUE(check_face_and_edge_relations(mesh()));
}

}
