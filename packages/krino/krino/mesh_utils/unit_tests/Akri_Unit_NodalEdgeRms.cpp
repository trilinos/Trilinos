// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <cmath>

#include <gtest/gtest.h>
#include <stk_mesh/base/Field.hpp>
#include <stk_mesh/base/MetaData.hpp>

#include <Akri_FieldRef.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_NodalEdgeRms.hpp>
#include <Akri_StkMeshFixture.hpp>

namespace krino {

namespace {

// FourRightTets, the four tets around the z axis with the apex (0,0,1), spread over the processors.  Node 0 (the origin)
// has five edges of length 1; nodes 1-4 one of length 1 and three of sqrt(2); node 5 (the apex) one of length 1 and four
// of sqrt(2).
class FourRightTetsEdgeRms : public StkMeshTetFixture
{
protected:
  void build(const bool withAura)
  {
    set_valid_proc_sizes_for_test({1, 2, 4});
    if (!is_valid_proc_size_for_test()) return;
    stk::mesh::MetaData & meta = mMesh.mesh_meta_data();
    stk::mesh::FieldBase & field = meta.declare_field<double>(stk::topology::NODE_RANK, "edge_rms", 1);
    stk::mesh::put_field_on_mesh(field, meta.universal_part(), 1, nullptr);
    mySizeField = FieldRef(field);
    if (!withAura) mMesh.set_automatic_aura_option(stk::mesh::BulkData::NO_AUTO_AURA);
    build_mesh_from_spec(meshSpec, {{2, {0, 0, 1, 1}}, {4, {0, 1, 2, 3}}});
  }

  void expect_edge_rms_at_every_node_present()
  {
    if (!is_valid_proc_size_for_test()) return;
    compute_nodal_edge_rms(mMesh, mMesh.mesh_meta_data().universal_part(),
        FieldRef(*mMesh.mesh_meta_data().coordinate_field()), mySizeField);
    const double expected[6] = {1., std::sqrt(7. / 4.), std::sqrt(7. / 4.), std::sqrt(7. / 4.), std::sqrt(7. / 4.),
        std::sqrt(9. / 5.)};
    for (unsigned i = 0; i < 6; ++i)
    {
      if (is_node_present_on_proc(i))
      {
        EXPECT_DOUBLE_EQ(expected[i], *field_data<double>(mySizeField, get_assigned_node_for_index(i))) << "node " << i;
      }
    }
  }

  FourRightTets meshSpec;
  FieldRef mySizeField;
};

}

TEST_F(FourRightTetsEdgeRms, withAura_eachEdgeCountedOnce)
{
  build(true);
  expect_edge_rms_at_every_node_present();
}

TEST_F(FourRightTetsEdgeRms, withoutAura_eachEdgeCountedOnce)
{
  build(false);
  expect_edge_rms_at_every_node_present();
}

}
