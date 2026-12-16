// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <vector>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>

#include <Akri_ElementMeasures.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_StkMeshFixture.hpp>

namespace krino {

// TwoRightTets, tet 0 on processor 0 and tet 1 on processor 1 (or both on 1 processor); each has volume 1/6.
class TwoTetElementMeasures : public StkMeshTetFixture
{
protected:
  TwoTetElementMeasures()
  {
    set_valid_proc_sizes_for_test({1, 2});
    build_mesh_from_spec(meshSpec, {{2, {0, 1}}});
  }
  TwoRightTets meshSpec;
};

TEST_F(TwoTetElementMeasures, computeElementVolumeRange_tets_volumeOfBoth)
{
  if (!is_valid_proc_size_for_test()) return;

  double minVolume = 0.;
  double maxVolume = 0.;
  compute_element_volume_range(mMesh, minVolume, maxVolume);
  EXPECT_DOUBLE_EQ(1./6., minVolume);
  EXPECT_DOUBLE_EQ(1./6., maxVolume);
}

// RightTet on processor 0, so that processor 1 has no elements.  Its edges have lengths 1 and sqrt(2).
class RightTetOnOneProcElementMeasures : public StkMeshTetFixture
{
protected:
  RightTetOnOneProcElementMeasures()
  {
    set_valid_proc_sizes_for_test({1, 2});
    build_mesh_from_spec(meshSpec, {{2, {0}}});
  }
  RightTet meshSpec;
};

TEST_F(RightTetOnOneProcElementMeasures, computeElementQuality_processorWithoutElements_doesNotChangeTheEdgeLengths)
{
  if (!is_valid_proc_size_for_test()) return;

  double minEdgeLength = 0.;
  double maxEdgeLength = 0.;
  double minVolume = 0.;
  double maxVolume = 0.;
  compute_element_quality(mMesh, minEdgeLength, maxEdgeLength, minVolume, maxVolume);
  EXPECT_DOUBLE_EQ(1., minEdgeLength);
  EXPECT_DOUBLE_EQ(std::sqrt(2.), maxEdgeLength);
  EXPECT_DOUBLE_EQ(1./6., minVolume);
  EXPECT_DOUBLE_EQ(1./6., maxVolume);
}

// RightTri with its nodes in clockwise order, so that it is inverted.
struct InvertedRightTri
{
  static constexpr stk::topology::topology_t TOPOLOGY = stk::topology::TRIANGLE_3_2D;
  std::vector<stk::math::Vector2d> nodeLocs{{{0., 0.}, {1., 0.}, {0., 1.}}};
  std::vector<std::array<unsigned, 3>> allElementConn{{{0, 2, 1}}};
};

class InvertedTriElementMeasures : public StkMeshTriFixture
{
protected:
  InvertedTriElementMeasures()
  {
    set_valid_proc_sizes_for_test({1});
    build_mesh_from_spec(meshSpec);
  }
  InvertedRightTri meshSpec;
};

TEST_F(InvertedTriElementMeasures, volumes_negativeAsForAnInvertedTet)
{
  if (!is_valid_proc_size_for_test()) return;

  const FieldRef coordsField(mMesh.mesh_meta_data().coordinate_field());
  EXPECT_DOUBLE_EQ(-0.5, compute_element_volume(mMesh, get_assigned_element_for_index(0), coordsField));

  double minVolume = 0.;
  double maxVolume = 0.;
  compute_element_volume_range(mMesh, minVolume, maxVolume);
  EXPECT_DOUBLE_EQ(-0.5, minVolume);
  EXPECT_DOUBLE_EQ(-0.5, maxVolume);
}

TEST(ComputeTriOrTetVolume, invertedTriAndTet_negative)
{
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  const std::vector<stk::math::Vector3d> invertedTri{tri[0], tri[2], tri[1]};
  EXPECT_DOUBLE_EQ(0.5, compute_tri_or_tet_volume(tri));
  EXPECT_DOUBLE_EQ(-0.5, compute_tri_or_tet_volume(invertedTri));

  const std::vector<stk::math::Vector3d> tet{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const std::vector<stk::math::Vector3d> invertedTet{tet[0], tet[2], tet[1], tet[3]};
  EXPECT_DOUBLE_EQ(1./6., compute_tri_or_tet_volume(tet));
  EXPECT_DOUBLE_EQ(-1./6., compute_tri_or_tet_volume(invertedTet));
}

}
