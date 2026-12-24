// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <memory>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_AuxMetaData.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh.hpp>
#include <Akri_CaptureTolerance.hpp>
#include <Akri_CreateInterfaceGeometry.hpp>
#include <Akri_LevelSetPolicy.hpp>
#include <Akri_Phase_Support.hpp>
#include <Akri_UnitMeshUtils.hpp>

namespace krino
{

// Whether a decomposition for one level set, cutting only, needs to be done again (CDMesh::decomposition_needs_update), at the
// capture tolerance a user would choose (relative 0.1): not when the level set changes by roundoff, nor by less than the
// tolerance, but when it moves the interface by more.  The unit square or cube is meshed with cells of size 0.25 split
// into simplices, so that every edge the planar interface x=x0 crosses spans 0.25 in x, from one plane x=0.25*k to the
// next: a crossing at x0 is at the same position along every one of them, and the tolerance is 0.025 in x.
class LevelSetDecompositionCheck
{
public:
  explicit LevelSetDecompositionCheck(const stk::topology elemTopology)
      : myBBoxMesh(elemTopology, MPI_COMM_WORLD)
  {
    stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    myLSFields = LSPerInterfacePolicy::setup_levelsets_on_all_blocks(meta, 1);

    CDFEM_Support & cdfemSupport = CDFEM_Support::get(meta);
    cdfemSupport.set_coords_field(meta.coordinate_field());
    cdfemSupport.register_cdfem_snap_displacements_field();
    cdfemSupport.register_parent_node_ids_field();
    for (auto && lsField : myLSFields)
      cdfemSupport.add_interpolation_field(lsField.isovar);
    cdfemSupport.finalize_fields();
    cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(captureFraction));
    cdfemSupport.set_cdfem_edge_degeneracy_handling(SNAP_TO_NODE);

    myBBoxMesh.set_mesh_structure_type(CUBIC_BOUNDING_BOX_MESH);
    const bool is3D = elemTopology.dimension() == 3;
    populate_bounding_box_mesh_and_activate(
        myBBoxMesh, stk::math::Vector3d::ZERO, stk::math::Vector3d(1., 1., is3D ? 1. : 0.), meshSize);
  }

  static constexpr double meshSize = 0.25;
  static constexpr double captureFraction = 0.1;
  static constexpr double captureDistance = captureFraction * meshSize;

  // Decompose for the level set x-x0, at every node, as when a simulation starts.
  void decompose_for_plane(const double x0)
  {
    set_level_set_at_nodes(myBBoxMesh.meta_data().universal_part(), x0);
    CDMesh::decompose_mesh(myBBoxMesh.bulk_data(), *create_geometry(), 0);
  }

  // Whether the decomposition needs to be done again after the level set becomes x-x0 at the active nodes (those of the
  // decomposed mesh, where an application solves for it).
  bool needs_update_for_plane(const double x0)
  {
    set_level_set_at_nodes(AuxMetaData::get(myBBoxMesh.meta_data()).active_part(), x0);
    return CDMesh::decomposition_needs_update(myBBoxMesh.bulk_data(), *create_geometry());
  }

private:
  void set_level_set_at_nodes(const stk::mesh::Selector & nodeSelector, const double x0)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
    auto coordsData = coordsField.data<double>();
    auto lsData = myLSFields[0].isovar.data<double, stk::mesh::ReadWrite>();
    for (auto && bucket : mesh.get_buckets(stk::topology::NODE_RANK, nodeSelector))
      for (auto node : *bucket)
        lsData.entity_values(node)() = coordsData.entity_values(node)(0_comp) - x0;
  }

  std::unique_ptr<InterfaceGeometry> create_geometry() const
  {
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    return create_levelset_geometry(meta.spatial_dimension(),
        AuxMetaData::get(meta).active_part(),
        CDFEM_Support::get(meta),
        Phase_Support::get(meta),
        myLSFields);
  }

  BoundingBoxMesh myBBoxMesh;
  std::vector<LS_Field> myLSFields;
};

// The interface at x=0.4 crosses the edges at 0.6 of the way along them, far from both ends.
static constexpr double interiorPlane = 0.4;
// The interface at x=0.275 crosses the edges at the capture tolerance from their ends at x=0.25.
static constexpr double planeAtCaptureThreshold = 0.25 + LevelSetDecompositionCheck::captureDistance;
static constexpr double roundoffChange = 1.e-10;

static void expect_no_update_when_unchanged(const stk::topology topology)
{
  LevelSetDecompositionCheck check(topology);
  check.decompose_for_plane(interiorPlane);
  EXPECT_FALSE(check.needs_update_for_plane(interiorPlane));
}

// At the threshold of capture: crossings just within the capture tolerance of their ends, captured by them, and
// unchanged; or just beyond it, cut, and then moved within it by roundoff, still at the child nodes.  Neither needs a
// new decomposition: the check is whether the decomposition represents the crossings within the tolerance, not whether
// it would decide the same.  (Captured crossings moved just beyond the tolerance do need one.)
static void expect_no_update_at_capture_threshold(const stk::topology topology)
{
  {
    LevelSetDecompositionCheck check(topology);
    check.decompose_for_plane(planeAtCaptureThreshold - roundoffChange);
    EXPECT_FALSE(check.needs_update_for_plane(planeAtCaptureThreshold - roundoffChange)) << "captured, unchanged";
  }
  {
    LevelSetDecompositionCheck check(topology);
    check.decompose_for_plane(planeAtCaptureThreshold + roundoffChange);
    EXPECT_FALSE(check.needs_update_for_plane(planeAtCaptureThreshold - roundoffChange)) << "cut, moved within by roundoff";
  }
}

// The interface moves by 0.8 or 1.2 times the capture tolerance, either way.
static void expect_update_only_when_interface_moves_more_than_tolerance(const stk::topology topology)
{
  for (const double direction : {-1., 1.})
  {
    for (const double fractionOfTolerance : {0.8, 1.2})
    {
      LevelSetDecompositionCheck check(topology);
      check.decompose_for_plane(interiorPlane);
      const double movedPlane = interiorPlane + direction * fractionOfTolerance * LevelSetDecompositionCheck::captureDistance;
      EXPECT_EQ(fractionOfTolerance > 1., check.needs_update_for_plane(movedPlane))
          << "moved by " << direction * fractionOfTolerance << " tolerances";
    }
  }
}

TEST(LevelSetDecompositionCheckTri3, cuttingOnly_unchanged_noUpdate)
{
  expect_no_update_when_unchanged(stk::topology::TRIANGLE_3_2D);
}

TEST(LevelSetDecompositionCheckTet4, cuttingOnly_unchanged_noUpdate)
{
  expect_no_update_when_unchanged(stk::topology::TETRAHEDRON_4);
}

TEST(LevelSetDecompositionCheckTri3, cuttingOnly_atCaptureThreshold_noUpdate)
{
  expect_no_update_at_capture_threshold(stk::topology::TRIANGLE_3_2D);
}

TEST(LevelSetDecompositionCheckTet4, cuttingOnly_atCaptureThreshold_noUpdate)
{
  expect_no_update_at_capture_threshold(stk::topology::TETRAHEDRON_4);
}

TEST(LevelSetDecompositionCheckTri3, cuttingOnly_interfaceMoves_updateOnlyBeyondTolerance)
{
  expect_update_only_when_interface_moves_more_than_tolerance(stk::topology::TRIANGLE_3_2D);
}

TEST(LevelSetDecompositionCheckTet4, cuttingOnly_interfaceMoves_updateOnlyBeyondTolerance)
{
  expect_update_only_when_interface_moves_more_than_tolerance(stk::topology::TETRAHEDRON_4);
}

}
