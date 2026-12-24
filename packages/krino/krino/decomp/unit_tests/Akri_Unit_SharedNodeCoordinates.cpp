// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_AllReduce.hpp>
#include <Akri_AnalyticSurf.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_MeshFieldAccess.hpp>

#include <stk_mesh/base/BulkData.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

#include <gtest/gtest.h>

#include <cstdint>
#include <cstring>

namespace krino {
namespace {

struct SharedNodeCoordinateMismatches
{
  uint64_t numSharedNodes{0};
  uint64_t numSharedChildNodes{0};
  uint64_t numDifferent{0};
  uint64_t numChildNodesDifferent{0};
  double largestDifference{0.};
};

// Collective.  Each shared node's stored coordinates, compared bitwise with those of the same node on every other
// processor that shares it.
SharedNodeCoordinateMismatches compare_shared_node_coordinates(const stk::mesh::BulkData & mesh)
{
  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  const FieldRef coordsField(meta.coordinate_field());
  const stk::mesh::Part & childNodePart = CDFEM_Support::get(meta).get_child_node_part();
  const unsigned dim = meta.spatial_dimension();
  SharedNodeCoordinateMismatches result;

  stk::CommSparse commSparse(mesh.parallel());
  std::vector<int> sharingProcs;
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        for (const auto * bucket : mesh.get_buckets(stk::topology::NODE_RANK, meta.globally_shared_part()))
          for (const auto node : *bucket)
          {
            mesh.comm_shared_procs(node, sharingProcs);
            const stk::math::Vector3d x = get_vector_field(mesh, coordsField, node, dim);
            for (const int proc : sharingProcs)
            {
              commSparse.send_buffer(proc).pack(mesh.identifier(node));
              for (unsigned i = 0; i < 3; ++i) commSparse.send_buffer(proc).pack(x[i]);
            }
          }
      });
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          stk::mesh::EntityId id = 0;
          buffer.unpack(id);
          stk::math::Vector3d remote;
          for (unsigned i = 0; i < 3; ++i) buffer.unpack(remote[i]);
          const stk::mesh::Entity node = mesh.get_entity(stk::topology::NODE_RANK, id);
          const stk::math::Vector3d local = get_vector_field(mesh, coordsField, node, dim);
          ++result.numSharedNodes;
          if (mesh.bucket(node).member(childNodePart)) ++result.numSharedChildNodes;
          if (std::memcmp(local.data(), remote.data(), dim * sizeof(double)) != 0)
          {
            ++result.numDifferent;
            if (mesh.bucket(node).member(childNodePart)) ++result.numChildNodesDifferent;
            result.largestDifference = std::max(result.largestDifference, (local - remote).length());
          }
        }
      });
  all_reduce_sum(mesh.parallel(), result.numSharedNodes, result.numSharedChildNodes, result.numDifferent, result.numChildNodesDifferent);
  all_reduce_max(mesh.parallel(), result.largestDifference);
  return result;
}

// After decomposing, every shared node has the same stored coordinates, bit for bit, on each processor that shares it:
// the decomposition's child nodes are built the same way whichever element creates them on each processor (without
// aura, the elements around a shared edge differ between processors), which the exact coordinate orders of leaf edges
// and mesh entities (ordered_edge, mesh_entity_holding) rely on.
void expect_shared_node_coordinates_to_agree(const Edge_Degeneracy_Handling edgeDegeneracyHandling,
    const bool withAura,
    const unsigned numSpheres)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) == 1) GTEST_SKIP() << "No shared nodes on one processor.";
  MatingSurfacesDecomposition decomposition(matingDomain, 0.15, numSpheres, edgeDegeneracyHandling);
  if (!withAura) decomposition.bulk_data().set_automatic_aura_option(stk::mesh::BulkData::NO_AUTO_AURA, true);
  const Sphere sphere(stk::math::Vector3d(0.013, 0.021, 0.007), 0.61);
  const Sphere otherSphere(stk::math::Vector3d(0.41, -0.17, 0.23), 0.47);
  if (numSpheres == 1)
    decomposition.decompose_and_measure({&sphere});
  else
    decomposition.decompose_and_measure({&sphere, &otherSphere});
  const SharedNodeCoordinateMismatches mismatches = compare_shared_node_coordinates(decomposition.bulk_data());
  EXPECT_LT(0u, mismatches.numSharedChildNodes);  // so that the decomposition's nodes are compared, not only the mesh's
  EXPECT_EQ(0u, mismatches.numDifferent) << "of " << mismatches.numSharedNodes << " shared nodes compared ("
                                         << mismatches.numSharedChildNodes << " child nodes), "
                                         << mismatches.numChildNodesDifferent << " child nodes differ, by up to "
                                         << mismatches.largestDifference;
}

}

// Snapping needs aura (the region turns it on when snapping).
TEST(SharedNodeCoordinates, sphereCuttingOnlyWithoutAura_sameOnEverySharingProcessor)
{
  expect_shared_node_coordinates_to_agree(SNAP_TO_NODE, false, 1);
}

// Two overlapping spheres: child nodes also on the edges between child nodes, where they cross.
TEST(SharedNodeCoordinates, twoOverlappingSpheresCuttingOnlyWithoutAura_sameOnEverySharingProcessor)
{
  expect_shared_node_coordinates_to_agree(SNAP_TO_NODE, false, 2);
}

TEST(SharedNodeCoordinates, twoOverlappingSpheresSnapping_sameOnEverySharingProcessor)
{
  expect_shared_node_coordinates_to_agree(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, true, 2);
}

}
