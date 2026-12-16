// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_DetermineNodeSign.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_Sign.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_Surface.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

namespace krino {

namespace {

using NodeSignDistance = std::function<double(const stk::math::Vector3d &)>;
using NodeSignHiddenCrossing = std::function<bool(const stk::math::Vector3d &, const stk::math::Vector3d &)>;

// A surface given by its signed distance, whose sign determine_node_signs fills from the edges crossing it (as
// for a faceted surface): a segment crosses it where the distances at its ends change sign, except where the
// crossing is hidden, which breaks the contract the filling relies on.
class NodeSignTestSurface : public SurfaceThatTakesAdvantageOfNarrowBandAndThereforeMightHaveWrongSign
{
public:
  NodeSignTestSurface(const NodeSignDistance & distance,
      const NodeSignHiddenCrossing & isCrossingHidden = [](const stk::math::Vector3d &, const stk::math::Vector3d &) { return false; })
      : myDistance(distance), myIsCrossingHidden(isCrossingHidden) {}

  Surface_Type type() const override { return PLANE; }
  size_t storage_size() const override { return sizeof(NodeSignTestSurface); }

  double possibly_truncated_point_signed_distance(const stk::math::Vector3d & x,
      const double truncationLength,
      const double farFieldValue) const override
  {
    const double distance = myDistance(x);
    return (truncationLength > 0. && std::abs(distance) > truncationLength) ? farFieldValue : distance;
  }

  std::pair<int, double> compute_intersection_with_segment(const stk::math::Vector3d & pt0,
      const stk::math::Vector3d & pt1,
      const double /*edgeCrossingTol*/) const override
  {
    const double dist0 = myDistance(pt0);
    const double dist1 = myDistance(pt1);
    if (!sign_change(dist0, dist1) || myIsCrossingHidden(pt0, pt1))
      return {0, -1.};
    return {sign(dist1), dist0 / (dist0 - dist1)};
  }

private:
  NodeSignDistance myDistance;
  NodeSignHiddenCrossing myIsCrossingHidden;
};

// A flat-walled BCC tet4 mesh of the unit cube (or a flat-walled triangular lattice of the unit square) with a
// mesh size of 0.25, optionally with its elements whose centroids are in the given x intervals in a part, so
// that the part's elements are pieces of the mesh not connected to each other.
class NodeSignTestMesh
{
public:
  explicit NodeSignTestMesh(const stk::topology elemTopology,
      const std::vector<std::pair<double, double>> & xIntervalsOfPieces = {})
      : myBBoxMesh(elemTopology, MPI_COMM_WORLD) // CHECK: ALLOW MPI_COMM_WORLD
  {
    const bool is3D = elemTopology == stk::topology::TETRAHEDRON_4;
    stk::mesh::Part & piecesPart = myBBoxMesh.meta_data().declare_part("pieces", stk::topology::ELEMENT_RANK);
    myBBoxMesh.set_mesh_structure_type(is3D ? FLAT_WALLED_BCC_BOUNDING_BOX_MESH : FLAT_WALLED_TRIANGULAR_LATTICE_BOUNDING_BOX_MESH);
    myBBoxMesh.set_domain(BoundingBoxMesh::BoundingBoxType(stk::math::Vector3d::ZERO,
                              stk::math::Vector3d(1., 1., is3D ? 1. : 0.)),
        0.25);
    myBBoxMesh.populate_mesh();

    mySelector = myBBoxMesh.meta_data().universal_part();
    if (!xIntervalsOfPieces.empty())
    {
      put_elements_in_x_intervals_in_part(xIntervalsOfPieces, piecesPart);
      mySelector = piecesPart;
    }
  }

  const stk::mesh::BulkData & mesh() const { return myBBoxMesh.bulk_data(); }
  FieldRef coords() const { return FieldRef(myBBoxMesh.meta_data().coordinate_field()); }
  const stk::mesh::Selector & selector() const { return mySelector; }
  unsigned dim() const { return myBBoxMesh.meta_data().spatial_dimension(); }
  stk::math::Vector3d node_coords(const stk::mesh::Entity node) const { return get_vector_field(mesh(), coords(), node, dim()); }

  NodeToSignsMap node_signs(const Surface & surface, const NodeToCapturedDomainsMap & nodesToCapturedDomains = {}) const
  {
    return determine_node_signs(mesh(), coords(), mySelector, {mySelector}, {&surface}, domain_info(), nodesToCapturedDomains);
  }

  // One surface, with one domain of each dimension.
  const DomainInfo & domain_info() const
  {
    if (!myDomainInfo) myDomainInfo = DomainInfo::one_domain_of_each_dimension_per_surface(dim(), 1);
    return *myDomainInfo;
  }

  // The owned or shared nodes of the selected elements with the given predicate on their coordinates captured on
  // the surface (domain 0), as snapping would.
  NodeToCapturedDomainsMap captured_nodes(const std::function<bool(const stk::math::Vector3d &)> & isCaptured) const
  {
    NodeToCapturedDomainsMap captured;
    for (auto && node : selected_nodes())
      if (isCaptured(node_coords(node)))
        captured[node] = domains_of_point_from_sorted_surfaces_with_repeats(domain_info(), {0});
    return captured;
  }

  std::vector<stk::mesh::Entity> selected_nodes() const
  {
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    std::vector<stk::mesh::Entity> nodes;
    stk::mesh::get_selected_entities(mySelector & (meta.locally_owned_part() | meta.globally_shared_part()),
        mesh().buckets(stk::topology::NODE_RANK), nodes);
    return nodes;
  }

  // Expects the node signs of the surface at every selected node, as -1, 0 or 1, to be those given.
  void expect_node_signs(const NodeToSignsMap & nodesToSigns, const std::function<int(const stk::math::Vector3d &)> & expectedSign) const
  {
    for (auto && node : selected_nodes())
    {
      const int8_t nodeSign = nodesToSigns.at(node)[0];
      const int givenSign = (nodeSign > 0) ? 1 : ((nodeSign < 0) ? -1 : 0);
      EXPECT_EQ(expectedSign(node_coords(node)), givenSign) << "node at " << node_coords(node) << " has sign " << int(nodeSign);
    }
  }

private:
  void put_elements_in_x_intervals_in_part(const std::vector<std::pair<double, double>> & xIntervals, stk::mesh::Part & part)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    std::vector<stk::mesh::Entity> elemsInIntervals;
    for (const auto & bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, myBBoxMesh.meta_data().locally_owned_part()))
    {
      for (const auto & elem : *bucketPtr)
      {
        stk::math::Vector3d centroid = stk::math::Vector3d::ZERO;
        for (auto && node : StkMeshEntities{mesh.begin_nodes(elem), mesh.end_nodes(elem)})
          centroid += node_coords(node) / mesh.num_nodes(elem);
        for (const auto & [lo, hi] : xIntervals)
          if (centroid[0] > lo && centroid[0] < hi)
            elemsInIntervals.push_back(elem);
      }
    }
    mesh.modification_begin();
    for (auto && elem : elemsInIntervals)
      mesh.change_entity_parts(elem, stk::mesh::ConstPartVector{&part}, stk::mesh::ConstPartVector{});
    mesh.modification_end();
  }

  BoundingBoxMesh myBBoxMesh;
  stk::mesh::Selector mySelector;
  mutable std::optional<DomainInfo> myDomainInfo;
};

int sign_of(const double distance) { return sign(distance); }

}

// A plane between planes of nodes: every node gets the sign of its distance, filled from the edges crossing it.
TEST(DetermineNodeSign, planeBetweenNodePlanes_signsOfTheDistance)
{
  const NodeSignTestMesh mesh(stk::topology::TETRAHEDRON_4);
  const NodeSignTestSurface plane([](const stk::math::Vector3d & x) { return x[2] - 0.55; });
  mesh.expect_node_signs(mesh.node_signs(plane), [](const stk::math::Vector3d & x) { return sign_of(x[2] - 0.55); });
}

// The nodes captured on the surface (as snapped onto it) are on it (sign 0), and the filling of each side stops
// at them.
TEST(DetermineNodeSign, planeThroughCapturedNodes_capturedOnSurfaceOthersSignsOfTheDistance)
{
  const NodeSignTestMesh mesh(stk::topology::TETRAHEDRON_4);
  const NodeSignTestSurface plane([](const stk::math::Vector3d & x) { return x[2] - 0.5; });
  const auto isInPlane = [](const stk::math::Vector3d & x) { return x[2] == 0.5; };
  mesh.expect_node_signs(mesh.node_signs(plane, mesh.captured_nodes(isInPlane)),
      [&](const stk::math::Vector3d & x) { return isInPlane(x) ? 0 : sign_of(x[2] - 0.5); });
}

// With every node of a row of the triangular lattice captured on the surface and no crossing found, the node
// off the surface of each triangle with its other nodes captured gets the sign of its distance, which fills each
// side.
TEST(DetermineNodeSign, rowOfCapturedNodesWithoutCrossings_eachSideFilledFromNodesBesideIt)
{
  const NodeSignTestMesh mesh(stk::topology::TRIANGLE_3_2D);

  double localRowY = std::numeric_limits<double>::max();
  for (auto && node : mesh.selected_nodes())
    if (mesh.node_coords(node)[1] >= 0.5) localRowY = std::min(localRowY, mesh.node_coords(node)[1]);
  double rowY = 0.;
  stk::all_reduce_min(mesh.mesh().parallel(), &localRowY, &rowY, 1);

  const NodeSignTestSurface line([rowY](const stk::math::Vector3d & x) { return x[1] - rowY; },
      [](const stk::math::Vector3d &, const stk::math::Vector3d &) { return true; });
  const auto isInRow = [rowY](const stk::math::Vector3d & x) { return x[1] == rowY; };
  mesh.expect_node_signs(mesh.node_signs(line, mesh.captured_nodes(isInRow)),
      [&](const stk::math::Vector3d & x) { return isInRow(x) ? 0 : sign_of(x[1] - rowY); });
}

// A piece of the selected mesh that the surface does not cut, while it cuts another, is not reached by the
// filling from the crossings; it gets the sign of the distance at one of its nodes, on either side.
TEST(DetermineNodeSign, pieceNotCutWhileAnotherIs_signOfItsSide)
{
  const NodeSignTestMesh mesh(stk::topology::TETRAHEDRON_4, {{0., 0.3}, {0.7, 1.}});
  for (const double side : {1., -1.})
  {
    const NodeSignTestSurface plane([side](const stk::math::Vector3d & x) { return side * (x[0] - 0.2); });
    mesh.expect_node_signs(mesh.node_signs(plane), [side](const stk::math::Vector3d & x) { return sign_of(side * (x[0] - 0.2)); });
  }
}

// With the crossings of the top of a slab hidden in one corner, the slab's sign leaks above it there and meets
// the sign above it, only on the processors with that corner; the conflict is reported on every processor
// together, not only where it is met (which would leave the others waiting in the filling).
TEST(DetermineNodeSign, crossingsOfSlabTopHiddenInCorner_conflictReportedOnEveryProcessor)
{
  const NodeSignTestMesh mesh(stk::topology::TETRAHEDRON_4);
  const auto isInCornerAboveMiddle = [](const stk::math::Vector3d & x) { return x[0] < 0.3 && x[1] < 0.3 && x[2] > 0.5; };
  const NodeSignTestSurface slab([](const stk::math::Vector3d & x) { return std::abs(x[2] - 0.5) - 0.2; },
      [&](const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1) { return isInCornerAboveMiddle(pt0) && isInCornerAboveMiddle(pt1); });
  EXPECT_ANY_THROW(mesh.node_signs(slab));
}

// With the crossings of the top of a slab hidden, the slab's sign fills the region above it unopposed (no
// conflict to abort on), so the node signs are checked against the distances near the surface, on every
// processor.
TEST(DetermineNodeSign, hiddenCrossingsOfSlabTop_inconsistentSignsReported)
{
  const NodeSignTestMesh mesh(stk::topology::TETRAHEDRON_4);
  const NodeSignTestSurface slab([](const stk::math::Vector3d & x) { return std::abs(x[2] - 0.5) - 0.2; },
      [](const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1) { return pt0[2] >= 0.5 && pt1[2] >= 0.5; });
  EXPECT_ANY_THROW(mesh.node_signs(slab));
}

}
