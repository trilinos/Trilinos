// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_AuxMetaData.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_MeshTopologySharpFeatures.hpp>
#include <Akri_UnitMeshUtils.hpp>
#include <stk_io/IossBridge.hpp>
#include <stk_mesh/base/CreateEdges.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <Akri_FieldRef.hpp>

#include <functional>

namespace krino {

namespace {

// A flat-walled generated mesh of [-1,1]^dim, each wall in its own sideset (Xminus, Xplus, ...) unless
// requested otherwise, and the axes along which a node is on a wall.
class MeshTopologySharpFeaturesOfBox
{
public:
  // Without wall sidesets, the walls' sides are only in the exposed-boundary part: every wall is in one surface.
  MeshTopologySharpFeaturesOfBox(const stk::topology elemTopology, const BoundingBoxMeshStructureType structure, const bool withWallSidesets = true)
      : myBBoxMesh(elemTopology, MPI_COMM_WORLD)
  {
    myBBoxMesh.set_mesh_structure_type(structure);
    myBBoxMesh.set_create_domain_sidesets(withWallSidesets);
    const unsigned dim = elemTopology.dimension();
    const stk::math::Vector3d corner(1., 1., (dim == 3) ? 1. : 0.);
    populate_bounding_box_mesh_and_activate(myBBoxMesh, -corner, corner, 0.5);
  }

  const stk::mesh::BulkData & mesh() const { return myBBoxMesh.bulk_data(); }
  FieldRef coords() const { return FieldRef(myBBoxMesh.meta_data().coordinate_field()); }
  std::vector<SmoothingDirection> smoothing_directions(const std::optional<double> cosFeatureAngle = std::nullopt) const
  {
    return compute_smoothing_directions_from_mesh_topology(
        mesh(), coords(), AuxMetaData::get(myBBoxMesh.meta_data()).active_part(), cosFeatureAngle);
  }

  stk::math::Vector3d location(const stk::mesh::Entity node) const
  {
    return get_vector_field(mesh(), coords(), node, mesh().mesh_meta_data().spatial_dimension());
  }

  std::vector<unsigned> wall_axes(const stk::mesh::Entity node) const
  {
    const unsigned dim = mesh().mesh_meta_data().spatial_dimension();
    const stk::math::Vector3d x = location(node);
    std::vector<unsigned> axes;
    for (unsigned axis = 0; axis < dim; ++axis)
      if (std::abs(std::abs(x[axis]) - 1.) < 1.e-12) axes.push_back(axis);
    return axes;
  }

  size_t num_owned_or_shared_nodes_on_a_wall() const
  {
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    size_t count = 0;
    for (auto * bucket : mesh().get_buckets(stk::topology::NODE_RANK, meta.locally_owned_part() | meta.globally_shared_part()))
      for (auto node : *bucket)
        if (!wall_axes(node).empty()) ++count;
    return count;
  }

private:
  BoundingBoxMesh myBBoxMesh;
};

stk::math::Vector3d unit_axis(const unsigned axis)
{
  stk::math::Vector3d v = stk::math::Vector3d::ZERO;
  v[axis] = 1.;
  return v;
}

void expect_parallel_to(const stk::math::Vector3d & expected, const stk::math::Vector3d & direction)
{
  EXPECT_NEAR(1., std::abs(Dot(expected, direction)), 1.e-12) << "direction " << direction << ", expected along " << expected;
}

void expect_sorted_by_id(const stk::mesh::BulkData & mesh, const std::vector<SmoothingDirection> & directions)
{
  EXPECT_TRUE(std::is_sorted(directions.begin(), directions.end(),
      [&mesh](const SmoothingDirection & a, const SmoothingDirection & b) { return mesh.identifier(a.node) < mesh.identifier(b.node); }));
}

// The normal of a wall node of the box at x, its walls in one surface: along the sum of the outward normals of the walls
// it is on, up to sign, so that at an edge or corner the walls' normals are added rather than one subtracted.  (Not
// exactly along it: the areas of the node's sides on each wall can differ.)
void expect_normal_along_sum_of_wall_normals(const stk::math::Vector3d & x, const std::vector<unsigned> & axes, const stk::math::Vector3d & normal)
{
  std::optional<double> orientation;
  for (unsigned axis = 0; axis < 3; ++axis)
  {
    if (std::find(axes.begin(), axes.end(), axis) == axes.end())
    {
      EXPECT_NEAR(0., normal[axis], 1.e-12) << "normal " << normal << " at " << x;
      continue;
    }
    const double outward = normal[axis] * x[axis];
    EXPECT_GT(std::abs(outward), 0.1) << "normal " << normal << " at " << x;
    if (!orientation) orientation = (outward > 0.) ? 1. : -1.;
    EXPECT_GT(*orientation * outward, 0.) << "normal " << normal << " at " << x << " subtracts a wall's normal";
  }
}

// The normal is in the xz plane, with its x and z components of the given relative sign, neither small.
void expect_in_xz_plane_with_components_of_relative_sign(const double relativeSign, const stk::math::Vector3d & normal)
{
  EXPECT_NEAR(0., normal[1], 1.e-12) << "normal " << normal;
  EXPECT_GT(std::abs(normal[0]), 0.1) << "normal " << normal;
  EXPECT_GT(std::abs(normal[2]), 0.1) << "normal " << normal;
  EXPECT_GT(relativeSign * normal[0] * normal[2], 0.) << "normal " << normal;
}

// Every wall node of the 3D box: within the plane of its wall, along the edge of two walls, or fixed at a
// corner; no interior node.
void expect_box_walls_edges_and_corners_3D(const MeshTopologySharpFeaturesOfBox & box, const std::vector<SmoothingDirection> & directions)
{
  EXPECT_EQ(box.num_owned_or_shared_nodes_on_a_wall(), directions.size());
  expect_sorted_by_id(box.mesh(), directions);
  for (auto && direction : directions)
  {
    const std::vector<unsigned> axes = box.wall_axes(direction.node);
    if (axes.size() == 1)
    {
      EXPECT_EQ(SmoothingDirection::SMOOTH_IN_PLANE, direction.type);
      expect_parallel_to(unit_axis(axes[0]), direction.direction);
    }
    else if (axes.size() == 2)
    {
      EXPECT_EQ(SmoothingDirection::SMOOTH_ALONG_TANGENT, direction.type);
      expect_parallel_to(unit_axis(3 - axes[0] - axes[1]), direction.direction);
    }
    else
    {
      EXPECT_EQ(3u, axes.size());
      EXPECT_EQ(SmoothingDirection::FIXED, direction.type);
      EXPECT_EQ(stk::math::Vector3d::ZERO, direction.direction);
    }
  }
}

// Every wall node of the 2D box: along its wall, or fixed at a corner; no interior node.
void expect_box_walls_and_corners_2D(const MeshTopologySharpFeaturesOfBox & box, const std::vector<SmoothingDirection> & directions)
{
  EXPECT_EQ(box.num_owned_or_shared_nodes_on_a_wall(), directions.size());
  expect_sorted_by_id(box.mesh(), directions);
  for (auto && direction : directions)
  {
    const std::vector<unsigned> axes = box.wall_axes(direction.node);
    if (axes.size() == 1)
    {
      EXPECT_EQ(SmoothingDirection::SMOOTH_ALONG_TANGENT, direction.type);
      expect_parallel_to(unit_axis(1 - axes[0]), direction.direction);
    }
    else
    {
      EXPECT_EQ(2u, axes.size());
      EXPECT_EQ(SmoothingDirection::FIXED, direction.type);
      EXPECT_EQ(stk::math::Vector3d::ZERO, direction.direction);
    }
  }
}

// A cubic-structured mesh of [-1,1]^3 (mesh size 0.5, so its wall sides lie within grid cells and parts
// chosen by side centroids are bounded by grid lines), its walls in one surface, with parts to put chosen
// sides, edges, nodes or elements in: two side parts, an edge part, a nodeset, and an element part.
class BoxWithChosenParts
{
public:
  explicit BoxWithChosenParts(const stk::topology elemTopology)
      : myBBoxMesh(elemTopology, MPI_COMM_WORLD)
  {
    stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    mySidePartA = &meta.declare_part("side_part_a", meta.side_rank());
    mySidePartB = &meta.declare_part("side_part_b", meta.side_rank());
    myEdgePart = &meta.declare_part("edge_part", stk::topology::EDGE_RANK);
    myNodeset = &meta.declare_part("nodeset", stk::topology::NODE_RANK);
    stk::io::put_io_part_attribute(*myNodeset);
    myElementPart = &meta.declare_part("element_part", stk::topology::ELEMENT_RANK);
    myBBoxMesh.set_mesh_structure_type(CUBIC_BOUNDING_BOX_MESH);
    myBBoxMesh.set_create_domain_sidesets(false);
    populate_bounding_box_mesh_and_activate(myBBoxMesh, stk::math::Vector3d(-1., -1., -1.), stk::math::Vector3d(1., 1., 1.), 0.5);
  }

  using PointPredicate = std::function<bool(const stk::math::Vector3d &)>;

  // In one modification: the sides whose centroids satisfy the predicates into side parts A and B, the edges
  // whose ends both satisfy edgeNodes into the edge part, the nodes that satisfy nodesetNodes into the nodeset,
  // and the elements whose centroids satisfy elements into the element part.
  void put_in_parts(const PointPredicate & sidesA,
      const PointPredicate & sidesB,
      const PointPredicate & edgeNodes,
      const PointPredicate & nodesetNodes,
      const PointPredicate & elements)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
    if (edgeNodes) stk::mesh::create_edges(mesh, meta.universal_part(), nullptr);
    mesh.modification_begin();
    auto move = [&](const stk::mesh::EntityRank rank, stk::mesh::Part * part, const std::function<bool(stk::mesh::Entity)> & choose)
    {
      std::vector<stk::mesh::Entity> chosen;
      for (auto * bucket : mesh.get_buckets(rank, meta.locally_owned_part()))
        for (auto entity : *bucket)
          if (choose(entity)) chosen.push_back(entity);
      for (auto entity : chosen)
        mesh.change_entity_parts(entity, stk::mesh::PartVector{part}, stk::mesh::PartVector{});
    };
    if (sidesA) move(meta.side_rank(), mySidePartA, [&](stk::mesh::Entity side) { return sidesA(centroid(side)); });
    if (sidesB) move(meta.side_rank(), mySidePartB, [&](stk::mesh::Entity side) { return sidesB(centroid(side)); });
    if (edgeNodes)
      move(stk::topology::EDGE_RANK, myEdgePart, [&](stk::mesh::Entity edge)
          { return edgeNodes(location(mesh.begin_nodes(edge)[0])) && edgeNodes(location(mesh.begin_nodes(edge)[1])); });
    if (nodesetNodes) move(stk::topology::NODE_RANK, myNodeset, [&](stk::mesh::Entity node) { return nodesetNodes(location(node)); });
    if (elements) move(stk::topology::ELEMENT_RANK, myElementPart, [&](stk::mesh::Entity elem) { return elements(centroid(elem)); });
    mesh.modification_end();
  }

  // Whether to declare a side of an element, from the centroids of the side and the element.
  using SideOfElementPredicate = std::function<bool(const stk::math::Vector3d & sideCentroid, const stk::math::Vector3d & elementCentroid)>;

  // In one modification: the elements whose centroids satisfy the predicate into the element part, and a side for
  // each side of an element that satisfies sides (the box has sides only at its walls, so these are interior sides;
  // each is oriented out of the element it is declared from, and connected to the element on its other side too), in
  // side part A, or, if inWallSurface, in the parts of the walls' sides instead, so in their surface.
  void declare_interior_sides(const SideOfElementPredicate & sides, const bool inWallSurface, const PointPredicate & elements)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
    stk::mesh::PartVector sideParts;
    if (!inWallSurface)
      sideParts.push_back(mySidePartA);
    else
    {
      const stk::mesh::BucketVector & wallSideBuckets = mesh.get_buckets(meta.side_rank(), meta.locally_owned_part());
      STK_ThrowRequire(!wallSideBuckets.empty());
      for (auto * part : wallSideBuckets[0]->supersets())
        if (part->primary_entity_rank() == meta.side_rank() && !stk::mesh::is_topology_root_part(*part)) sideParts.push_back(part);
    }
    std::vector<std::pair<stk::mesh::Entity, unsigned>> elementSides;
    std::vector<stk::mesh::Entity> chosenElements;
    for (auto * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, meta.locally_owned_part()))
      for (auto elem : *bucket)
      {
        if (elements && elements(centroid(elem))) chosenElements.push_back(elem);
        const stk::topology topology = bucket->topology();
        for (unsigned sideOrdinal = 0; sideOrdinal < topology.num_sides(); ++sideOrdinal)
        {
          std::vector<unsigned> sideNodeOrdinals(topology.side_topology(sideOrdinal).num_nodes());
          topology.side_node_ordinals(sideOrdinal, sideNodeOrdinals.data());
          stk::math::Vector3d sum = stk::math::Vector3d::ZERO;
          for (auto ordinal : sideNodeOrdinals)
            sum += location(mesh.begin_nodes(elem)[ordinal]);
          if (sides(sum / sideNodeOrdinals.size(), centroid(elem)) && !mesh.is_valid(stk::mesh::get_side_entity_for_elem_side_pair(mesh, elem, sideOrdinal)))
            elementSides.emplace_back(elem, sideOrdinal);
        }
      }
    mesh.modification_begin();
    for (auto elem : chosenElements)
      mesh.change_entity_parts(elem, stk::mesh::PartVector{myElementPart}, stk::mesh::PartVector{});
    for (auto & [elem, sideOrdinal] : elementSides)
      if (!mesh.is_valid(stk::mesh::get_side_entity_for_elem_side_pair(mesh, elem, sideOrdinal)))
        mesh.declare_element_side(elem, sideOrdinal, sideParts);
    mesh.modification_end();
  }

  std::vector<SmoothingDirection> smoothing_directions(const bool onlyElementsInElementPart, const std::optional<double> cosFeatureAngle) const
  {
    const stk::mesh::Selector active = AuxMetaData::get(myBBoxMesh.meta_data()).active_part();
    return compute_smoothing_directions_from_mesh_topology(
        mesh(), coords(), onlyElementsInElementPart ? active & *myElementPart : active, cosFeatureAngle);
  }

  // On the processors that have the node at this location (owned or shared), its smoothing direction is of this type,
  // and along this direction if given; at least one processor has it.
  void expect_direction_at(const std::vector<SmoothingDirection> & directions,
      const stk::math::Vector3d & x,
      const SmoothingDirection::Type type,
      const std::optional<stk::math::Vector3d> & along = std::nullopt) const
  {
    int numHere = 0;
    for (auto && direction : directions)
    {
      if ((location(direction.node) - x).length() >= 1.e-12) continue;
      ++numHere;
      EXPECT_EQ(type, direction.type) << "at " << x;
      if (along) expect_parallel_to(*along, direction.direction);
    }
    int numAnywhere = 0;
    stk::all_reduce_sum(mesh().parallel(), &numHere, &numAnywhere, 1);
    EXPECT_LE(numHere, 1) << "at " << x;
    EXPECT_GE(numAnywhere, 1) << "no smoothing direction at " << x;
  }

  // The smoothing direction of the node at this location, which must have one on this processor.
  SmoothingDirection direction_at(const std::vector<SmoothingDirection> & directions, const stk::math::Vector3d & x) const
  {
    for (auto && direction : directions)
      if ((location(direction.node) - x).length() < 1.e-12) return direction;
    ADD_FAILURE() << "no smoothing direction at " << x;
    return {stk::mesh::Entity(), SmoothingDirection::FIXED, stk::math::Vector3d::ZERO};
  }

private:
  const stk::mesh::BulkData & mesh() const { return myBBoxMesh.bulk_data(); }
  FieldRef coords() const { return FieldRef(myBBoxMesh.meta_data().coordinate_field()); }
  stk::math::Vector3d location(const stk::mesh::Entity node) const { return get_vector_field(mesh(), coords(), node, 3); }
  stk::math::Vector3d centroid(const stk::mesh::Entity entity) const
  {
    stk::math::Vector3d sum = stk::math::Vector3d::ZERO;
    const unsigned numNodes = mesh().num_nodes(entity);
    for (unsigned i = 0; i < numNodes; ++i)
      sum += location(mesh().begin_nodes(entity)[i]);
    return sum / numNodes;
  }

  BoundingBoxMesh myBBoxMesh;
  stk::mesh::Part * mySidePartA{nullptr};
  stk::mesh::Part * mySidePartB{nullptr};
  stk::mesh::Part * myEdgePart{nullptr};
  stk::mesh::Part * myNodeset{nullptr};
  stk::mesh::Part * myElementPart{nullptr};
};

bool is_on_top_wall(const stk::math::Vector3d & x) { return std::abs(x[2] - 1.) < 1.e-12; }

// The box's edges and corners are 90 degrees: sharp for a feature angle of 135; its walls are flat.
const double cosOf135Degrees = std::cos(135. * M_PI / 180.);

} // namespace

TEST(MeshTopologySharpFeatures, box3D_wallNodesInPlaneEdgeNodesAlongTangentCornersFixedInteriorNodesAbsent)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::TETRAHEDRON_4, FLAT_WALLED_BCC_BOUNDING_BOX_MESH);
  expect_box_walls_edges_and_corners_3D(box, box.smoothing_directions());
}

TEST(MeshTopologySharpFeatures, box2D_sideNodesAlongTangentCornersFixedInteriorNodesAbsent)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::TRIANGLE_3_2D, FLAT_WALLED_TRIANGULAR_LATTICE_BOUNDING_BOX_MESH);
  expect_box_walls_and_corners_2D(box, box.smoothing_directions());
}

TEST(MeshTopologySharpFeatures, box3DWallsInOneSurface_withoutFeatureAngle_everyWallNodeInPlane)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::TETRAHEDRON_4, FLAT_WALLED_BCC_BOUNDING_BOX_MESH, false);
  const std::vector<SmoothingDirection> directions = box.smoothing_directions();

  EXPECT_EQ(box.num_owned_or_shared_nodes_on_a_wall(), directions.size());
  for (auto && direction : directions)
    EXPECT_EQ(SmoothingDirection::SMOOTH_IN_PLANE, direction.type);
}

TEST(MeshTopologySharpFeatures, box3DWallsInOneSurface_withFeatureAngle_edgesAndCornersAsWithASidesetPerWall)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::TETRAHEDRON_4, FLAT_WALLED_BCC_BOUNDING_BOX_MESH, false);
  expect_box_walls_edges_and_corners_3D(box, box.smoothing_directions(cosOf135Degrees));
}

TEST(MeshTopologySharpFeatures, box2DWallsInOneSurface_withoutFeatureAngle_everyWallNodeAlongTangent)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::TRIANGLE_3_2D, FLAT_WALLED_TRIANGULAR_LATTICE_BOUNDING_BOX_MESH, false);
  const std::vector<SmoothingDirection> directions = box.smoothing_directions();

  EXPECT_EQ(box.num_owned_or_shared_nodes_on_a_wall(), directions.size());
  for (auto && direction : directions)
    EXPECT_EQ(SmoothingDirection::SMOOTH_ALONG_TANGENT, direction.type);
}

TEST(MeshTopologySharpFeatures, box2DWallsInOneSurface_withFeatureAngle_cornersAsWithASidesetPerWall)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::TRIANGLE_3_2D, FLAT_WALLED_TRIANGULAR_LATTICE_BOUNDING_BOX_MESH, false);
  expect_box_walls_and_corners_2D(box, box.smoothing_directions(cosOf135Degrees));
}

// At the box's edges and corners, its walls' normals are added with the same orientation, on any number of
// processors: each wall node's normal is along the sum of the outward normals of the walls it is on (summing a
// wall's normal with the wrong sign at an edge would slide the edge's nodes into and out of the box).
TEST(MeshTopologySharpFeatures, boxWallsInOneSurface_withoutFeatureAngle_normalsAddTheWallsNormals)
{
  for (const auto & [topology, structure] : {std::pair{stk::topology::TETRAHEDRON_4, FLAT_WALLED_BCC_BOUNDING_BOX_MESH},
           std::pair{stk::topology::HEXAHEDRON_8, CUBIC_BOUNDING_BOX_MESH}})
  {
    const MeshTopologySharpFeaturesOfBox box(topology, structure, false);
    const std::vector<SmoothingDirection> directions = box.smoothing_directions();
    EXPECT_EQ(box.num_owned_or_shared_nodes_on_a_wall(), directions.size());
    for (auto && direction : directions)
    {
      EXPECT_EQ(SmoothingDirection::SMOOTH_IN_PLANE, direction.type);
      expect_normal_along_sum_of_wall_normals(box.location(direction.node), box.wall_axes(direction.node), direction.direction);
    }
  }
}

// The behaviors below pin the rules of the mesh topology's features, on any number of processors (the parts are
// changed on the entities' owners).

// A curve where two surfaces meet that turns at a node, with only its two edges there: without a feature angle,
// the node slides along the tangent bisecting the turn; with one, the turn (90 degrees) is sharper than it, a
// corner, and the node is fixed.  Here the top wall's quarter x>0, y>0 is one surface and the rest of it another,
// meeting along an L-shaped curve with its corner at (0,0,1).
TEST(MeshTopologySharpFeatures, curveTurningAtANode_slidesWithoutFeatureAngleFixedWithOne)
{
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.put_in_parts([](const stk::math::Vector3d & x) { return is_on_top_wall(x) && x[0] > 0. && x[1] > 0.; },
      [](const stk::math::Vector3d & x) { return is_on_top_wall(x) && !(x[0] > 0. && x[1] > 0.); },
      nullptr, nullptr, nullptr);
  const stk::math::Vector3d turn(0., 0., 1.);
  const stk::math::Vector3d onCurve(0., 0.5, 1.);

  const std::vector<SmoothingDirection> withoutAngle = box.smoothing_directions(false, std::nullopt);
  box.expect_direction_at(withoutAngle, turn, SmoothingDirection::SMOOTH_ALONG_TANGENT, stk::math::Vector3d(1., -1., 0.).unit_vector());

  const std::vector<SmoothingDirection> withAngle = box.smoothing_directions(false, cosOf135Degrees);
  box.expect_direction_at(withAngle, turn, SmoothingDirection::FIXED);

  for (auto * directions : {&withoutAngle, &withAngle})
    box.expect_direction_at(*directions, onCurve, SmoothingDirection::SMOOTH_ALONG_TANGENT, unit_axis(1));
}

// Three curves meeting at a node (other than two feature edges there) make it a corner, fixed: the top wall's
// sectors x>0, y>0 and x<0, y>0 are two surfaces and its half y<0 a third, so curves along x=0 (y>0) and y=0 meet at
// (0,0,1).
TEST(MeshTopologySharpFeatures, threeCurvesMeetingAtANode_fixed)
{
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.put_in_parts([](const stk::math::Vector3d & x) { return is_on_top_wall(x) && x[0] > 0. && x[1] > 0.; },
      [](const stk::math::Vector3d & x) { return is_on_top_wall(x) && x[0] < 0. && x[1] > 0.; },
      nullptr, nullptr, nullptr);
  const std::vector<SmoothingDirection> directions = box.smoothing_directions(false, std::nullopt);
  box.expect_direction_at(directions, stk::math::Vector3d(0., 0., 1.), SmoothingDirection::FIXED);
  box.expect_direction_at(directions, stk::math::Vector3d(0., 0.5, 1.), SmoothingDirection::SMOOTH_ALONG_TANGENT, unit_axis(1));
  box.expect_direction_at(directions, stk::math::Vector3d(0.5, 0., 1.), SmoothingDirection::SMOOTH_ALONG_TANGENT, unit_axis(0));
}

// The open edge of a surface is a curve: with only the elements x<0 selected, the top wall's sides end at x=0,
// and its nodes there slide along it.
TEST(MeshTopologySharpFeatures, openEdgeOfASurface_nodesSlideAlongIt)
{
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.put_in_parts(nullptr, nullptr, nullptr, nullptr, [](const stk::math::Vector3d & x) { return x[0] < 0.; });
  const std::vector<SmoothingDirection> directions = box.smoothing_directions(true, std::nullopt);
  for (const double y : {0., 0.5})
    box.expect_direction_at(directions, stk::math::Vector3d(0., y, 1.), SmoothingDirection::SMOOTH_ALONG_TANGENT, unit_axis(1));
}

// The edges in an edge-rank part are a curve: here the line y=0 on the top wall, of one surface with the other
// walls.  Its interior nodes slide along it; its end at the box's edge, with one curve edge, is fixed.
TEST(MeshTopologySharpFeatures, edgesInAnEdgePart_curveWithFixedEnds)
{
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.put_in_parts(nullptr, nullptr, [](const stk::math::Vector3d & x) { return is_on_top_wall(x) && std::abs(x[1]) < 1.e-12; },
      nullptr, nullptr);
  const std::vector<SmoothingDirection> directions = box.smoothing_directions(false, std::nullopt);
  box.expect_direction_at(directions, stk::math::Vector3d(0., 0., 1.), SmoothingDirection::SMOOTH_ALONG_TANGENT, unit_axis(0));
  box.expect_direction_at(directions, stk::math::Vector3d(1., 0., 1.), SmoothingDirection::FIXED);
}

// A node in a nodeset is fixed; its neighbors on the same flat wall of one surface move within its plane.
TEST(MeshTopologySharpFeatures, nodeInANodeset_fixed)
{
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.put_in_parts(nullptr, nullptr, nullptr, [](const stk::math::Vector3d & x) { return (x - stk::math::Vector3d(0., 0., 1.)).length() < 1.e-12; },
      nullptr);
  const std::vector<SmoothingDirection> directions = box.smoothing_directions(false, std::nullopt);
  box.expect_direction_at(directions, stk::math::Vector3d(0., 0., 1.), SmoothingDirection::FIXED);
  box.expect_direction_at(directions, stk::math::Vector3d(0.5, 0., 1.), SmoothingDirection::SMOOTH_IN_PLANE, unit_axis(2));
}

// The two tests below declare interior sides, so they run on one processor.

// An interior surface that bends, two elements of one block at each of its sides: the L-shaped sheet of the half
// planes x=0, z>0 and z=0, x>0, its sides declared so that their own orientations are inconsistent across the bend
// (out of x<0 and out of z>0).  Away from the bend each half's nodes slide within it; at the bend, along y, the two
// halves' normals are added with the same orientation, along (1,0,1) up to sign, not (1,0,-1).
TEST(MeshTopologySharpFeatures, interiorSurfaceBending_halvesNormalsAddedWithTheSameOrientation)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) != 1) return;
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.declare_interior_sides([](const stk::math::Vector3d & side, const stk::math::Vector3d & elem)
      { return (std::abs(side[0]) < 1.e-12 && side[2] > 0. && elem[0] < 0.) || (std::abs(side[2]) < 1.e-12 && side[0] > 0. && elem[2] > 0.); },
      false, nullptr);
  const std::vector<SmoothingDirection> directions = box.smoothing_directions(false, std::nullopt);
  for (const double y : {-0.5, 0., 0.5})
  {
    const SmoothingDirection atBend = box.direction_at(directions, stk::math::Vector3d(0., y, 0.));
    EXPECT_EQ(SmoothingDirection::SMOOTH_IN_PLANE, atBend.type);
    expect_in_xz_plane_with_components_of_relative_sign(1., atBend.direction);
  }
  expect_parallel_to(unit_axis(0), box.direction_at(directions, stk::math::Vector3d(0., 0., 0.5)).direction);
  expect_parallel_to(unit_axis(2), box.direction_at(directions, stk::math::Vector3d(0.5, 0., 0.)).direction);
}

// A surface that bends where its sides have one selected element, at the boundary of the selected elements: with
// only the elements x>0 selected and the sides of the plane x=0 in the walls' surface (oriented out of the unselected
// elements x<0), the selected half box is in one surface.  At its edge (0,y,1) the normals of the plane x=0 and the top wall are added with the same
// orientation, along (-1,0,1) up to sign.
TEST(MeshTopologySharpFeatures, surfaceBendingAtSelectionBoundary_normalsAddedWithTheSameOrientation)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) != 1) return;
  BoxWithChosenParts box(stk::topology::TETRAHEDRON_4);
  box.declare_interior_sides([](const stk::math::Vector3d & side, const stk::math::Vector3d & elem)
      { return std::abs(side[0]) < 1.e-12 && elem[0] < 0.; },
      true, [](const stk::math::Vector3d & x) { return x[0] > 0.; });
  const std::vector<SmoothingDirection> directions = box.smoothing_directions(true, std::nullopt);
  for (const double y : {-0.5, 0., 0.5})
  {
    const SmoothingDirection atEdge = box.direction_at(directions, stk::math::Vector3d(0., y, 1.));
    EXPECT_EQ(SmoothingDirection::SMOOTH_IN_PLANE, atEdge.type);
    expect_in_xz_plane_with_components_of_relative_sign(-1., atEdge.direction);
  }
}

// With quad sides (hexes), as with triangles: each wall in a sideset, or all in one surface with a feature
// angle, whose angle at a quad edge is measured to the average of the quad's vertices off the edge.
TEST(MeshTopologySharpFeatures, hexBox3D_wallNodesInPlaneEdgeNodesAlongTangentCornersFixed)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::HEXAHEDRON_8, CUBIC_BOUNDING_BOX_MESH);
  expect_box_walls_edges_and_corners_3D(box, box.smoothing_directions());
}

TEST(MeshTopologySharpFeatures, hexBox3DWallsInOneSurface_withFeatureAngle_edgesAndCornersAsWithASidesetPerWall)
{
  const MeshTopologySharpFeaturesOfBox box(stk::topology::HEXAHEDRON_8, CUBIC_BOUNDING_BOX_MESH, false);
  expect_box_walls_edges_and_corners_3D(box, box.smoothing_directions(cosOf135Degrees));
}

} // namespace krino
