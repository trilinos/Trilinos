// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_MESH_FIELD_ACCESS_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_MESH_FIELD_ACCESS_HPP_

#include <Akri_FieldRef.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/Types.hpp>
#include <array>
#include <vector>

namespace krino {

void fill_vector_from_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity, stk::math::Vector3d & vec);
void fill_vector_from_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity, const unsigned vecLen, stk::math::Vector3d & vec);

template <size_t NNODES>
std::array<stk::math::Vector3d,NNODES> get_nodes_vector(const stk::mesh::BulkData & mesh, const FieldRef vecField, const std::array<stk::mesh::Entity, NNODES> & nodes, const int dim)
{
  std::array<stk::math::Vector3d,NNODES> nodesVec;
  for (size_t n=0; n<NNODES; ++n)
    fill_vector_from_field(mesh, vecField, nodes[n], dim, nodesVec[n]);
  return nodesVec;
}

template <typename NodeContainer>
std::array<stk::math::Vector3d,3> get_triangle_vector(const stk::mesh::BulkData & mesh, const FieldRef vecField, const NodeContainer & triangleNodes)
{
  return {{ get_vector_field(mesh, vecField, triangleNodes[0]), get_vector_field(mesh, vecField, triangleNodes[1]), get_vector_field(mesh, vecField, triangleNodes[2]) }};
}

template <typename NodeContainer>
std::array<stk::math::Vector3d,3> get_triangle_vector(const stk::mesh::BulkData & mesh, const FieldRef vecField, const NodeContainer & triangleNodes, const int dim)
{
  return {{ get_vector_field(mesh, vecField, triangleNodes[0], dim), get_vector_field(mesh, vecField, triangleNodes[1], dim), get_vector_field(mesh, vecField, triangleNodes[2], dim) }};
}

template <typename NodeContainer>
std::array<double,3> get_triangle_scalar(const stk::mesh::BulkData & mesh, const FieldRef field, const NodeContainer & triangleNodes)
{
  return {{ get_scalar_field(mesh, field, triangleNodes[0]), get_scalar_field(mesh, field, triangleNodes[1]), get_scalar_field(mesh, field, triangleNodes[2]) }};
}

template <typename NodeContainer>
std::array<stk::math::Vector3d,4> get_tetrahedron_vector(const stk::mesh::BulkData & mesh, const FieldRef vecField, const NodeContainer & tetNodes)
{
  return {{ get_vector_field(mesh, vecField, tetNodes[0]), get_vector_field(mesh, vecField, tetNodes[1]), get_vector_field(mesh, vecField, tetNodes[2]), get_vector_field(mesh, vecField, tetNodes[3]) }};
}

template <typename NodeContainer>
std::array<double,4> get_tetrahedron_scalar(const stk::mesh::BulkData & mesh, const FieldRef field, const NodeContainer & tetNodes)
{
  return {{ get_scalar_field(mesh, field, tetNodes[0]), get_scalar_field(mesh, field, tetNodes[1]), get_scalar_field(mesh, field, tetNodes[2]), get_scalar_field(mesh, field, tetNodes[3]) }};
}

double & get_scalar_field(const stk::mesh::BulkData& mesh, const FieldRef field, const stk::mesh::Entity entity);
stk::math::Vector3d get_vector_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity);
stk::math::Vector3d get_vector_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity, const unsigned vecLen);

std::array<stk::math::Vector3d,4> gather_tet_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField);
std::array<stk::math::Vector3d,10> gather_tet10_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField);
std::array<stk::math::Vector3d,3> gather_tri_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField);
void fill_element_node_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField, std::vector<stk::math::Vector3d> & elementNodeCoords);
void fill_element_node_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField, const int dim, std::vector<stk::math::Vector3d> & elementNodeCoords);

template <typename NODECONTAINER>
void fill_node_locations(const int dim, const FieldRef coordsField, const NODECONTAINER & nodes, std::vector<stk::math::Vector3d> & nodeLocations)
{
  nodeLocations.clear();
  auto coordsData = coordsField.data<double>();
  for (auto node : nodes)
  {
    nodeLocations.emplace_back(coordsData.entity_values(node), dim);
  }
}

template <typename NODECONTAINER>
std::vector<stk::math::Vector3d> get_node_locations(const int dim, const FieldRef coordsField, const NODECONTAINER & nodes)
{
  std::vector<stk::math::Vector3d> nodeLocations;
  nodeLocations.reserve(nodes.size());
  fill_node_locations(dim, coordsField, nodes, nodeLocations);
  return nodeLocations;
}

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_MESH_FIELD_ACCESS_HPP_
