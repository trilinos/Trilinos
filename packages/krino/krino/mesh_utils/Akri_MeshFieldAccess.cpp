// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshFieldAccess.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshDebug.hpp>

#include <stk_math/StkVector.hpp>
#include <Akri_FieldRef.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_topology/topology.hpp>
#include <array>
#include <vector>

namespace krino {

double & get_scalar_field(const stk::mesh::BulkData& mesh, const FieldRef field, const stk::mesh::Entity entity)
{
  STK_ThrowRequireMsg(field.valid(), "Invalid field: " << field.name());
  STK_ThrowRequireMsg(has_field_data(field, entity), "Field: " << field.name() << " not present on " << debug_entity_1line(mesh, entity));
  // entity_values(entity)() returns a genuine scalar reference (no pointer(), no striding),
  // so callers can read-modify-write the scalar in place.
  return field.data<double, stk::mesh::ReadWrite>().entity_values(entity)();
}

stk::math::Vector3d get_vector_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity)
{
  STK_ThrowRequireMsg(vecField.valid(), "Invalid field: " << vecField.name());
  STK_ThrowRequireMsg(has_field_data(vecField, entity), "Field: " << vecField.name() << " not present on " << debug_entity_1line(mesh, entity));
  return stk::math::Vector3d(vecField.data<double>().entity_values(entity));
}

stk::math::Vector3d get_vector_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity, const unsigned vecLen)
{
  STK_ThrowRequireMsg(vecField.valid(), "Invalid field: " << vecField.name());
  STK_ThrowRequireMsg(has_field_data(vecField, entity), "Field: " << vecField.name() << " not present on " << debug_entity_1line(mesh, entity));
  return stk::math::Vector3d(vecField.data<double>().entity_values(entity), vecLen);
}

void fill_vector_from_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity, stk::math::Vector3d & vec)
{
  vec = get_vector_field(mesh, vecField, entity);
}

void fill_vector_from_field(const stk::mesh::BulkData& mesh, const FieldRef vecField, const stk::mesh::Entity entity, const unsigned vecLen, stk::math::Vector3d & vec)
{
  STK_ThrowAssert(3 >= vecLen);
  vec = get_vector_field(mesh, vecField, entity, vecLen);
}

template <class CONTAINER>
class ContainerResizer
{
public:
  ContainerResizer(CONTAINER & container) : myContainer(container) {}
  void resize(size_t size) { myContainer.resize(size); }
private:
  CONTAINER & myContainer;
};

template <class T, size_t SIZE>
class ContainerResizer<std::array<T, SIZE>>
{
public:
  ContainerResizer(std::array<T, SIZE> & container) : myContainer(container) {}
  void resize(size_t size) { STK_ThrowRequire(SIZE == size); }
private:
  std::array<T, SIZE> & myContainer;
};

template <class CONTAINER>
void resize_container(CONTAINER & container, size_t size)
{
  ContainerResizer<CONTAINER> resizer(container);
  resizer.resize(size);
}

//--------------------------------------------------------------------------------

template<int DIM, class CONTAINER>
void fill_element_node_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField, CONTAINER & elementNodeCoords)
{
  StkMeshEntities elementNodes{mesh.begin_nodes(element), mesh.end_nodes(element)};
  resize_container(elementNodeCoords, elementNodes.size());
  auto coordsData = coordsField.data<double>();
  for (size_t n=0; n<elementNodeCoords.size(); ++n)
  {
    auto coords = coordsData.entity_values(elementNodes[n]);
    for ( int d = 0; d < DIM; ++d )
      elementNodeCoords[n][d] = coords(stk::mesh::ComponentIdx(d));
  }
}

void fill_element_node_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField, const int dim, std::vector<stk::math::Vector3d> & elementNodeCoords)
{
  STK_ThrowAssert(dim == 3 || dim == 2);
  if (dim == 2)
    fill_element_node_coordinates<2>(mesh, element, coordsField, elementNodeCoords);
  else
    fill_element_node_coordinates<3>(mesh, element, coordsField, elementNodeCoords);
}

void fill_element_node_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField, std::vector<stk::math::Vector3d> & elementNodeCoords)
{
  const StkMeshEntities elemNodes{mesh.begin_nodes(element), mesh.end_nodes(element)};
  fill_node_locations(mesh.mesh_meta_data().spatial_dimension(), coordsField, elemNodes, elementNodeCoords);
}

std::array<stk::math::Vector3d,4> gather_tet_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField)
{
  STK_ThrowAssert(mesh.bucket(element).topology() == stk::topology::TETRAHEDRON_4);
  std::array<stk::math::Vector3d,4> elementNodeCoords;
  fill_element_node_coordinates<3>(mesh, element, coordsField, elementNodeCoords);
  return elementNodeCoords;
}

std::array<stk::math::Vector3d,10> gather_tet10_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField)
{
  STK_ThrowAssert(mesh.bucket(element).topology() == stk::topology::TETRAHEDRON_10);
  std::array<stk::math::Vector3d,10> elementNodeCoords;
  fill_element_node_coordinates<3>(mesh, element, coordsField, elementNodeCoords);
  return elementNodeCoords;
}

std::array<stk::math::Vector3d,3> gather_tri_coordinates(const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField)
{
  STK_ThrowAssert(mesh.bucket(element).topology() == stk::topology::TRIANGLE_3_2D);
  std::array<stk::math::Vector3d,3> elementNodeCoords;
  fill_element_node_coordinates<2>(mesh, element, coordsField, elementNodeCoords);
  return elementNodeCoords;
}

} // namespace krino
