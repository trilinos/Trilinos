// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_ElementMeasures.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_TopologyData.hpp>

#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <Akri_FieldRef.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Field.hpp>
#include <stk_topology/topology.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace krino {

stk::math::Vector3d get_side_normal(const stk::mesh::BulkData& mesh,
    const FieldRef coordsField,
    stk::mesh::Entity side)
{
  const auto * sideNodes = mesh.begin_nodes(side);
  const stk::topology sideTopology = mesh.bucket(side).topology();
  auto coordsData = coordsField.data<double>();
  if (sideTopology == stk::topology::TRIANGLE_3 || sideTopology == stk::topology::TRIANGLE_6)
  {
    const stk::math::Vector3d v0(coordsData.entity_values(sideNodes[0]));
    const stk::math::Vector3d v1(coordsData.entity_values(sideNodes[1]));
    const stk::math::Vector3d v2(coordsData.entity_values(sideNodes[2]));
    return Cross(v1-v0,v2-v0).unit_vector();
  }
  else if (sideTopology == stk::topology::LINE_2 || sideTopology == stk::topology::LINE_3)
  {
    const stk::math::Vector3d v0(coordsData.entity_values(sideNodes[0]), 2);
    const stk::math::Vector3d v1(coordsData.entity_values(sideNodes[1]), 2);
    return crossZ(v1-v0).unit_vector();
  }
  STK_ThrowRequireMsg(false, "Unsupported topology " << sideTopology);

  return stk::math::Vector3d::ZERO;
}

double compute_tri_volume(const std::array<stk::math::Vector3d,3> & elementNodeCoords)
{
  return 0.5*(Cross(elementNodeCoords[1]-elementNodeCoords[0], elementNodeCoords[2]-elementNodeCoords[0]).length());
}

double compute_tri_volume(const stk::math::Vector3d * elementNodeCoords)
{
  return 0.5*(Cross(elementNodeCoords[1]-elementNodeCoords[0], elementNodeCoords[2]-elementNodeCoords[0]).length());
}

double compute_tri_volume(const std::array<stk::math::Vector2d,3> & elementNodeCoords)
{
  return 0.5 * (elementNodeCoords[0][0]*(elementNodeCoords[1][1] - elementNodeCoords[2][1]) +
      elementNodeCoords[1][0]*(elementNodeCoords[2][1] - elementNodeCoords[0][1]) +
      elementNodeCoords[2][0]*(elementNodeCoords[0][1] - elementNodeCoords[1][1]));
}

double compute_tet_volume(const std::array<stk::math::Vector3d,4> & elementNodeCoords)
{
  return Dot(elementNodeCoords[3]-elementNodeCoords[0],Cross(elementNodeCoords[1]-elementNodeCoords[0], elementNodeCoords[2]-elementNodeCoords[0]))/6.0;
}

double compute_tet_volume(const stk::math::Vector3d * elementNodeCoords)
{
  return Dot(elementNodeCoords[3]-elementNodeCoords[0],Cross(elementNodeCoords[1]-elementNodeCoords[0], elementNodeCoords[2]-elementNodeCoords[0]))/6.0;
}

// Signed, so that an inverted 2D triangle has a negative volume, as an inverted tet does.
static double compute_tri_2d_element_volume(const std::array<stk::math::Vector3d,3> & elementNodeCoords)
{
  const stk::math::Vector3d edge1 = elementNodeCoords[1]-elementNodeCoords[0];
  const stk::math::Vector3d edge2 = elementNodeCoords[2]-elementNodeCoords[0];
  return 0.5*(edge1[0]*edge2[1] - edge1[1]*edge2[0]);
}

double compute_tri_or_tet_volume(const std::vector<stk::math::Vector3d> & elementNodeCoords)
{
  STK_ThrowAssert(elementNodeCoords.size() == 4 || elementNodeCoords.size() == 3);
  if (elementNodeCoords.size() == 4)
    return compute_tet_volume({{elementNodeCoords[0],elementNodeCoords[1],elementNodeCoords[2],elementNodeCoords[3]}});
  return compute_tri_2d_element_volume({{elementNodeCoords[0],elementNodeCoords[1],elementNodeCoords[2]}});
}

static double compute_subtet_volume(const std::array<stk::math::Vector3d,10> & elementNodeCoords, const std::array<int,4> & subTetNodes)
{
  const stk::math::Vector3d & coord0 = elementNodeCoords[subTetNodes[0]];
  return Dot(elementNodeCoords[subTetNodes[3]]-coord0,Cross(elementNodeCoords[subTetNodes[1]]-coord0, elementNodeCoords[subTetNodes[2]]-coord0))/6.0;
}

static double compute_linearized_tet10_volume(const std::array<stk::math::Vector3d,10> & elementNodeCoords)
{
  return compute_subtet_volume(elementNodeCoords, {{0,4,6,7}}) +
         compute_subtet_volume(elementNodeCoords, {{4,1,5,8}}) +
         compute_subtet_volume(elementNodeCoords, {{6,5,2,9}}) +
         compute_subtet_volume(elementNodeCoords, {{7,8,9,3}}) +
         compute_subtet_volume(elementNodeCoords, {{6,7,4,8}}) +
         compute_subtet_volume(elementNodeCoords, {{6,9,7,8}}) +
         compute_subtet_volume(elementNodeCoords, {{6,5,9,8}}) +
         compute_subtet_volume(elementNodeCoords, {{6,4,5,8}});
}

double compute_element_volume(
    const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField)
{
  stk::topology elemTopology = mesh.bucket(element).topology();

  if (elemTopology == stk::topology::TETRAHEDRON_4)
  {
    const auto elementNodeCoords = gather_tet_coordinates(mesh, element, coordsField);
    return compute_tet_volume(elementNodeCoords);
  }
  else if (elemTopology == stk::topology::TETRAHEDRON_10)
  {
    const auto elementNodeCoords = gather_tet10_coordinates(mesh, element, coordsField);
    return compute_linearized_tet10_volume(elementNodeCoords);
  }

  STK_ThrowRequireMsg(elemTopology == stk::topology::TRIANGLE_3_2D,
      "Topology " << elemTopology << " not supported in compute_element_volume.");
  const auto elementNodeCoords = gather_tri_coordinates(mesh, element, coordsField);
  return compute_tri_2d_element_volume(elementNodeCoords);
}

static void update_min_max_values(const double currentValue, double & minValue, double & maxValue)
{
  minValue = std::min(minValue, currentValue);
  maxValue = std::max(maxValue, currentValue);
}

template<class CONTAINER>
void update_min_max_edge_lengths_squared(const CONTAINER & elementNodeCoords, double & minEdgeLengthSqr, double & maxEdgeLengthSqr)
{
  for ( size_t inode = 0; inode < elementNodeCoords.size(); ++inode )
    for ( size_t jnode = inode+1; jnode < elementNodeCoords.size(); ++jnode )
      update_min_max_values((elementNodeCoords[inode] - elementNodeCoords[jnode]).length_squared(), minEdgeLengthSqr, maxEdgeLengthSqr);
}

template<class CONTAINER>
void update_max_edge_lengths_squared(const CONTAINER & elementNodeCoords, double & maxEdgeLengthSqr)
{
  // This is a little strange for non-simplex elements since it goes from each node to every other node
  for ( size_t inode = 0; inode < elementNodeCoords.size(); ++inode )
    for ( size_t jnode = inode+1; jnode < elementNodeCoords.size(); ++jnode )
      maxEdgeLengthSqr = std::max(maxEdgeLengthSqr, (elementNodeCoords[inode] - elementNodeCoords[jnode]).length_squared());
}

//--------------------------------------------------------------------------------

double
compute_maximum_element_size(const stk::mesh::BulkData& mesh, const stk::mesh::Selector & selector)
{
  const unsigned ndim = mesh.mesh_meta_data().spatial_dimension();
  double max_sqr_edge_length = 0.0;

  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());

  stk::mesh::Selector locally_owned_selector = selector & mesh.mesh_meta_data().locally_owned_part();

  const stk::mesh::BucketVector & buckets = mesh.get_buckets( stk::topology::ELEMENT_RANK, locally_owned_selector );
  std::vector<stk::math::Vector3d> elementNodeCoords;

  for ( auto && bucket : buckets )
  {
    for ( auto && elem : *bucket )
    {
      fill_element_node_coordinates(mesh, elem, coordsField, ndim, elementNodeCoords);
      update_max_edge_lengths_squared(elementNodeCoords, max_sqr_edge_length);
    }
  }

  const double local_max = max_sqr_edge_length;
  stk::all_reduce_max(mesh.parallel(), &local_max, &max_sqr_edge_length, 1);

  return std::sqrt(max_sqr_edge_length);
}

double
compute_maximum_size_of_selected_elements_using_node(const stk::mesh::BulkData& mesh, const stk::mesh::Selector & selector, const stk::mesh::Entity node)
{
  const unsigned ndim = mesh.mesh_meta_data().spatial_dimension();
  double maxSqrEdgeLength = 0.0;

  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());

  std::vector<stk::math::Vector3d> elementNodeCoords;

  for (auto && element : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
  {
    if (selector(mesh.bucket(element)))
    {
      fill_element_node_coordinates(mesh, element, coordsField, ndim, elementNodeCoords);
      update_max_edge_lengths_squared(elementNodeCoords, maxSqrEdgeLength);
    }
  }

  return std::sqrt(maxSqrEdgeLength);
}

//--------------------------------------------------------------------------------

void compute_element_volume_range(const stk::mesh::BulkData & mesh, double & minVolume, double & maxVolume)
{
  minVolume = std::numeric_limits<double>::max();
  maxVolume = std::numeric_limits<double>::lowest();

  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());

  stk::mesh::Selector locally_owned_selector = mesh.mesh_meta_data().locally_owned_part();

  const stk::mesh::BucketVector & buckets = mesh.get_buckets( stk::topology::ELEMENT_RANK, locally_owned_selector );

  for ( auto && bucket : buckets )
  {
    stk::topology elem_topology = bucket->topology();

    for ( auto && elem : *bucket )
    {
      if (elem_topology == stk::topology::TETRAHEDRON_4)
      {
        const auto elementNodeCoords = gather_tet_coordinates(mesh, elem, coordsField);
        update_min_max_values(compute_tet_volume(elementNodeCoords), minVolume, maxVolume);
      }
      else if (elem_topology == stk::topology::TETRAHEDRON_10)
      {
        const auto elementNodeCoords = gather_tet10_coordinates(mesh, elem, coordsField);
        update_min_max_values(compute_linearized_tet10_volume(elementNodeCoords), minVolume, maxVolume);
      }
      else if (elem_topology == stk::topology::TRIANGLE_3_2D)
      {
        const auto elementNodeCoords = gather_tri_coordinates(mesh, elem, coordsField);
        update_min_max_values(compute_tri_2d_element_volume(elementNodeCoords), minVolume, maxVolume);
      }
      else
      {
        STK_ThrowErrorMsg("Topology " << elem_topology << " not supported in compute_element_volume_range.");
      }
    }
  }

  const double localMinVolume = minVolume;
  stk::all_reduce_min(mesh.parallel(), &localMinVolume, &minVolume, 1);
  const double localMaxVolume = maxVolume;
  stk::all_reduce_max(mesh.parallel(), &localMaxVolume, &maxVolume, 1);
}

void compute_element_quality(const stk::mesh::BulkData & mesh, double & minEdgeLength, double & maxEdgeLength, double & minVolume, double & maxVolume)
{
  double minEdgeLengthSqr = std::numeric_limits<double>::max();
  double maxEdgeLengthSqr = 0.;
  minVolume = std::numeric_limits<double>::max();
  maxVolume = std::numeric_limits<double>::lowest();

  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());

  stk::mesh::Selector locally_owned_selector = mesh.mesh_meta_data().locally_owned_part();

  const stk::mesh::BucketVector & buckets = mesh.get_buckets( stk::topology::ELEMENT_RANK, locally_owned_selector );

  for ( auto && bucket : buckets )
  {
    stk::topology elem_topology = bucket->topology();

    for ( auto && elem : *bucket )
    {
      if (elem_topology == stk::topology::TETRAHEDRON_4)
      {
        const auto elementNodeCoords = gather_tet_coordinates(mesh, elem, coordsField);
        update_min_max_values(compute_tet_volume(elementNodeCoords), minVolume, maxVolume);
        update_min_max_edge_lengths_squared(elementNodeCoords, minEdgeLengthSqr, maxEdgeLengthSqr);
      }
      else if (elem_topology == stk::topology::TRIANGLE_3_2D)
      {
        const auto elementNodeCoords = gather_tri_coordinates(mesh, elem, coordsField);
        update_min_max_values(compute_tri_2d_element_volume(elementNodeCoords), minVolume, maxVolume);
        update_min_max_edge_lengths_squared(elementNodeCoords, minEdgeLengthSqr, maxEdgeLengthSqr);
      }
      else
      {
        STK_ThrowErrorMsg("Topology " << elem_topology << " not supported in compute_element_quality.");
      }
    }
  }

  const double localMinEdgeLength = std::sqrt(minEdgeLengthSqr);
  stk::all_reduce_min(mesh.parallel(), &localMinEdgeLength, &minEdgeLength, 1);
  const double localMaxEdgeLength = std::sqrt(maxEdgeLengthSqr);
  stk::all_reduce_max(mesh.parallel(), &localMaxEdgeLength, &maxEdgeLength, 1);
  const double localMinVolume = minVolume;
  stk::all_reduce_min(mesh.parallel(), &localMinVolume, &minVolume, 1);
  const double localMaxVolume = maxVolume;
  stk::all_reduce_max(mesh.parallel(), &localMaxVolume, &maxVolume, 1);
}

static double element_L1_average_edge_length(const stk::topology elemTopology, const std::vector<stk::math::Vector3d> & elementNodeCoords)
{
  const unsigned numEdges = elemTopology.num_edges();

  double sumEdgeLengths = 0.0;
  for ( unsigned edge = 0; edge < numEdges; edge++ )
  {
    const NodeOrdinals lnn = get_edge_node_ordinals(elemTopology, edge);
    sumEdgeLengths += (elementNodeCoords[lnn[0]] - elementNodeCoords[lnn[1]]).length();
  }

  return sumEdgeLengths/numEdges;
}

double compute_global_average_edge_length_for_elements(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const std::vector<stk::mesh::Entity> & elementsToIntersect)
{
  std::vector<stk::math::Vector3d> elementNodeCoords;

  double sumAvgEdgeLengths = 0.0;
  for ( auto && elem : elementsToIntersect )
  {
    fill_element_node_coordinates(mesh, elem, coordsField, elementNodeCoords);
    sumAvgEdgeLengths += element_L1_average_edge_length(mesh.bucket(elem).topology(), elementNodeCoords);
  }


  std::array<double,2> localSum = {sumAvgEdgeLengths, 1.0*elementsToIntersect.size()};
  std::array<double,2> globalSum;

  stk::all_reduce_sum(mesh.parallel(), localSum.data(), globalSum.data(), localSum.size());

  const double avgElemSize = ( globalSum[1] != 0.0 ) ? globalSum[0]/globalSum[1] : 0.0;

  return avgElemSize;
}

double compute_global_average_edge_length_for_selected_elements(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Selector & elementSelector)
{
  std::vector< stk::mesh::Entity> elems;
  stk::mesh::get_selected_entities( elementSelector, mesh.buckets( stk::topology::ELEMENT_RANK ), elems, false );

  return compute_global_average_edge_length_for_elements(mesh, coordsField, elems);
}

//--------------------------------------------------------------------------------

double
compute_element_volume_to_edge_ratio(stk::mesh::BulkData & mesh, stk::mesh::Entity element, const stk::mesh::Field<double> * const coordsField)
{
  stk::topology elem_topology = mesh.bucket(element).topology();
  if (elem_topology == stk::topology::TETRAHEDRON_4)
  {
    const std::array<stk::math::Vector3d,4> nodes = gather_tet_coordinates(mesh, element, coordsField);
    const double vol = compute_tet_volume(nodes);
    const double edge_rms = compute_simplex_RMS_edge_lengths(nodes);
    return vol/(edge_rms*edge_rms*edge_rms);
  }
  STK_ThrowErrorMsg("Topology " << elem_topology << " not supported in compute_element_volume_to_edge_ratio.");
  return 0.; // unreachable; STK_ThrowErrorMsg does not return
}

} // namespace krino
