// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_ELEMENT_MEASURES_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_ELEMENT_MEASURES_HPP_

#include <Akri_FieldRef.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Types.hpp>
#include <array>
#include <cmath>
#include <vector>

namespace krino {

template<class CONTAINER>
double compute_simplex_RMS_edge_lengths(const CONTAINER & elementNodeCoords)
{
  double sum = 0.;
  for ( size_t inode = 0; inode < elementNodeCoords.size(); ++inode )
    for ( size_t jnode = inode+1; jnode < elementNodeCoords.size(); ++jnode )
      sum += (elementNodeCoords[inode] - elementNodeCoords[jnode]).length_squared();
  const unsigned numEdges = elementNodeCoords.size() * (elementNodeCoords.size()-1) / 2;
  return std::sqrt(sum/numEdges);
}

double compute_tri_volume(const std::array<stk::math::Vector2d,3> & elementNodeCoords);
double compute_tri_volume(const std::array<stk::math::Vector3d,3> & elementNodeCoords);
double compute_tri_volume(const stk::math::Vector3d * elementNodeCoords);
double compute_tet_volume(const std::array<stk::math::Vector3d,4> & elementNodeCoords);
double compute_tet_volume(const stk::math::Vector3d * elementNodeCoords);
// Signed volume of a tet, or of a 2D triangle (in the xy plane).
double compute_tri_or_tet_volume(const std::vector<stk::math::Vector3d> & elementNodeCoords);
// Volume (area in 2D) of a TRI3, TET4, or TET10 (linearized) element; other topologies throw.
double compute_element_volume(
    const stk::mesh::BulkData & mesh, stk::mesh::Entity element, const FieldRef coordsField);
stk::math::Vector3d get_side_normal(const stk::mesh::BulkData& mesh, const FieldRef coordsField, stk::mesh::Entity side);

double compute_maximum_element_size(const stk::mesh::BulkData& mesh, const stk::mesh::Selector & selector);
double compute_maximum_size_of_selected_elements_using_node(const stk::mesh::BulkData& mesh, const stk::mesh::Selector & selector, const stk::mesh::Entity node);
void compute_element_quality(const stk::mesh::BulkData & mesh, double & minEdgeLength, double & maxEdgeLength, double & minVolume, double & maxVolume);
void compute_element_volume_range(const stk::mesh::BulkData & mesh, double & minVolume, double & maxVolume);
double compute_global_average_edge_length_for_elements(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const std::vector<stk::mesh::Entity> & elementsToIntersect);
double compute_global_average_edge_length_for_selected_elements(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Selector & elementSelector);

double compute_element_volume_to_edge_ratio(stk::mesh::BulkData & mesh, stk::mesh::Entity element, const stk::mesh::Field<double> * const coords_field);

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_ELEMENT_MEASURES_HPP_
