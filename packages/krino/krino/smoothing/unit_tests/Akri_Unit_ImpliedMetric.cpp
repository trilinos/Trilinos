// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <cmath>
#include <map>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_KinematicMeshUtils.hpp>
#include <Akri_KinematicObjectives.hpp>
#include <Akri_KinematicUtils.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_MetricTensorUtils.hpp>
#include <Akri_Objective_KinematicMesh.hpp>
#include <Akri_Optimize.hpp>
#include <Akri_SmoothMesh.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_StkMeshFixture.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/MetaData.hpp>

namespace krino {

namespace {

// The squared length of a vector in the metric of a metric mapping (row-major, dim*dim): |F_M v|^2.
double implied_metric_length_squared(const unsigned dim, const double * metricMapping, const stk::math::Vector3d & v)
{
  double lengthSquared = 0.;
  for (unsigned r = 0; r < dim; ++r)
  {
    double component = 0.;
    for (unsigned c = 0; c < dim; ++c) component += metricMapping[r * dim + c] * v[c];
    lengthSquared += component * component;
  }
  return lengthSquared;
}

std::vector<stk::mesh::Entity> owned_elements(const stk::mesh::BulkData & mesh)
{
  std::vector<stk::mesh::Entity> elems;
  stk::mesh::get_entities(mesh, stk::topology::ELEMENT_RANK, mesh.mesh_meta_data().locally_owned_part(), elems);
  return elems;
}

CoordinatesFieldRef coordinates_field_of(const stk::mesh::BulkData & mesh)
{
  return CoordinatesFieldRef(mesh.mesh_meta_data().coordinate_field(), mesh.mesh_meta_data().spatial_dimension());
}

template <class MESHSPEC>
void expect_every_edge_has_the_same_implied_metric_length(const stk::mesh::BulkData & mesh, const MESHSPEC & meshSpec)
{
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  const std::vector<double> mappings = compute_element_implied_metric_mappings(mesh, coordinates_field_of(mesh), owned_elements(mesh));
  ASSERT_EQ(dim * dim, mappings.size());
  std::vector<stk::math::Vector3d> x;
  for (const auto & loc : meshSpec.nodeLocs) x.emplace_back(loc[0], loc[1], (dim == 3) ? loc[2] : 0.);
  const double firstEdge = implied_metric_length_squared(dim, mappings.data(), x[1] - x[0]);
  for (size_t i = 0; i < x.size(); ++i)
    for (size_t j = i + 1; j < x.size(); ++j)
      EXPECT_NEAR(firstEdge, implied_metric_length_squared(dim, mappings.data(), x[j] - x[i]), 1.e-12 * firstEdge) << i << " " << j;
}

}

class ImpliedMetricOfRightTet : public StkMeshTetFixture
{
protected:
  RightTet meshSpec;
};

TEST_F(ImpliedMetricOfRightTet, everyEdgeHasTheSameImpliedMetricLength)
{
  if (stk::parallel_machine_size(mComm) == 1)
  {
    build_mesh_from_spec(meshSpec);
    expect_every_edge_has_the_same_implied_metric_length(mMesh, meshSpec);
  }
}

class ImpliedMetricOfRegularTet : public StkMeshTetFixture
{
protected:
  RegularTet meshSpec;
};

TEST_F(ImpliedMetricOfRegularTet, isAMultipleOfTheIdentity)
{
  if (stk::parallel_machine_size(mComm) == 1)
  {
    build_mesh_from_spec(meshSpec);
    const std::vector<double> mapping = compute_element_implied_metric_mappings(mMesh, coordinates_field_of(mMesh), owned_elements(mMesh));
    const minitensor::Tensor<double, 3> Fm(mapping.data());
    const minitensor::Tensor<double, 3> M = minitensor::transpose(Fm) * Fm;
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c)
        EXPECT_NEAR((r == c) ? M(0, 0) : 0., M(r, c), 1.e-12 * M(0, 0)) << r << " " << c;
  }
}

class ImpliedMetricOfRightTri : public StkMeshTriFixture
{
protected:
  RightTri meshSpec;
};

TEST_F(ImpliedMetricOfRightTri, everyEdgeHasTheSameImpliedMetricLength)
{
  if (stk::parallel_machine_size(mComm) == 1)
  {
    build_mesh_from_spec(meshSpec);
    expect_every_edge_has_the_same_implied_metric_length(mMesh, meshSpec);
  }
}

// The four right tets around the z axis, spread over the processors, with aura.
class ImpliedMetricOfFourRightTets : public StkMeshTetFixture
{
protected:
  void build()
  {
    set_valid_proc_sizes_for_test({1, 2, 4});
    if (is_valid_proc_size_for_test()) build_mesh_from_spec(meshSpec, {{2, {0, 0, 1, 1}}, {4, {0, 1, 2, 3}}});
  }

  FourRightTets meshSpec;
};

// Each element's own implied metric makes its current shape its ideal, so smoothing with it moves nothing.
TEST_F(ImpliedMetricOfFourRightTets, smoothingWithTheElementsImpliedMetrics_meshUnchanged)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const std::shared_ptr<KinematicElementObjective> model = make_simplified_seth_hill_objective();
  KinematicAnisotropicMeshObjective objective(mMesh, coordinates_field_of(mMesh), mMesh.mesh_meta_data().universal_part(), *model);
  objective.set_element_metric_map_data(compute_element_implied_metric_mappings(mMesh, coordinates_field_of(mMesh), objective.get_owned_elements()));
  smooth_mesh_by_optimization(mMesh, coordinates_field_of(mMesh), build_lbgfs_optimizer_with_parameters<OptimizerFunction>(), objective);
  for (size_t i = 0; i < meshSpec.nodeLocs.size(); ++i)
    if (is_node_present_on_proc(i))
    {
      const stk::math::Vector3d x = get_vector_field(mMesh, coordinates_field_of(mMesh), get_assigned_node_for_index(i), 3);
      EXPECT_NEAR(0., (x - meshSpec.nodeLocs[i]).length(), 1.e-12) << "node " << i;
    }
}

// The nodal implied metric is the log-Euclidean mean of the implied metrics of the node's elements (all present here
// through the aura), whichever processors own them.
TEST_F(ImpliedMetricOfFourRightTets, nodalImpliedMetrics_logEuclideanMeanOfTheNodesElements)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::mesh::Selector elemSelector = mMesh.mesh_meta_data().universal_part();
  const DistributedEntityVector nodes = get_sorted_owned_nodes_and_unowned_shared_nodes(mMesh, elemSelector);
  const std::vector<double> nodalMetrics = compute_nodal_implied_metrics(mMesh, coordinates_field_of(mMesh), elemSelector, nodes);
  ASSERT_EQ(9 * nodes.size(), nodalMetrics.size());

  std::vector<stk::mesh::Entity> localElems;
  stk::mesh::get_entities(mMesh, stk::topology::ELEMENT_RANK, localElems);
  const std::vector<double> mappings = compute_element_implied_metric_mappings(mMesh, coordinates_field_of(mMesh), localElems);
  std::map<stk::mesh::Entity, std::vector<std::array<double, 9>>> metricsOfNode;
  for (size_t e = 0; e < localElems.size(); ++e)
  {
    const minitensor::Tensor<double, 3> Fm(&mappings[9 * e]);
    for (const auto node : StkMeshEntities{mMesh.begin_nodes(localElems[e]), mMesh.end_nodes(localElems[e])})
      metricsOfNode[node].push_back(metric::to_array(minitensor::transpose(Fm) * Fm));
  }
  for (size_t n = 0; n < nodes.size(); ++n)
  {
    std::vector<const double *> metrics;
    for (const auto & m : metricsOfNode[nodes[n]]) metrics.push_back(m.data());
    const minitensor::Tensor<double, 3> expected = metric::log_euclidean_mean_of_metrics<3>(metrics);
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c)
        EXPECT_NEAR(expected(r, c), nodalMetrics[9 * n + 3 * r + c], 1.e-6 * std::abs(expected(0, 0))) << "node " << mMesh.identifier(nodes[n]);
  }
}

}
