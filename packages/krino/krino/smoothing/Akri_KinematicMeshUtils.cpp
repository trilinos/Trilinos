// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_KinematicMeshUtils.hpp>

#include <Akri_KinematicUtils.hpp>
#include <Akri_MetricTensorUtils.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_SethHillConfig.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/util/ReportHandler.hpp>

#include <cmath>
#include <functional>
#include <unordered_map>

namespace krino {

std::vector<double> compute_element_ref_sizes_from_reference(
    const stk::mesh::BulkData & mesh,
    const FieldRef referenceCoordsField,
    const std::vector<stk::mesh::Entity> & elems,
    const SmoothReference & reference)
{
  STK_ThrowRequireMsg(mesh.mesh_meta_data().spatial_dimension() == 3,
      "Element reference sizes from a reference configuration are only supported for tet4 and "
      "tet10 elements in 3D.");

  std::vector<double> elemRefSizes;
  elemRefSizes.reserve(elems.size());
  for (auto elem : elems)
  {
    STK_ThrowRequireMsg(mesh.bucket(elem).topology().base() == stk::topology::TETRAHEDRON_4,
        "Element reference sizes from a reference configuration are only supported for tet4 and "
        "tet10 elements in 3D.");
    const std::array<stk::math::Vector3d, 4> elemNodeCoords = get_tetrahedron_vector(mesh, referenceCoordsField, mesh.begin_nodes(elem));
    elemRefSizes.push_back(kinematicUtils::compute_ideal_tet4_h(elemNodeCoords, reference));
  }
  return elemRefSizes;
}

static void check_nodal_metric(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node, const unsigned spatialDim, const double * metric)
{
  STK_ThrowRequireMsg(metric::is_symmetric_positive_definite_metric(spatialDim, metric),
      "The metric at node " << mesh.identifier(node) << " is not symmetric positive definite.  The metric is "
      "a spatial_dimension*spatial_dimension matrix in row-major order; a non-symmetric metric may mean its "
      "components are in an unexpected order.");
}

static void check_supported_element(const unsigned spatialDim, const size_t numElemNodes)
{
  STK_ThrowRequireMsg(
      (spatialDim == 2 && numElemNodes == 3) || (spatialDim == 3 && numElemNodes == 4),
      "Element metric mappings are only supported for tri3 and tri6 elements in 2D and tet4 and "
      "tet10 elements in 3D.");
}

// Metric mapping of each of numElems elements from the metrics of its nodes, which
// fill_elem_nodal_metrics(e, elemNodalMetrics) gives for element e.
static std::vector<double> compute_element_metric_mappings(
    const unsigned spatialDim,
    const size_t numElems,
    const std::function<void(size_t, std::vector<const double *> &)> & fill_elem_nodal_metrics)
{
  std::vector<const double *> elemNodalMetrics;
  std::vector<double> elemMetricMapData;
  elemMetricMapData.reserve(numElems*spatialDim*spatialDim);
  for (size_t e=0; e<numElems; ++e)
  {
    elemNodalMetrics.clear();
    fill_elem_nodal_metrics(e, elemNodalMetrics);
    const std::vector<double> metricMapping = metric::compute_metric_mapping_data_from_nodal_metrics(spatialDim, elemNodalMetrics);
    elemMetricMapData.insert(elemMetricMapData.end(), metricMapping.begin(), metricMapping.end());
  }
  return elemMetricMapData;
}

std::vector<double> compute_element_metric_mappings_from_nodal_metric_field(
    const stk::mesh::BulkData & mesh,
    const FieldRef nodalMetricField,
    const std::vector<stk::mesh::Entity> & elems)
{
  STK_ThrowRequireMsg(nodalMetricField.valid() && nodalMetricField.entity_rank() == stk::topology::NODE_RANK,
      "The metric field for an anisotropic kinematic mesh objective must be a nodal field.");

  const unsigned spatialDim = mesh.mesh_meta_data().spatial_dimension();
  const unsigned metricSize = spatialDim*spatialDim;
  const auto nodalMetricData = nodalMetricField.data<double>();
  std::vector<std::vector<double>> elemNodalMetricValues;

  return compute_element_metric_mappings(spatialDim, elems.size(),
      [&](const size_t e, std::vector<const double *> & elemNodalMetrics)
      {
        const stk::mesh::Entity elem = elems[e];
        const StkMeshEntities elemVertexNodes = element_vertex_nodes(mesh, elem);
        check_supported_element(spatialDim, elemVertexNodes.size());
        elemNodalMetricValues.clear();
        for (auto node : elemVertexNodes)
        {
          STK_ThrowRequireMsg(nodalMetricField.length(node) == metricSize,
              "The metric field " << nodalMetricField.name() << " must have " << metricSize << " components at every node of the elements.");
          const auto nodalMetric = nodalMetricData.entity_values(node);
          std::vector<double> & metric = elemNodalMetricValues.emplace_back(metricSize);
          for (unsigned i=0; i<metricSize; ++i)
            metric[i] = nodalMetric(stk::mesh::ComponentIdx(i));
          check_nodal_metric(mesh, node, spatialDim, metric.data());
        }
        for (const auto & metric : elemNodalMetricValues)
          elemNodalMetrics.push_back(metric.data());
      });
}

std::vector<double> compute_element_metric_mappings_from_nodal_metrics(
    const stk::mesh::BulkData & mesh,
    const DistributedEntityVector & nodes,
    const MeshElemNodeIndices & elemNodeIndices,
    const std::vector<double> & nodalMetrics)
{
  const unsigned spatialDim = mesh.mesh_meta_data().spatial_dimension();
  const unsigned metricSize = spatialDim*spatialDim;
  STK_ThrowRequireMsg(nodalMetrics.size() == nodes.size()*metricSize,
      "Expected " << nodes.size()*metricSize << " nodal metric values (" << metricSize << " for each of the "
      << nodes.size() << " nodes), but got " << nodalMetrics.size() << ".");

  for (size_t n=0; n<nodes.size(); ++n)
    check_nodal_metric(mesh, nodes[n], spatialDim, &nodalMetrics[n*metricSize]);

  return compute_element_metric_mappings(spatialDim, elemNodeIndices.num_elements(),
      [&](const size_t e, std::vector<const double *> & elemNodalMetrics)
      {
        const ElemNodeIndices elemNodes = elemNodeIndices.element_node_indices(e);
        check_supported_element(spatialDim, elemNodes.size());
        for (const unsigned nodeIndex : elemNodes)
          elemNodalMetrics.push_back(&nodalMetrics[static_cast<size_t>(nodeIndex) * metricSize]);
      });
}


static std::vector<const double *> element_vertex_coordinates(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const stk::mesh::Entity elem)
{
  const unsigned spatialDim = mesh.mesh_meta_data().spatial_dimension();
  const StkMeshEntities elemVertexNodes = element_vertex_nodes(mesh, elem);
  STK_ThrowRequireMsg((spatialDim == 2 && elemVertexNodes.size() == 3 && mesh.bucket(elem).topology() == stk::topology::TRIANGLE_3_2D) ||
          (spatialDim == 3 && elemVertexNodes.size() == 4 && mesh.bucket(elem).topology() == stk::topology::TETRAHEDRON_4),
      "Implied metrics are only supported for tri3 elements in 2D and tet4 elements in 3D.");
  std::vector<const double *> vertexCoords;
  for (const auto node : elemVertexNodes)
    vertexCoords.push_back(field_data<double>(coordsField, node));
  return vertexCoords;
}

template <minitensor::Index DIM>
static std::vector<double> implied_metric_mapping_of_element(const std::vector<const double *> & vertexCoords)
{
  using CoordsPointers = double const * const *;
  const CoordsPointers coords = vertexCoords.data();
  minitensor::Tensor<double, DIM> D;
  if constexpr (DIM == 2)
    D = kinematicUtils::compute_anisotropic_deformation_gradient_tri3_2d(minitensor::eye<double, 2>(), coords);
  else
    D = kinematicUtils::compute_anisotropic_deformation_gradient_tet4(minitensor::eye<double, 3>(), coords);
  const minitensor::Tensor<double, DIM> metricMapping = minitensor::inverse(D);
  std::vector<double> data(DIM * DIM);
  metric::copy_tensor_to_data(metricMapping, data.data());
  return data;
}

static std::vector<double> implied_metric_mapping_of_element(const unsigned spatialDim, const std::vector<const double *> & vertexCoords)
{
  return (spatialDim == 2) ? implied_metric_mapping_of_element<2>(vertexCoords) : implied_metric_mapping_of_element<3>(vertexCoords);
}

template <minitensor::Index DIM>
static std::vector<double> log_of_metric_of_mapping(const std::vector<double> & metricMappingData)
{
  const minitensor::Tensor<double, DIM> metricMapping(metricMappingData.data());
  const minitensor::Tensor<double, DIM> logMetric = metric::apply_to_symmetric_tensor_eigenvalues<DIM>(
      minitensor::transpose(metricMapping) * metricMapping, [](const double x) { return std::log(x); });
  std::vector<double> data(DIM * DIM);
  metric::copy_tensor_to_data(logMetric, data.data());
  return data;
}

template <minitensor::Index DIM>
static void fill_exp_of_mean(const double * sumLogMetric, const double count, double * metricData)
{
  minitensor::Tensor<double, DIM> meanLogMetric(sumLogMetric);
  meanLogMetric = (1. / count) * meanLogMetric;
  metric::copy_tensor_to_data(
      metric::apply_to_symmetric_tensor_eigenvalues<DIM>(meanLogMetric, [](const double x) { return std::exp(x); }), metricData);
}

std::vector<double> compute_element_implied_metric_mappings(
    const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const std::vector<stk::mesh::Entity> & elems)
{
  const unsigned spatialDim = mesh.mesh_meta_data().spatial_dimension();
  std::vector<double> elemMetricMapData;
  elemMetricMapData.reserve(elems.size() * spatialDim * spatialDim);
  for (const auto elem : elems)
  {
    const std::vector<double> metricMapping = implied_metric_mapping_of_element(spatialDim, element_vertex_coordinates(mesh, coordsField, elem));
    elemMetricMapData.insert(elemMetricMapData.end(), metricMapping.begin(), metricMapping.end());
  }
  return elemMetricMapData;
}

std::vector<double> compute_nodal_implied_metrics(
    const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const stk::mesh::Selector & elemSelector,
    const DistributedEntityVector & nodes)
{
  const unsigned spatialDim = mesh.mesh_meta_data().spatial_dimension();
  const unsigned metricSize = spatialDim * spatialDim;
  std::unordered_map<stk::mesh::Entity, size_t> nodeIndices;
  for (size_t n = 0; n < nodes.size(); ++n)
    nodeIndices[nodes[n]] = n;

  // The sums of the logarithms of the implied metrics of the owned selected elements with each node, and their number.
  std::vector<double> sumLogMetrics(nodes.size() * metricSize, 0.);
  std::vector<double> counts(nodes.size(), 0.);
  for (const auto * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, elemSelector & mesh.mesh_meta_data().locally_owned_part()))
  {
    for (const auto elem : *bucket)
    {
      const std::vector<double> metricMapping = implied_metric_mapping_of_element(spatialDim, element_vertex_coordinates(mesh, coordsField, elem));
      const std::vector<double> logMetric = (spatialDim == 2) ? log_of_metric_of_mapping<2>(metricMapping) : log_of_metric_of_mapping<3>(metricMapping);
      for (const auto node : element_vertex_nodes(mesh, elem))
      {
        const auto iter = nodeIndices.find(node);
        if (iter == nodeIndices.end()) continue;
        for (unsigned i = 0; i < metricSize; ++i)
          sumLogMetrics[iter->second * metricSize + i] += float(logMetric[i]); // reduced order addend for parallel consistency
        counts[iter->second] += 1.;
      }
    }
  }

  // The sums at the shared nodes over the processors sharing them (exact sums of float addends, so in any order).
  std::vector<double> receivedSums(sumLogMetrics.size(), 0.);
  std::vector<double> receivedCounts(counts.size(), 0.);
  stk::CommSparse commSparse(mesh.parallel());
  std::vector<int> sharingProcs;
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        for (size_t n = 0; n < nodes.size(); ++n)
        {
          if (!mesh.bucket(nodes[n]).shared()) continue;
          mesh.comm_shared_procs(nodes[n], sharingProcs);
          for (const int proc : sharingProcs)
          {
            commSparse.send_buffer(proc).pack(mesh.identifier(nodes[n]));
            commSparse.send_buffer(proc).pack(counts[n]);
            for (unsigned i = 0; i < metricSize; ++i)
              commSparse.send_buffer(proc).pack(sumLogMetrics[n * metricSize + i]);
          }
        }
      });
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          stk::mesh::EntityId nodeId;
          double count;
          buffer.unpack(nodeId);
          buffer.unpack(count);
          std::vector<double> sumLogMetric(metricSize);
          for (auto & value : sumLogMetric) buffer.unpack(value);
          const auto iter = nodeIndices.find(mesh.get_entity(stk::topology::NODE_RANK, nodeId));
          if (iter == nodeIndices.end()) continue;
          receivedCounts[iter->second] += count;
          for (unsigned i = 0; i < metricSize; ++i)
            receivedSums[iter->second * metricSize + i] += sumLogMetric[i];
        }
      });

  std::vector<double> nodalMetrics(nodes.size() * metricSize);
  for (size_t n = 0; n < nodes.size(); ++n)
  {
    const double count = counts[n] + receivedCounts[n];
    STK_ThrowRequireMsg(count > 0., "Node " << mesh.identifier(nodes[n]) << " is in none of the selected elements.");
    for (unsigned i = 0; i < metricSize; ++i)
      sumLogMetrics[n * metricSize + i] += receivedSums[n * metricSize + i];
    if (spatialDim == 2)
      fill_exp_of_mean<2>(&sumLogMetrics[n * metricSize], count, &nodalMetrics[n * metricSize]);
    else
      fill_exp_of_mean<3>(&sumLogMetrics[n * metricSize], count, &nodalMetrics[n * metricSize]);
  }
  return nodalMetrics;
}

} // namespace krino
