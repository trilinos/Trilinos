// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MoveNodesToTargets.hpp>

#include <algorithm>
#include <memory>
#include <unordered_set>

#include <Akri_AllReduce.hpp>
#include <Akri_KinematicMeshUtils.hpp>
#include <Akri_KinematicObjectives.hpp>
#include <Akri_MeshCommunication.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_Objective_KinematicMesh.hpp>
#include <Akri_ParallelErrorMessage.hpp>
#include <Akri_SmoothMesh.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <stk_mesh/base/EntityLess.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <stk_util/util/ReportHandler.hpp>

namespace krino {

namespace {


// Whether an owned node is one of the owned nodes, sorted as the objective sorts them (without asserting that it is, as
// get_index_of_node_in_sorted_owned_or_shared_nodes does, which would throw on one processor alone).
bool is_owned_node_of(const stk::mesh::BulkData & mesh, const DistributedEntityVector & nodes, const stk::mesh::Entity node)
{
  return std::binary_search(nodes.begin_local(), nodes.end_local(), node, stk::mesh::EntityLess(mesh));
}

// Collective.  Reports the targets that are not owned by this processor, given twice, or (with the objective's nodes)
// not a node of the selected elements, on every processor together, so that a caller's mistake on some processors
// does not leave the others waiting in a communication.
void check_targets(const stk::mesh::BulkData & mesh,
    const std::vector<NodeTarget> & ownedTargets,
    const DistributedEntityVector * objectiveNodes)
{
  ParallelErrorMessage errors(mesh.parallel());
  std::unordered_set<stk::mesh::Entity> given;
  for (const NodeTarget & target : ownedTargets)
  {
    const stk::mesh::EntityId id = mesh.is_valid(target.node) ? mesh.identifier(target.node) : 0;
    if (!mesh.is_valid(target.node) || !mesh.bucket(target.node).owned())
      errors << "Target node " << id << " is not owned by processor " << mesh.parallel_rank() << ".\n";
    else if (!given.insert(target.node).second)
      errors << "Target node " << id << " is given twice.\n";
    else if (objectiveNodes && !is_owned_node_of(mesh, *objectiveNodes, target.node))
      errors << "Target node " << id << " is not a node of the selected elements.\n";
  }
  errors.require_empty("Invalid targets for moving nodes to targets:");
}

// The owned or shared target nodes on this processor, of targets known to be owned here (check_targets).
std::unordered_set<stk::mesh::Entity> owned_or_shared_target_nodes(const stk::mesh::BulkData & mesh,
    const std::vector<NodeTarget> & ownedTargets)
{
  std::unordered_set<stk::mesh::Entity> targetNodes;
  for (const NodeTarget & target : ownedTargets)
    targetNodes.insert(target.node);
  stk::CommSparse commSparse(mesh.parallel());
  std::vector<int> sharingProcs;
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        for (const NodeTarget & target : ownedTargets)
        {
          if (!mesh.bucket(target.node).shared()) continue;
          mesh.comm_shared_procs(target.node, sharingProcs);
          for (const int proc : sharingProcs)
            commSparse.send_buffer(proc).pack(mesh.identifier(target.node));
        }
      });
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          stk::mesh::EntityId nodeId;
          buffer.unpack(nodeId);
          targetNodes.insert(mesh.get_entity(stk::topology::NODE_RANK, nodeId));
        }
      });
  return targetNodes;
}

// The targets still pushed: those not yet on their targets.
std::vector<NodeTarget> targets_still_pushed(const std::vector<NodeTarget> & ownedTargets,
    const std::vector<double> & distancePushed,
    const std::vector<double> & distanceToTarget)
{
  std::vector<NodeTarget> pushed;
  for (size_t i = 0; i < ownedTargets.size(); ++i)
    if (distancePushed[i] < distanceToTarget[i]) pushed.push_back(ownedTargets[i]);
  return pushed;
}

// Each target node still pushed (distancePushedBefore short of its target) moved to the distance distancePushed along the
// straight path from its start to its target (exactly onto its target at the end of its path), and the coordinates
// synchronized.  The tangent ones stay where the smoothing put them.
void push_target_nodes(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const std::vector<NodeTarget> & ownedTargets,
    const std::vector<stk::math::Vector3d> & starts,
    const std::vector<double> & distanceToTarget,
    const std::vector<double> & distancePushedBefore,
    const std::vector<double> & distancePushed)
{
  const unsigned dim = coordsField.dim();
  for (size_t i = 0; i < ownedTargets.size(); ++i)
  {
    if (!(distancePushedBefore[i] < distanceToTarget[i])) continue;
    const stk::math::Vector3d x = (distancePushed[i] < distanceToTarget[i]) ?
        starts[i] + (distancePushed[i] / distanceToTarget[i]) * (ownedTargets[i].target - starts[i]) :
        ownedTargets[i].target;
    double * coords = field_data<double>(coordsField, ownedTargets[i].node);
    for (unsigned j = 0; j < dim; ++j) coords[j] = x[j];
  }
  parallel_sync_fields(mesh, std::vector<const stk::mesh::FieldBase *>{&coordsField.field()});
}

std::vector<double> fractions_pushed(const std::vector<double> & distancePushed, const std::vector<double> & distanceToTarget)
{
  std::vector<double> fractions(distanceToTarget.size(), 1.);
  for (size_t i = 0; i < distanceToTarget.size(); ++i)
    if (distancePushed[i] < distanceToTarget[i]) fractions[i] = distancePushed[i] / distanceToTarget[i];
  return fractions;
}

// The nodes put back where they were (owned and shared ones), and the coordinates synchronized (to the aura).
void restore_node_locations(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const DistributedEntityVector & nodes,
    const std::vector<stk::math::Vector3d> & locations)
{
  const unsigned dim = coordsField.dim();
  for (size_t n = 0; n < nodes.size(); ++n)
  {
    double * coords = field_data<double>(coordsField, nodes[n]);
    for (unsigned j = 0; j < dim; ++j) coords[j] = locations[n][j];
  }
  parallel_sync_fields(mesh, std::vector<const stk::mesh::FieldBase *>{&coordsField.field()});
}

}


std::unordered_set<stk::mesh::Entity> get_owned_or_shared_target_nodes(const stk::mesh::BulkData & mesh,
    const std::vector<NodeTarget> & ownedTargets)
{
  check_targets(mesh, ownedTargets, nullptr);
  return owned_or_shared_target_nodes(mesh, ownedTargets);
}

bool are_selected_elements_valid(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const stk::mesh::Selector & elemSelector)
{
  const unsigned dim = coordsField.dim();
  bool areValid = true;
  for (const auto * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, elemSelector & mesh.mesh_meta_data().locally_owned_part()))
  {
    for (const auto elem : *bucket)
    {
      std::vector<stk::math::Vector3d> x;
      for (const auto node : element_vertex_nodes(mesh, elem))
        x.push_back(get_vector_field(mesh, coordsField, node, dim));
      const double measure = (dim == 2) ? Cross(x[1] - x[0], x[2] - x[0])[2] : Dot(x[1] - x[0], Cross(x[2] - x[0], x[3] - x[0]));
      if (!(measure > 0.)) areValid = false;
    }
  }
  return stk::is_true_on_all_procs(mesh.parallel(), areValid);
}

MoveNodesToTargetsResult move_nodes_to_targets_by_load_steps(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const stk::mesh::Selector & elemSelector,
    const std::vector<NodeTarget> & ownedTargets,
    const NodalMetrics & nodalMetrics,
    const GradientFilter & gradientFilter,
    const SolutionProjector & solutionProjector,
    const IsLoadStepAcceptable & isAcceptable,
    const OptimizerFunction & optimizer,
    const LoadStepParameters & parameters)
{
  const unsigned dim = coordsField.dim();
  std::vector<stk::math::Vector3d> starts;
  std::vector<double> distanceToTarget;
  starts.reserve(ownedTargets.size());
  distanceToTarget.reserve(ownedTargets.size());
  for (const NodeTarget & target : ownedTargets)
  {
    starts.push_back(get_vector_field(mesh, coordsField, target.node, dim));
    distanceToTarget.push_back((target.target - starts.back()).length());
  }
  double longestDistance = distanceToTarget.empty() ? 0. : *std::max_element(distanceToTarget.begin(), distanceToTarget.end());
  all_reduce_max(mesh.parallel(), longestDistance);
  std::vector<double> distancePushed(ownedTargets.size(), 0.);

  // The energy, with the elements' own shapes now or the caller's metrics as the ideal; the pushed nodes held, the
  // others (the tangent target nodes too) moved as the caller's filter and projector allow.
  const std::shared_ptr<KinematicElementObjective> model = make_simplified_seth_hill_objective();
  KinematicAnisotropicMeshObjective objective(mesh, coordsField, elemSelector, *model);
  if (nodalMetrics)
    objective.set_element_metric_map_data_from_nodal_metrics(nodalMetrics(objective.get_nodes()));
  else
    objective.set_element_metric_map_data(compute_element_implied_metric_mappings(mesh, coordsField, objective.get_owned_elements()));
  check_targets(mesh, ownedTargets, &objective.get_nodes());
  std::unordered_set<stk::mesh::Entity> pushedNodes =
      owned_or_shared_target_nodes(mesh, targets_still_pushed(ownedTargets, distancePushed, distanceToTarget));
  objective.set_gradient_filter(
      [&](const stk::mesh::Entity node, const stk::math::Vector3d & x, stk::math::Vector3d & g)
      {
        if (pushedNodes.count(node)) g = stk::math::Vector3d::ZERO;
        else if (gradientFilter) gradientFilter(node, x, g);
      });
  objective.set_solution_projector(
      [&](const stk::mesh::Entity node, stk::math::Vector3d & x)
      {
        if (!pushedNodes.count(node) && solutionProjector) solutionProjector(node, x);
      });

  const DistributedEntityVector & nodes = objective.get_nodes();
  std::vector<stk::math::Vector3d> stepStart(nodes.size());
  std::vector<double> distancePushedAtStepEnd(ownedTargets.size());
  const double minStep = parameters.minStepFraction * longestDistance;
  double step = longestDistance;
  MoveNodesToTargetsResult result;
  // Smoothed once even with no node to push.
  while (result.numAcceptedSteps == 0 || stk::is_true_on_any_proc(mesh.parallel(), !pushedNodes.empty()))
  {
    for (size_t n = 0; n < nodes.size(); ++n) stepStart[n] = get_vector_field(mesh, coordsField, nodes[n], dim);
    for (size_t i = 0; i < ownedTargets.size(); ++i)
      distancePushedAtStepEnd[i] = std::min(distanceToTarget[i], distancePushed[i] + step);
    push_target_nodes(mesh, coordsField, ownedTargets, starts, distanceToTarget, distancePushed, distancePushedAtStepEnd);
    bool isStepAccepted = isAcceptable();
    if (isStepAccepted)
    {
      smooth_mesh_by_optimization(mesh, coordsField, optimizer, objective);
      isStepAccepted = isAcceptable();
    }
    if (!isStepAccepted)
    {
      restore_node_locations(mesh, coordsField, nodes, stepStart);
      step *= 0.5;
      // A step of no length (no node to push anywhere) cannot be shortened.
      if (step < minStep || longestDistance == 0.) break;
      continue;
    }
    ++result.numAcceptedSteps;
    distancePushed = distancePushedAtStepEnd;
    pushedNodes = owned_or_shared_target_nodes(mesh, targets_still_pushed(ownedTargets, distancePushed, distanceToTarget));
    step = std::min(1.1 * step, longestDistance);
  }
  result.fractionPushed = fractions_pushed(distancePushed, distanceToTarget);
  result.isEveryTargetReached = stk::is_true_on_all_procs(mesh.parallel(),
      std::all_of(result.fractionPushed.begin(), result.fractionPushed.end(), [](const double fraction) { return fraction == 1.; }));
  return result;
}

}
