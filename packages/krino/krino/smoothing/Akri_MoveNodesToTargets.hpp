// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_SMOOTHING_AKRI_MOVENODESTOTARGETS_HPP_
#define KRINO_KRINO_SMOOTHING_AKRI_MOVENODESTOTARGETS_HPP_

#include <functional>
#include <unordered_set>
#include <vector>

#include <Akri_FieldRef.hpp>
#include <Akri_OptimizeTypes.hpp>
#include <Akri_Smoothing_Utils.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>

namespace krino {

// A node to move and where to (for example the node's location on the geometry).
struct NodeTarget
{
  stk::mesh::Entity node;
  stk::math::Vector3d target;
};

// Collective.  Whether the mesh after a load step's move of the target nodes is acceptable (the same on every
// processor), for example that no element is inverted, or none worse than allowed.
using IsLoadStepAcceptable = std::function<bool()>;

// Collective.  The metric (dim*dim, row-major) at each of the objective's nodes (owned first, then the shared ones owned
// elsewhere), as KinematicAnisotropicMeshObjective::set_element_metric_map_data_from_nodal_metrics takes, for example
// a mesh size metric's tensors at those nodes.
using NodalMetrics = std::function<std::vector<double>(const DistributedEntityVector & nodes)>;

struct LoadStepParameters
{
  // A step that is not acceptable is halved; the pushes stop when it is shorter than this fraction of the longest
  // distance from a target node to its target.
  double minStepFraction{1. / 32768.};
};

// What move_nodes_to_targets_by_load_steps did with the target nodes.
struct MoveNodesToTargetsResult
{
  // For each target node, in the order of ownedTargets: the fraction of its way it was pushed, 1 if it reached its
  // target (after which it moved only tangentially, so it may have left it), less if the steps became shorter than
  // LoadStepParameters::minStepFraction first.
  std::vector<double> fractionPushed;
  // Whether every target node, on any processor, reached its target (the same on every processor).
  bool isEveryTargetReached{true};
  // The load steps accepted (the same on every processor).
  unsigned numAcceptedSteps{0};
};

// Collective.  Moves the target nodes (each owned by this processor) onto their targets in load steps, smoothing the
// other nodes of the selected elements after each, so that the elements stay acceptable.  The smoothing minimizes the
// simplified Seth-Hill energy of the elements, which is infinite for an inverted element, with their ideal shapes
// either each element's own shape at the call (its implied metric, compute_element_implied_metric_mappings, if
// nodalMetrics is empty), so that the mesh at the call is the energy's minimum, or those of the metrics nodalMetrics
// gives at the nodes (such as a mesh size metric).
// Each target node is first pushed, then tangent:
// - Pushed: it is held, and each step moves it along the straight path from its start to its target, the same
//   distance as every other pushed node, or the rest of its way if that is shorter.  So the nodes closer to their
//   targets reach them first.
// - Tangent: once it reaches its target (after an accepted step; from the start if it is on its target at the call),
//   it is smoothed like the nodes without targets, which move as gradientFilter allows and solutionProjector puts them
//   (for example sliding on their geometry), so it can make room for the nodes still pushed.  This resolves two
//   targets too close together when the node reaching its target first can then move away along its geometry; not
//   when it cannot, or when both reach their targets in the same step.
// The first step is the longest distance from a target node to its target, so that it takes every node the whole way.
// A step is checked by isAcceptable after the pushed nodes are moved and again after the smoothing (since the projector
// may make an element unacceptable); one that fails either check is undone (the push and the smoothing) and halved, and
// after an accepted step the next is twice as long (the longest distance at most).  So every state returned passes
// isAcceptable (or is the mesh at the call).  Tri3 elements in 2D and tet4 in 3D only.  Moving target nodes back toward
// their starts afterwards (as a fallback that restores nodes not on the geometry) is not, in general, a safe
// operation: the other nodes have moved, so it might invert elements, or make them unacceptable.
// The tangent nodes are subject to gradientFilter and solutionProjector, so they must let them move as they should once
// on their targets (a filter that holds the nodes that were off their geometry at the call would hold them, for
// example: get_owned_or_shared_target_nodes tells a caller which nodes are targets on each processor).  A target
// that must stay where it is, as one on a vertex of the geometry, is held by the caller's filter.
// The smoothing and isAcceptable see only the selected elements: if elemSelector selects part of the mesh, the
// gradientFilter must hold the nodes of the selected elements that also belong to unselected ones, or the unselected
// elements might invert unseen.
// In parallel, each target is given by the processor owning its node, and the pushed nodes are held on every copy;
// where gradientFilter or solutionProjector gives the copies of a node different results, its owner's is used (see
// GradientFilter).  A target node not owned by its processor, given twice, or not a node of the selected elements
// throws on every processor.
MoveNodesToTargetsResult move_nodes_to_targets_by_load_steps(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const stk::mesh::Selector & elemSelector,
    const std::vector<NodeTarget> & ownedTargets,
    const NodalMetrics & nodalMetrics,
    const GradientFilter & gradientFilter,
    const SolutionProjector & solutionProjector,
    const IsLoadStepAcceptable & isAcceptable,
    const OptimizerFunction & optimizer,
    const LoadStepParameters & parameters);

// Collective.  The target nodes on this processor that are owned or shared (not the copies in the aura, which the
// smoothing does not move), for example for a caller whose gradientFilter must let the target nodes move once they are
// tangent.  Each target must be owned by this processor, and given once, as for move_nodes_to_targets_by_load_steps;
// otherwise it throws on every processor.
std::unordered_set<stk::mesh::Entity> get_owned_or_shared_target_nodes(const stk::mesh::BulkData & mesh,
    const std::vector<NodeTarget> & ownedTargets);

// Collective.  Whether none of the selected elements is inverted (has a non-positive volume, or area in 2D), on any
// processor: an IsLoadStepAcceptable for meshes whose elements all have positive volumes.
bool are_selected_elements_valid(const stk::mesh::BulkData & mesh,
    const CoordinatesFieldRef coordsField,
    const stk::mesh::Selector & elemSelector);

}

#endif /* KRINO_KRINO_SMOOTHING_AKRI_MOVENODESTOTARGETS_HPP_ */
