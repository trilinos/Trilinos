// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <algorithm>
#include <cmath>
#include <set>
#include <unordered_set>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_AllReduce.hpp>
#include <Akri_MeshCommunication.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_MoveNodesToTargets.hpp>
#include <Akri_Optimize.hpp>
#include <Akri_StkMeshFixture.hpp>
#include <stk_mesh/base/MetaData.hpp>

namespace krino {

namespace {

// Collective.  The smallest fraction any target node was pushed, on any processor (1 if there is no target node).
double smallest_fraction_pushed(const stk::mesh::BulkData & mesh, const MoveNodesToTargetsResult & result)
{
  double smallest = 1.;
  for (const double fraction : result.fractionPushed) smallest = std::min(smallest, fraction);
  all_reduce_min(mesh.parallel(), smallest);
  return smallest;
}

}

// The six triangles around node 0, spread over the processors; ring node 1, at (1,0), moves, the other ring nodes are
// held by the caller's gradient filter, and the center node 0 is free.
class MoveNodesToTargetsPatchOfTris : public StkMeshTriFixture
{
protected:
  void build()
  {
    set_valid_proc_sizes_for_test({1, 2, 4});
    if (is_valid_proc_size_for_test())
      build_mesh_from_spec(meshSpec, {{2, {0, 0, 0, 1, 1, 1}}, {4, {0, 0, 1, 1, 2, 3}}});
  }

  CoordinatesFieldRef coords() const { return CoordinatesFieldRef(mMesh.mesh_meta_data().coordinate_field(), 2); }
  stk::mesh::Selector elements() const { return mMesh.mesh_meta_data().universal_part(); }

  std::vector<NodeTarget> owned_target_of_node_1(const stk::math::Vector3d & target) const
  {
    if (is_owned_node(1)) return {NodeTarget{get_assigned_node_for_index(1), target}};
    return {};
  }

  GradientFilter holding_the_other_ring_nodes() const { return holding_the_ring_nodes_from(2); }

  // Ring node 2 slides along the line y = sin(60 deg) (its edge to node 3), ring nodes 3 to 6 are held.
  GradientFilter sliding_node_2_and_holding_the_others() const
  {
    const stk::mesh::Entity node2 = get_assigned_node_for_index(2);
    const GradientFilter holdingTheOthers = holding_the_ring_nodes_from(3);
    return [node2, holdingTheOthers](const stk::mesh::Entity node, const stk::math::Vector3d & x, stk::math::Vector3d & g)
    {
      if (node == node2) g[1] = 0.;
      else holdingTheOthers(node, x, g);
    };
  }

  GradientFilter holding_the_ring_nodes_from(const unsigned firstHeld) const
  {
    std::set<stk::mesh::Entity> ringNodes;
    for (unsigned i = firstHeld; i <= 6; ++i)
      if (is_node_present_on_proc(i)) ringNodes.insert(get_assigned_node_for_index(i));
    return [ringNodes](const stk::mesh::Entity node, const stk::math::Vector3d &, stk::math::Vector3d & g)
    {
      if (ringNodes.count(node)) g = stk::math::Vector3d::ZERO;
    };
  }

  IsLoadStepAcceptable without_inverted_elements() const
  {
    return [this]() { return are_selected_elements_valid(mMesh, coords(), elements()); };
  }

  double move_node_1_to(const stk::math::Vector3d & target, const IsLoadStepAcceptable & isAcceptable, const SolutionProjector & projector = {},
      const GradientFilter & filter = {})
  {
    return smallest_fraction_pushed(mMesh, move_targets(owned_target_of_node_1(target), isAcceptable, projector, filter));
  }

  MoveNodesToTargetsResult move_targets(const std::vector<NodeTarget> & ownedTargets,
      const IsLoadStepAcceptable & isAcceptable,
      const SolutionProjector & projector = {},
      const GradientFilter & filter = {})
  {
    return move_nodes_to_targets_by_load_steps(mMesh, coords(), elements(), ownedTargets, NodalMetrics{},
        filter ? filter : holding_the_other_ring_nodes(), projector, isAcceptable,
        build_lbgfs_optimizer_with_parameters<OptimizerFunction>(), LoadStepParameters{});
  }

  // Node 1's target and the center's (node 0), each given by the processor owning the node.
  std::vector<NodeTarget> owned_targets_of_node_1_and_the_center(const stk::math::Vector3d & target1,
      const stk::math::Vector3d & centerTarget) const
  {
    std::vector<NodeTarget> targets = owned_target_of_node_1(target1);
    if (is_owned_node(0)) targets.push_back(NodeTarget{get_assigned_node_for_index(0), centerTarget});
    return targets;
  }

  // Collective.  The fraction node index was pushed, from the processor owning it.
  double fraction_pushed_of_node(const unsigned index, const std::vector<NodeTarget> & ownedTargets,
      const MoveNodesToTargetsResult & result) const
  {
    double fraction = -1.;
    for (size_t i = 0; i < ownedTargets.size(); ++i)
      if (ownedTargets[i].node == get_assigned_node_for_index(index)) fraction = result.fractionPushed[i];
    all_reduce_max(mMesh.parallel(), fraction);
    return fraction;
  }

  stk::math::Vector3d location_of_node(const unsigned index) const
  {
    return get_vector_field(mMesh, coords(), get_assigned_node_for_index(index), 2);
  }

  // No targets: only the smoothing, with every ring node held.
  void smooth_holding_the_ring(const NodalMetrics & nodalMetrics)
  {
    std::set<stk::mesh::Entity> ringNodes;
    for (unsigned i = 1; i <= 6; ++i)
      if (is_node_present_on_proc(i)) ringNodes.insert(get_assigned_node_for_index(i));
    const GradientFilter holdingTheRing = [ringNodes](const stk::mesh::Entity node, const stk::math::Vector3d &, stk::math::Vector3d & g)
    {
      if (ringNodes.count(node)) g = stk::math::Vector3d::ZERO;
    };
    const MoveNodesToTargetsResult result = move_nodes_to_targets_by_load_steps(mMesh, coords(), elements(), {},
        nodalMetrics, holdingTheRing, {}, without_inverted_elements(),
        build_lbgfs_optimizer_with_parameters<OptimizerFunction>(), LoadStepParameters{});
    EXPECT_TRUE(result.fractionPushed.empty());
    EXPECT_EQ(1u, result.numAcceptedSteps);
  }

  void move_node(const unsigned index, const stk::math::Vector3d & x)
  {
    if (is_owned_node(index))
    {
      double * c = field_data<double>(coords(), get_assigned_node_for_index(index));
      c[0] = x[0];
      c[1] = x[1];
    }
    parallel_sync_fields(mMesh, std::vector<const stk::mesh::FieldBase *>{&coords().field()});
  }

  void expect_node_at(const unsigned index, const stk::math::Vector3d & expected, const double tol)
  {
    if (is_node_present_on_proc(index))
    {
      const stk::math::Vector3d x = get_vector_field(mMesh, coords(), get_assigned_node_for_index(index), 2);
      EXPECT_NEAR(0., (x - expected).length(), tol) << "node " << index << " at " << x;
    }
  }

  stk::math::Vector3d node_location(const unsigned index) const
  {
    return stk::math::Vector3d(meshSpec.nodeLocs[index][0], meshSpec.nodeLocs[index][1], 0.);
  }

  // Node 1 (at (1,0)) to (0.15,0), and the center to (0.2,0), just past it, where the center may slide along y = 0 once
  // tangent: the center reaches its target first, then slides out of node 1's way, and both reach their targets, with
  // the serial result on any number of processors.
  void expect_closer_node_reaches_its_target_first_and_makes_room()
  {
    const stk::mesh::Entity center = get_assigned_node_for_index(0);
    const GradientFilter holdingTheRing = holding_the_other_ring_nodes();
    const GradientFilter centerSlidingOnYEqual0 = [center, holdingTheRing](const stk::mesh::Entity node, const stk::math::Vector3d & x, stk::math::Vector3d & g)
    {
      if (node == center) g[1] = 0.;
      else holdingTheRing(node, x, g);
    };
    const SolutionProjector centerOntoYEqual0 = [center](const stk::mesh::Entity node, stk::math::Vector3d & x)
    {
      if (node == center) x[1] = 0.;
    };
    const stk::math::Vector3d target1(0.15, 0., 0.);
    const std::vector<NodeTarget> targets = owned_targets_of_node_1_and_the_center(target1, stk::math::Vector3d(0.2, 0., 0.));
    const MoveNodesToTargetsResult result = move_targets(targets, without_inverted_elements(), centerOntoYEqual0, centerSlidingOnYEqual0);
    EXPECT_TRUE(result.isEveryTargetReached);
    EXPECT_LE(2u, result.numAcceptedSteps);
    EXPECT_EQ(1., fraction_pushed_of_node(1, targets, result));
    EXPECT_EQ(1., fraction_pushed_of_node(0, targets, result));
    EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
    expect_node_at(1, target1, 1.e-14);
    if (is_node_present_on_proc(0))
    {
      EXPECT_LT(location_of_node(0)[0], 0.15);
      EXPECT_EQ(0., location_of_node(0)[1]);
    }
    // The same on any number of processors (the serial result).
    expect_node_at(0, stk::math::Vector3d(-0.42128181254259672, 0., 0.), 1.e-12);
  }

  PatchOfRegularTrisAroundNode meshSpec;
};

// Moving node 1 past the center straight away inverts the triangles beside it; in load steps the center moves out of
// its way, and node 1 reaches its target with no triangle inverted.
TEST_F(MoveNodesToTargetsPatchOfTris, targetPastTheCenter_directMoveInvertsButLoadStepsReachIt)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d target(-0.2, 0., 0.);
  move_node(1, target);
  EXPECT_FALSE(are_selected_elements_valid(mMesh, coords(), elements()));
  move_node(1, node_location(1));

  EXPECT_EQ(1., move_node_1_to(target, without_inverted_elements()));
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
  expect_node_at(1, target, 1.e-14);
  for (unsigned i = 2; i <= 6; ++i) expect_node_at(i, node_location(i), 1.e-14);
  // The same on any number of processors (the serial result).
  expect_node_at(0, stk::math::Vector3d(-0.64371153836708717, 0., 0.), 1.e-12);
}

// The caller's filter can let a node slide: ring node 2 moves along its line (making room as node 1 comes past the
// center), and stays on it.
TEST_F(MoveNodesToTargetsPatchOfTris, ringNode2SlidingOnItsLine_staysOnItAndTargetReached)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d target(-0.2, 0., 0.);
  EXPECT_EQ(1., move_node_1_to(target, without_inverted_elements(), {}, sliding_node_2_and_holding_the_others()));
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
  expect_node_at(1, target, 1.e-14);
  if (is_node_present_on_proc(2))
  {
    const stk::math::Vector3d x2 = get_vector_field(mMesh, coords(), get_assigned_node_for_index(2), 2);
    EXPECT_DOUBLE_EQ(node_location(2)[1], x2[1]);
    EXPECT_GT(std::abs(x2[0] - node_location(2)[0]), 1.e-3) << "node 2 at " << x2;
  }
  for (unsigned i = 3; i <= 6; ++i) expect_node_at(i, node_location(i), 1.e-14);
}

// A step the caller rejects is undone and halved, and the moves go on to the target.
TEST_F(MoveNodesToTargetsPatchOfTris, firstStepRejected_halvedAndTargetReached)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  unsigned numCalls = 0;
  const IsLoadStepAcceptable rejectingTheFirstStep = [&]() { return (numCalls++ > 0) && are_selected_elements_valid(mMesh, coords(), elements()); };
  const stk::math::Vector3d target(-0.2, 0., 0.);
  const MoveNodesToTargetsResult result = move_targets(owned_target_of_node_1(target), rejectingTheFirstStep);
  EXPECT_TRUE(result.isEveryTargetReached);
  EXPECT_LE(2u, result.numAcceptedSteps);
  EXPECT_LE(3u, numCalls);
  expect_node_at(1, target, 1.e-14);
}

// A target the first step reaches: one accepted step, the whole way.
TEST_F(MoveNodesToTargetsPatchOfTris, nearbyTarget_reachedInOneAcceptedStep)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d target(0.9, 0., 0.);
  const MoveNodesToTargetsResult result = move_targets(owned_target_of_node_1(target), without_inverted_elements());
  EXPECT_TRUE(result.isEveryTargetReached);
  EXPECT_EQ(1u, result.numAcceptedSteps);
  expect_node_at(1, target, 1.e-14);
}

// Past the ring node opposite it, no place of the center keeps every triangle valid: the steps get smaller than the
// minimum, and node 1 stops part of the way, with no triangle inverted.
TEST_F(MoveNodesToTargetsPatchOfTris, unreachableTarget_stopsPartOfTheWayWithoutInverting)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d target(-1.2, 0., 0.);
  const MoveNodesToTargetsResult result = move_targets(owned_target_of_node_1(target), without_inverted_elements());
  EXPECT_FALSE(result.isEveryTargetReached);
  const double reached = smallest_fraction_pushed(mMesh, result);
  EXPECT_LT(reached, 1.);
  EXPECT_GT(reached, 0.);
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
  expect_node_at(1, node_location(1) + reached * (target - node_location(1)), 1.e-14);
}

// The caller's projector puts the free nodes where they belong (here the center on the line y = 0.05).
TEST_F(MoveNodesToTargetsPatchOfTris, projectorOfTheCenter_centerKeptOnItsLine)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::mesh::Entity center = get_assigned_node_for_index(0);
  const SolutionProjector ontoTheLine = [center](const stk::mesh::Entity node, stk::math::Vector3d & x)
  {
    if (node == center) x[1] = 0.05;
  };
  EXPECT_EQ(1., move_node_1_to(stk::math::Vector3d(-0.2, 0., 0.), without_inverted_elements(), ontoTheLine));
  if (is_node_present_on_proc(0))
  {
    EXPECT_NEAR(0.05, get_vector_field(mMesh, coords(), center, 2)[1], 1.e-14);
  }
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
}

// A projector can make the smoothed mesh unacceptable (here it puts the center node at x = 0.9, past node 1 once node 1
// has moved left of it): such a step is undone and halved like a rejected move, so the result still passes the check.
TEST_F(MoveNodesToTargetsPatchOfTris, projectorInvertingAfterTheSmoothing_stepsUndoneAndMeshValid)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::mesh::Entity center = get_assigned_node_for_index(0);
  const SolutionProjector toTheRight = [center](const stk::mesh::Entity node, stk::math::Vector3d & x)
  {
    if (node == center) x[0] = 0.9;
  };
  const stk::math::Vector3d target(-0.2, 0., 0.);
  const double reached = move_node_1_to(target, without_inverted_elements(), toTheRight);
  EXPECT_LT(reached, 1.);
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
  expect_node_at(1, node_location(1) + reached * (target - node_location(1)), 1.e-14);
}

// By default each element's own shape at the call is its ideal: a mesh with nothing to move stays as it is.
TEST_F(MoveNodesToTargetsPatchOfTris, offCenterNodeAndNoTargets_defaultIdealShapes_meshUnchanged)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d offCenter(0.2, 0.1, 0.);
  move_node(0, offCenter);
  smooth_holding_the_ring(NodalMetrics{});
  expect_node_at(0, offCenter, 1.e-8);
}

// The caller's metrics give the ideal shapes: with the identity everywhere (equilateral triangles of unit edges, the
// patch's own shape), the off-center node goes back to the center.
TEST_F(MoveNodesToTargetsPatchOfTris, offCenterNodeAndNoTargets_identityMetrics_nodeBackAtCenter)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  move_node(0, stk::math::Vector3d(0.2, 0.1, 0.));
  const NodalMetrics identity = [](const DistributedEntityVector & nodes)
  {
    std::vector<double> metrics;
    for (size_t n = 0; n < nodes.size(); ++n) metrics.insert(metrics.end(), {1., 0., 0., 1.});
    return metrics;
  };
  smooth_holding_the_ring(identity);
  expect_node_at(0, stk::math::Vector3d::ZERO, 1.e-6);
}

// Two targets that would invert the triangles beside node 1 if reached together: node 1 (at (1,0)) to (0.15,0), and the
// center to (0.2,0), just past it, where the center may slide along y = 0 once tangent.  The center, closer to its
// target, reaches it first; then, tangent, it slides out of node 1's way, and both reach their targets.
TEST_F(MoveNodesToTargetsPatchOfTris, targetJustPastAnotherTargetsTarget_closerNodeReachesItFirstAndMakesRoom)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  expect_closer_node_reaches_its_target_first_and_makes_room();
}

// The same without aura, where the elements around a shared node differ between processors.
TEST_F(MoveNodesToTargetsPatchOfTris, targetJustPastAnotherTargetsTargetWithoutAura_closerNodeReachesItFirstAndMakesRoom)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  mMesh.set_automatic_aura_option(stk::mesh::BulkData::NO_AUTO_AURA, true);
  expect_closer_node_reaches_its_target_first_and_makes_room();
}

// A caller's mistake in the targets, on one processor, throws on every processor (none is left waiting): a node given
// twice.
TEST_F(MoveNodesToTargetsPatchOfTris, targetGivenTwice_throwsOnEveryProcessor)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  std::vector<NodeTarget> givenTwice = owned_target_of_node_1(stk::math::Vector3d(0.9, 0., 0.));
  if (!givenTwice.empty()) givenTwice.push_back(givenTwice.front());
  EXPECT_ANY_THROW(move_targets(givenTwice, without_inverted_elements()));
}

// A target node that is not a node of the selected elements (here none is selected).
TEST_F(MoveNodesToTargetsPatchOfTris, targetNotOfTheSelectedElements_throwsOnEveryProcessor)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  EXPECT_ANY_THROW(move_nodes_to_targets_by_load_steps(mMesh, coords(), stk::mesh::Selector(),
      owned_target_of_node_1(stk::math::Vector3d(0.9, 0., 0.)), NodalMetrics{}, holding_the_other_ring_nodes(), {},
      without_inverted_elements(), build_lbgfs_optimizer_with_parameters<OptimizerFunction>(), LoadStepParameters{}));
}

// A target node not owned by the processor giving it: the processors give a node they have that another owns, or none.
TEST_F(MoveNodesToTargetsPatchOfTris, targetNotOwned_throwsOnEveryProcessor)
{
  build();
  if (!is_valid_proc_size_for_test() || mMesh.parallel_size() == 1) return;
  std::vector<NodeTarget> notOwned;
  for (unsigned i = 0; i <= 6; ++i)
    if (is_node_present_on_proc(i) && !is_owned_node(i))
    {
      notOwned.push_back(NodeTarget{get_assigned_node_for_index(i), stk::math::Vector3d(0.9, 0., 0.)});
      break;
    }
  EXPECT_ANY_THROW(get_owned_or_shared_target_nodes(mMesh, notOwned));
  EXPECT_ANY_THROW(move_targets(notOwned, without_inverted_elements()));
}

// A gradient filter that holds the center on every processor but 0: every copy of the center follows its owner, so the
// result is the one of a filter giving every copy the owner's answer (holding the center nowhere where processor 0 owns
// it, everywhere otherwise), exactly.  If each copy followed its own processor's answer, the other processors' elements
// would see the center where it started, and give its owner their part of its gradient from there.
TEST_F(MoveNodesToTargetsPatchOfTris, filterDifferentOnTheProcessorsOfASharedNode_resultOfTheOwnersAnswerOnEveryCopy)
{
  build();
  if (!is_valid_proc_size_for_test() || mMesh.parallel_size() == 1) return;
  const stk::mesh::Entity center = get_assigned_node_for_index(0);
  int ownerOfCenter = is_owned_node(0) ? mMesh.parallel_rank() : -1;
  all_reduce_max(mMesh.parallel(), ownerOfCenter);
  const GradientFilter holdingTheRing = holding_the_other_ring_nodes();
  const auto holding_the_center_if = [center, holdingTheRing](const bool isHeld)
  {
    return GradientFilter([center, isHeld, holdingTheRing](const stk::mesh::Entity node, const stk::math::Vector3d & x, stk::math::Vector3d & g)
    {
      if (node == center && isHeld) g = stk::math::Vector3d::ZERO;
      else holdingTheRing(node, x, g);
    });
  };
  const std::vector<NodeTarget> targets = owned_target_of_node_1(stk::math::Vector3d(-0.2, 0., 0.));

  move_targets(targets, without_inverted_elements(), {}, holding_the_center_if(ownerOfCenter != 0));
  std::vector<stk::math::Vector3d> ownersAnswerLocations;
  for (unsigned i = 0; i <= 6; ++i)
  {
    ownersAnswerLocations.push_back(is_node_present_on_proc(i) ? location_of_node(i) : stk::math::Vector3d::ZERO);
    move_node(i, node_location(i));
  }

  move_targets(targets, without_inverted_elements(), {}, holding_the_center_if(mMesh.parallel_rank() != 0));
  for (unsigned i = 0; i <= 6; ++i)
    expect_node_at(i, ownersAnswerLocations[i], 0.);
}

// A target node on its target at the call is tangent from the start: the center, whose target is where it is, still
// moves out of node 1's way, and node 1 reaches its target past it.
TEST_F(MoveNodesToTargetsPatchOfTris, targetAlreadyOnItsTarget_tangentFromTheStart)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d target1(-0.2, 0., 0.);
  const std::vector<NodeTarget> targets = owned_targets_of_node_1_and_the_center(target1, node_location(0));
  const MoveNodesToTargetsResult result = move_targets(targets, without_inverted_elements());
  EXPECT_EQ(1., fraction_pushed_of_node(0, targets, result));
  EXPECT_EQ(1., fraction_pushed_of_node(1, targets, result));
  expect_node_at(1, target1, 1.e-14);
  if (is_node_present_on_proc(0))
  {
    EXPECT_LT(location_of_node(0)[0], -0.2);
  }
}

// A tangent node the caller's filter holds stays on its target, and node 1 cannot get past it: the center reaches its
// target (0.1,0) first and is held there, so node 1 stops part of the way (each target's own fraction).
TEST_F(MoveNodesToTargetsPatchOfTris, tangentNodeHeldByTheFilter_staysOnItsTargetAndBlocksTheOther)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::mesh::Entity center = get_assigned_node_for_index(0);
  const GradientFilter holdingTheRing = holding_the_other_ring_nodes();
  const GradientFilter holdingTheCenterToo = [center, holdingTheRing](const stk::mesh::Entity node, const stk::math::Vector3d & x, stk::math::Vector3d & g)
  {
    if (node == center) g = stk::math::Vector3d::ZERO;
    else holdingTheRing(node, x, g);
  };
  const stk::math::Vector3d centerTarget(0.1, 0., 0.);
  const std::vector<NodeTarget> targets = owned_targets_of_node_1_and_the_center(stk::math::Vector3d(-0.2, 0., 0.), centerTarget);
  const MoveNodesToTargetsResult result = move_targets(targets, without_inverted_elements(), {}, holdingTheCenterToo);
  EXPECT_FALSE(result.isEveryTargetReached);
  EXPECT_EQ(1., fraction_pushed_of_node(0, targets, result));
  const double fraction1 = fraction_pushed_of_node(1, targets, result);
  EXPECT_LT(fraction1, 1.);
  EXPECT_GT(fraction1, 0.);
  expect_node_at(0, centerTarget, 1.e-14);
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
}

// Each processor with a copy of a target node, owned or shared, has it among the target nodes (node 1 is shared on 2
// and 4 processors), and no other node; a copy in the aura is not one.
TEST_F(MoveNodesToTargetsPatchOfTris, ownedOrSharedTargetNodes_everyProcessorWithAnOwnedOrSharedCopy)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const std::unordered_set<stk::mesh::Entity> targetNodes =
      get_owned_or_shared_target_nodes(mMesh, owned_target_of_node_1(stk::math::Vector3d(0.9, 0., 0.)));
  const stk::mesh::Entity node1 = get_assigned_node_for_index(1);
  const bool isOwnedOrShared =
      mMesh.is_valid(node1) && (mMesh.bucket(node1).owned() || mMesh.bucket(node1).shared());
  ASSERT_EQ(isOwnedOrShared ? 1u : 0u, targetNodes.size());
  if (isOwnedOrShared)
  {
    EXPECT_EQ(1u, targetNodes.count(get_assigned_node_for_index(1)));
  }
}

// The eight tets around node 0, with node 1's four tets on different processors (so that node 1, the moving node, is
// shared); the other surface nodes are held, the center node 0 is free.
class MoveNodesToTargetsOctahedron : public StkMeshTetFixture
{
protected:
  void build()
  {
    set_valid_proc_sizes_for_test({1, 2, 4});
    if (is_valid_proc_size_for_test())
      build_mesh_from_spec(meshSpec, {{2, {0, 1, 0, 1, 0, 1, 0, 1}}, {4, {0, 1, 2, 3, 0, 1, 2, 3}}});
  }

  CoordinatesFieldRef coords() const { return CoordinatesFieldRef(mMesh.mesh_meta_data().coordinate_field(), 3); }
  stk::mesh::Selector elements() const { return mMesh.mesh_meta_data().universal_part(); }

  double move_node_1_to(const stk::math::Vector3d & target)
  {
    std::vector<NodeTarget> targets;
    if (is_owned_node(1)) targets.push_back(NodeTarget{get_assigned_node_for_index(1), target});
    return smallest_fraction_pushed(mMesh, move_targets(targets, holding_the_other_surface_nodes(), {}));
  }

  GradientFilter holding_the_other_surface_nodes() const
  {
    std::set<stk::mesh::Entity> held;
    for (unsigned i = 2; i <= 6; ++i)
      if (is_node_present_on_proc(i)) held.insert(get_assigned_node_for_index(i));
    return [held](const stk::mesh::Entity node, const stk::math::Vector3d &, stk::math::Vector3d & g)
    {
      if (held.count(node)) g = stk::math::Vector3d::ZERO;
    };
  }

  MoveNodesToTargetsResult move_targets(const std::vector<NodeTarget> & ownedTargets,
      const GradientFilter & filter,
      const SolutionProjector & projector)
  {
    const IsLoadStepAcceptable isValid = [this]() { return are_selected_elements_valid(mMesh, coords(), elements()); };
    return move_nodes_to_targets_by_load_steps(mMesh, coords(), elements(), ownedTargets, NodalMetrics{}, filter, projector,
        isValid, build_lbgfs_optimizer_with_parameters<OptimizerFunction>(), LoadStepParameters{});
  }

  void expect_node_at(const unsigned index, const stk::math::Vector3d & expected, const double tol)
  {
    if (is_node_present_on_proc(index))
    {
      const stk::math::Vector3d x = get_vector_field(mMesh, coords(), get_assigned_node_for_index(index), 3);
      EXPECT_NEAR(0., (x - expected).length(), tol) << "node " << index << " at " << x;
    }
  }

  OctahedralPatchAroundNode meshSpec;
};

// In 3D: moving node 1 past the center straight away inverts its four tets; in load steps the center moves out of
// its way (to an x between -1 and -0.2), and node 1 reaches its target with no tet inverted.
TEST_F(MoveNodesToTargetsOctahedron, targetPastTheCenter_directMoveInvertsButLoadStepsReachIt)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::math::Vector3d target(-0.2, 0., 0.);
  EXPECT_EQ(1., move_node_1_to(target));
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
  expect_node_at(1, target, 1.e-14);
  // The same on any number of processors (the serial result).
  expect_node_at(0, stk::math::Vector3d(-0.66174343369771227, 0., 0.), 1.e-12);
}

// In 3D, two targets that would invert node 1's tets if reached together: node 1 to (0.15,0,0) and the center, which
// may move only along the x axis once tangent, to (0.2,0,0).  The center reaches its target first, then moves out of
// node 1's way along the axis, and both reach their targets.
TEST_F(MoveNodesToTargetsOctahedron, targetJustPastAnotherTargetsTarget_closerNodeReachesItFirstAndMakesRoom)
{
  build();
  if (!is_valid_proc_size_for_test()) return;
  const stk::mesh::Entity center = get_assigned_node_for_index(0);
  const GradientFilter holdingTheOthers = holding_the_other_surface_nodes();
  const GradientFilter centerAlongTheXAxis = [center, holdingTheOthers](const stk::mesh::Entity node, const stk::math::Vector3d & x, stk::math::Vector3d & g)
  {
    if (node == center) g = stk::math::Vector3d(g[0], 0., 0.);
    else holdingTheOthers(node, x, g);
  };
  const SolutionProjector centerOntoTheXAxis = [center](const stk::mesh::Entity node, stk::math::Vector3d & x)
  {
    if (node == center) x = stk::math::Vector3d(x[0], 0., 0.);
  };
  std::vector<NodeTarget> targets;
  const stk::math::Vector3d target1(0.15, 0., 0.);
  if (is_owned_node(1)) targets.push_back(NodeTarget{get_assigned_node_for_index(1), target1});
  if (is_owned_node(0)) targets.push_back(NodeTarget{center, stk::math::Vector3d(0.2, 0., 0.)});
  const MoveNodesToTargetsResult result = move_targets(targets, centerAlongTheXAxis, centerOntoTheXAxis);
  EXPECT_TRUE(result.isEveryTargetReached);
  EXPECT_LE(2u, result.numAcceptedSteps);
  EXPECT_TRUE(are_selected_elements_valid(mMesh, coords(), elements()));
  expect_node_at(1, target1, 1.e-14);
  if (is_node_present_on_proc(0))
  {
    const stk::math::Vector3d x0 = get_vector_field(mMesh, coords(), center, 3);
    EXPECT_LT(x0[0], 0.15);
    EXPECT_EQ(0., x0[1]);
    EXPECT_EQ(0., x0[2]);
  }
  // The same on any number of processors (the serial result).
  expect_node_at(0, stk::math::Vector3d(-0.45064470502049442, 0., 0.), 1.e-12);
}

}
