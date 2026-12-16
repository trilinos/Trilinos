// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CSG_Surface.hpp>
#include <Akri_BoundingBox.hpp>
#include <Akri_CSG_Tree_Output.hpp>
#include <Akri_Filtered_CSG_Tree.hpp>
#include <stk_util/environment/EnvData.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <limits>
#include <utility>

namespace krino{

CSG_Surface::CSG_Surface(const CSGTree & tree)
{
  set_tree(tree);
}

void CSG_Surface::set_tree(const CSGTree & tree)
{
  myAllTree = tree;
  myAllSurfaces = myAllTree.gather_surfaces();

  int subsurfaces_might_produce_wrong_sign = false;
  for ( auto&& surface : myAllSurfaces )
  {
    if (surface->truncated_distance_may_have_wrong_sign())
    {
      subsurfaces_might_produce_wrong_sign = true;
      break;
    }
  }
  int local_subsurfaces_might_produce_wrong_sign = subsurfaces_might_produce_wrong_sign;
  stk::all_reduce_max(stk::EnvData::parallel_comm(), &local_subsurfaces_might_produce_wrong_sign, &subsurfaces_might_produce_wrong_sign, 1);
  my_subsurfaces_might_produce_wrong_sign = subsurfaces_might_produce_wrong_sign;
}

CSG_Surface::~CSG_Surface() {}

size_t CSG_Surface::storage_size() const
{
  size_t tot_size = 0;
  for (auto && surf : myAllSurfaces)
    tot_size += surf->storage_size();
  return tot_size;
}

bool CSG_Surface::changes_with_time() const
{
  for (auto && surf : myAllSurfaces)
    if (surf->changes_with_time())
      return true;
  return false;
}

bool CSG_Surface::empty() const
{
  return myAllTree.empty();
}

void CSG_Surface::clear()
{
  myAllTree.clear();
  myNearbyTree.clear();
}

void
CSG_Surface::prepare_to_compute(const double time, const BoundingBox & point_bbox, const double truncation_length)
{
  for ( auto&& surface : myAllSurfaces )
  {
    surface->prepare_to_compute(time, point_bbox, truncation_length);
  }

  if (truncation_length > 0.)
  {
    BoundingBox padded_point_bbox = point_bbox;
    padded_point_bbox.pad(truncation_length);

    myNearbySurfaces.clear();
    for ( auto&& surface : myAllSurfaces )
    {
      // keep nearby surfaces
      if (FACETED_SURFACE_2D == surface->type() ||
          FACETED_SURFACE_3D == surface->type() ||
          surface->does_intersect(padded_point_bbox))
      {
        myNearbySurfaces.emplace_back(surface);
      }
    }
    myNearbyTree = filtered_CSG_tree(myAllTree, myNearbySurfaces);
  }
  else
  {
    myNearbySurfaces = myAllSurfaces;
    myNearbyTree = myAllTree;
  }
}

static double evaluate_levelset(
    const std::shared_ptr<CSGTreeNode>& node,
    const stk::math::Vector3d &x,
    const double narrowBand,
    const double farFieldValue,
    const bool isInsideNegative)
{
    STK_ThrowAssert(node != nullptr);

    if (node->node_operator() == CSGOperation::Leaf)
        return node->surface()->possibly_truncated_point_signed_distance(x, narrowBand, farFieldValue);

    switch (node->node_operator())
    {
        case CSGOperation::Union:
        {
            const auto & operands = node->vector_operands();
            STK_ThrowAssert(!operands.empty());
            double phi = evaluate_levelset(operands[0], x, narrowBand, farFieldValue, isInsideNegative);
            for (unsigned i=1; i<operands.size(); ++i)
            {
              double phiNode = evaluate_levelset(operands[i], x, narrowBand, farFieldValue, isInsideNegative);
              phi = isInsideNegative ? std::min(phi, phiNode) : std::max(phi, phiNode);
            }
            return phi;
        }

        case CSGOperation::Intersection:
        {
            const auto & operands = node->vector_operands();
            STK_ThrowAssert(!operands.empty());
            double phi = evaluate_levelset(operands[0], x, narrowBand, farFieldValue, isInsideNegative);
            for (unsigned i=1; i<operands.size(); ++i)
            {
              double phiNode = evaluate_levelset(operands[i], x, narrowBand, farFieldValue, isInsideNegative);
              phi = isInsideNegative ? std::max(phi, phiNode) : std::min(phi, phiNode);
            }
            return phi;
        }

        case CSGOperation::Difference:
        {
            const double phiLeft = evaluate_levelset(node->left_operand(), x, narrowBand, farFieldValue, isInsideNegative);
            const double phiRight = evaluate_levelset(node->right_operand(), x, narrowBand, farFieldValue, isInsideNegative);

            return isInsideNegative ? std::max(phiLeft, -phiRight) : std::min(phiLeft, -phiRight);
        }

        default:
        {
            throw std::runtime_error("Unknown CSG operation.");
        }
    }
}

// The signed distance and the closest-point normal of the leaf that gives it, reversed where the leaf is subtracted.
static std::pair<double, stk::math::Vector3d> evaluate_levelset_and_normal(
    const std::shared_ptr<CSGTreeNode>& node,
    const stk::math::Vector3d &x,
    const bool isInsideNegative)
{
  STK_ThrowAssert(node != nullptr);

  switch (node->node_operator())
  {
    case CSGOperation::Leaf:
      return {node->surface()->point_signed_distance(x), node->surface()->closest_point_normal(x)};

    case CSGOperation::Union:
    case CSGOperation::Intersection:
    {
      const bool takesMin = (node->node_operator() == CSGOperation::Union) == isInsideNegative;
      const auto & operands = node->vector_operands();
      STK_ThrowAssert(!operands.empty());
      auto result = evaluate_levelset_and_normal(operands[0], x, isInsideNegative);
      for (unsigned i=1; i<operands.size(); ++i)
      {
        const auto operand = evaluate_levelset_and_normal(operands[i], x, isInsideNegative);
        if (takesMin ? (operand.first < result.first) : (operand.first > result.first))
          result = operand;
      }
      return result;
    }

    case CSGOperation::Difference:
    {
      const auto left = evaluate_levelset_and_normal(node->left_operand(), x, isInsideNegative);
      const auto right = evaluate_levelset_and_normal(node->right_operand(), x, isInsideNegative);
      const std::pair<double, stk::math::Vector3d> negatedRight{-right.first, -1. * right.second};
      if (isInsideNegative)
        return (negatedRight.first > left.first) ? negatedRight : left;
      return (negatedRight.first < left.first) ? negatedRight : left;
    }

    default:
      throw std::runtime_error("Unknown CSG operation.");
  }
}

bool CSG_Surface::can_approximate_closest_point_normal() const
{
  if (myAllSurfaces.empty()) return false;
  for (auto && surface : myAllSurfaces)
    if (!surface->can_approximate_closest_point_normal())
      return false;
  return true;
}

stk::math::Vector3d CSG_Surface::closest_point_normal(const stk::math::Vector3d &x) const
{
  STK_ThrowRequireMsg(!myAllTree.empty(), "CSG_Surface::closest_point_normal requires a tree.");
  return evaluate_levelset_and_normal(myAllTree.requireRoot(), x, myIsInsideNegative).second;
}

double
CSG_Surface::possibly_truncated_point_signed_distance(const stk::math::Vector3d &x, const double narrowBandSize, const double farFieldValue) const
{
  if (myNearbyTree.empty())
    return farFieldValue;

  if (myIsInsideNegative)
  {
    STK_ThrowRequireMsg(farFieldValue >= narrowBandSize, "CSG_Surface has a specific requirement for farFieldValue due to min/max operations.");
    const double limitVal = (narrowBandSize == 0.) ? std::numeric_limits<double>::max() : farFieldValue;
    return std::min(limitVal, evaluate_levelset(myNearbyTree.requireRoot(), x, narrowBandSize, farFieldValue, myIsInsideNegative));
  }

  STK_ThrowRequireMsg(farFieldValue <= -narrowBandSize, "CSG_Surface has a specific requirement for farFieldValue due to min/max operations.");
  const double limitVal = (narrowBandSize == 0.) ? -std::numeric_limits<double>::max() : farFieldValue;
  return std::max(limitVal, evaluate_levelset(myNearbyTree.requireRoot(), x, narrowBandSize, farFieldValue, myIsInsideNegative));
}

void CSG_Surface::insert_into(BoundingBox & bbox) const
{
  for (auto && subsurf : myAllSurfaces)
    subsurf->insert_into(bbox);
}

bool CSG_Surface::does_intersect(const BoundingBox & bbox) const
{
  for (auto && subsurf : myAllSurfaces)
    if (subsurf->does_intersect(bbox))
      return true;
  return false;
}

std::string CSG_Surface::output() const
{
    return output_CSG_surface_tree(myAllTree);
}


} // namespace krino



