// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SharpFeatureLeafUtils.hpp>
#include <Akri_QualityMetric.hpp>


namespace krino {

std::vector<double> simplex_weights_at_parametric_coordinates(
    const stk::math::Vector3d & parametricCoords, const unsigned numNodes)
{
  std::vector<double> weights(numNodes, 1.);
  for (unsigned i = 1; i < numNodes; ++i)
  {
    weights[i] = parametricCoords[i - 1];
    weights[0] -= parametricCoords[i - 1];
  }
  return weights;
}

void fill_entity_of_weights_above_tolerance(const std::vector<double> & weights,
    const double tol,
    std::vector<int> & entityOrdinals,
    std::vector<double> & entityWeights)
{
  entityOrdinals.clear();
  entityWeights.clear();
  double sumEntityWeights = 0.;
  for (size_t i = 0; i < weights.size(); ++i)
  {
    if (weights[i] > tol)
    {
      entityOrdinals.push_back(i);
      entityWeights.push_back(weights[i]);
      sumEntityWeights += weights[i];
    }
  }
  for (auto & weight : entityWeights)
    weight /= sumEntityWeights;
}

namespace {

// The projection of x onto the affine hull of the nodes (one, two or three), as weights of the nodes in their given
// order, and the distance of x from it.  Computed with the nodes in coordinate order, so the same for any order.
std::pair<std::vector<double>, double> projection_onto_leaf_entity(const std::vector<stk::math::Vector3d> & nodeCoords,
    const stk::math::Vector3d & x)
{
  std::vector<size_t> order(nodeCoords.size());
  for (size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::sort(order.begin(), order.end(),
      [&](const size_t a, const size_t b) { return is_less_than_in_x_then_y_then_z(nodeCoords[a], nodeCoords[b]); });

  std::vector<double> sortedWeights(nodeCoords.size(), 0.);
  if (nodeCoords.size() == 1)
  {
    sortedWeights[0] = 1.;
  }
  else if (nodeCoords.size() == 2)
  {
    const stk::math::Vector3d & a = nodeCoords[order[0]];
    const stk::math::Vector3d ab = nodeCoords[order[1]] - a;
    const double t = Dot(x - a, ab) / ab.length_squared();
    sortedWeights = {1. - t, t};
  }
  else
  {
    STK_ThrowRequire(nodeCoords.size() == 3);
    const stk::math::Vector3d & a = nodeCoords[order[0]];
    const stk::math::Vector3d ab = nodeCoords[order[1]] - a;
    const stk::math::Vector3d ac = nodeCoords[order[2]] - a;
    const stk::math::Vector3d ax = x - a;
    const double d00 = Dot(ab, ab), d01 = Dot(ab, ac), d11 = Dot(ac, ac), d20 = Dot(ax, ab), d21 = Dot(ax, ac);
    const double denom = d00 * d11 - d01 * d01;
    const double v = (d11 * d20 - d01 * d21) / denom;
    const double w = (d00 * d21 - d01 * d20) / denom;
    sortedWeights = {1. - v - w, v, w};
  }

  std::vector<double> weights(nodeCoords.size());
  stk::math::Vector3d projection = stk::math::Vector3d::ZERO;
  for (size_t i = 0; i < order.size(); ++i)
  {
    weights[order[i]] = sortedWeights[i];
    projection += sortedWeights[i] * nodeCoords[order[i]];
  }
  return {weights, (x - projection).length()};
}

}

void fill_entity_of_point_on_leaf(const std::vector<stk::math::Vector3d> & leafNodeCoords,
    const std::vector<double> & leafWeights,
    const stk::math::Vector3d & x,
    const double weightTol,
    const double distanceTol,
    std::vector<int> & entityOrdinals,
    std::vector<double> & entityWeights)
{
  std::vector<double> firstWeights;
  fill_entity_of_weights_above_tolerance(leafWeights, weightTol, entityOrdinals, firstWeights);
  STK_ThrowRequire(!entityOrdinals.empty());

  std::vector<stk::math::Vector3d> coords;
  auto coords_of = [&](const std::vector<int> & ordinals)
  {
    coords.clear();
    for (const int ordinal : ordinals) coords.push_back(leafNodeCoords[ordinal]);
    return coords;
  };

  const size_t numFirstEntityNodes = entityOrdinals.size();
  while (entityOrdinals.size() > 1)
  {
    std::optional<size_t> best;
    double bestDistance = 0.;
    for (size_t iDrop = 0; iDrop < entityOrdinals.size(); ++iDrop)
    {
      std::vector<int> rest = entityOrdinals;
      rest.erase(rest.begin() + iDrop);
      const auto [restWeights, distance] = projection_onto_leaf_entity(coords_of(rest), x);
      const bool isInside = std::all_of(restWeights.begin(), restWeights.end(), [weightTol](const double w) { return w >= -weightTol; });
      if (!isInside || distance > distanceTol) continue;
      // The nearest, and among equally near the drop of the node of the lowest coordinates, so the same for any leaf
      // order.
      if (!best || distance < bestDistance ||
          (distance == bestDistance &&
              is_less_than_in_x_then_y_then_z(leafNodeCoords[entityOrdinals[iDrop]], leafNodeCoords[entityOrdinals[*best]])))
      {
        best = iDrop;
        bestDistance = distance;
      }
    }
    if (!best) break;
    entityOrdinals.erase(entityOrdinals.begin() + *best);
  }

  // The weights by the leaf where no node was dropped (as fill_entity_of_weights_above_tolerance gives them), and of the
  // projection onto the entity where one was.
  if (entityOrdinals.size() == numFirstEntityNodes)
    entityWeights = firstWeights;
  else
    entityWeights = projection_onto_leaf_entity(coords_of(entityOrdinals), x).first;
}

LocationOnTetFace locate_crossing_on_tet_face(const stk::math::Vector3d & faceCoords,
    const CaptureTolerance & tolerance,
    const TetFaceInMeshEntity & face)
{
  const std::vector<double> faceWeights{1. - faceCoords[0] - faceCoords[1], faceCoords[0], faceCoords[1]};
  int numNearFacets = 0;
  int iNearFacet = -1;
  for (int i = 0; i < 3; ++i)
  {
    if (tolerance.is_near_facet_of_simplex(face.face, faceWeights, i, face.meshEntity))
    {
      ++numNearFacets;
      iNearFacet = i;
    }
  }
  if (numNearFacets == 0) return {TetFaceCrossingLocation::INSIDE, {{-1, -1}}};
  if (numNearFacets == 1)
    return {TetFaceCrossingLocation::NEAR_EDGE, {{(iNearFacet + 1) % 3, (iNearFacet + 2) % 3}}};
  return {TetFaceCrossingLocation::NEAR_NODE, {{-1, -1}}};
}

bool some_node_captures_point_domains(const DomainInfo & domainInfo,
    const std::vector<const DomainsOfPoint *> & nodesDomains,
    const DomainsOfPoint & pointDomains)
{
  const int pointSum = sum_of_codimensions_of_domains(domainInfo, pointDomains);
  for (const DomainsOfPoint * nodeDomains : nodesDomains)
    if (sum_of_codimensions_of_domains(domainInfo, *nodeDomains) > pointSum &&
        do_node_domains_capture_point_domains(domainInfo, *nodeDomains, pointDomains))
      return true;
  return false;
}

bool tet_face_point_is_captured(const DomainInfo & domainInfo,
    const std::array<const DomainsOfPoint *, 3> & faceNodesDomains,
    const stk::math::Vector3d & faceCoords,
    const DomainsOfPoint & pointDomains,
    const CaptureTolerance & tolerance,
    const TetFaceInMeshEntity & face)
{
  if (some_node_captures_point_domains(domainInfo, {faceNodesDomains[0], faceNodesDomains[1], faceNodesDomains[2]}, pointDomains))
    return true;
  const std::vector<double> faceWeights{1. - faceCoords[0] - faceCoords[1], faceCoords[0], faceCoords[1]};
  std::array<bool, 3> nodeHasDomains;
  for (int i = 0; i < 3; ++i)
    nodeHasDomains[i] = do_node_domains_capture_point_domains(domainInfo, *faceNodesDomains[i], pointDomains);
  for (int i = 0; i < 3; ++i)
  {
    if (nodeHasDomains[i] && tolerance.is_at_vertex_of_simplex(face.face, faceWeights, i, face.meshEntity))
      return true;
    const int j = (i + 1) % 3;
    const int opposite = (i + 2) % 3;
    if (nodeHasDomains[i] && nodeHasDomains[j] &&
        tolerance.is_near_facet_of_simplex(face.face, faceWeights, opposite, face.meshEntity))
      return true;
  }
  return false;
}

} // namespace krino
