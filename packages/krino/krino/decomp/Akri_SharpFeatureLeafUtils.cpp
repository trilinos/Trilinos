// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SharpFeatureLeafUtils.hpp>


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

LocationOnTetFace locate_crossing_on_tet_face(const stk::math::Vector3d & faceCoords,
    const CaptureTolerance & tolerance,
    const TetFaceInMeshEntity & face)
{
  const std::vector<double> faceWeights{1. - faceCoords[0] - faceCoords[1], faceCoords[0], faceCoords[1]};
  int numNearFacets = 0;
  int iNearFacet = -1;
  for (int i = 0; i < 3; ++i)
  {
    if (tolerance.is_near_facet_of_simplex(face.nodeCoords, faceWeights, i, face.meshEntityCoords))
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
    if (nodeHasDomains[i] && tolerance.is_at_vertex_of_simplex(face.nodeCoords, faceWeights, i, face.meshEntityCoords))
      return true;
    const int j = (i + 1) % 3;
    const int opposite = (i + 2) % 3;
    if (nodeHasDomains[i] && nodeHasDomains[j] &&
        tolerance.is_near_facet_of_simplex(face.nodeCoords, faceWeights, opposite, face.meshEntityCoords))
      return true;
  }
  return false;
}

} // namespace krino
