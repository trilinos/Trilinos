// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_DECOMP_UNIT_TESTS_AKRI_UNIT_MATINGSURFACESDECOMPOSITION_HPP_
#define KRINO_KRINO_DECOMP_UNIT_TESTS_AKRI_UNIT_MATINGSURFACESDECOMPOSITION_HPP_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <functional>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_AllReduce.hpp>
#include <Akri_AnalyticSurf.hpp>
#include <Akri_AnalyticSurfaceInterfaceGeometry.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh.hpp>
#include <Akri_SubElement.hpp>
#include <Akri_ElementMeasures.hpp>
#include <Akri_Facet.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_LevelSetPolicy.hpp>
#include <Akri_MeshDiagnostics.hpp>
#include <Akri_MeshQuality.hpp>
#include <Akri_Phase_Support.hpp>
#include <Akri_QualityMetric.hpp>
#include <Akri_UnitMeshUtils.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

namespace krino
{

// The decomposition of a background mesh by mating faceted bounding surfaces, such as the halves of a
// rotated cuboid (mating_halves_of_cuboid), and the exact measures of those halves.

// The volume of each surface's phase and the area of its interface (its whole boundary, with the other
// phases and the elsewhere phase), the volume of the elsewhere phase, and the area of all the interfaces.
// Measures of a decomposition near the features of its surfaces (for studies of unresolved features): the rounds of
// cutting multiple edge crossings; the elements below mean ratio 0.1 and 0.2, and the worst within a radius of the
// features; the farthest an interface node is from the surfaces, and the farthest a sample point of the features is
// from the interface (as where a fold's tip is cut off); and a digest of the decomposition that is the same for any
// decomposition across processors.
struct MatingFeatureMeasures
{
  int numMultipleCrossingRounds;
  size_t numBelow01;
  size_t numBelow02;
  double worstNearFeatures; // mean ratio; 1 if no element is near the features
  double farthestInterfaceNodeFromSurfaces;
  double farthestFeaturePointFromInterface;
  size_t numElements;
  uint64_t digest;
};

struct MatingDecompositionMeasures
{
  std::vector<double> phaseVolumes;
  std::vector<double> phaseInterfaceAreas;
  double elsewhereVolume;
  double allInterfacesArea;
  double worstQuality; // mean ratio
};

// A flat-walled BCC tet4 mesh of a box (or a flat-walled triangular lattice of tri3 in 2D) with
// faceted bounding surfaces as a region sets them up: each surface's phase on its negative side, and
// the elsewhere phase on the positive side of all of them.
class MatingSurfacesDecomposition
{
public:
  MatingSurfacesDecomposition(const BoundingBoxMesh::BoundingBoxType & domain,
      const double meshSize,
      const unsigned numSurfaces,
      const Edge_Degeneracy_Handling edgeDegeneracyHandling,
      const stk::topology elemTopology = stk::topology::TETRAHEDRON_4,
      const bool isCaptureLengthScaleNodalEdgeRms = false)
      : myBBoxMesh(elemTopology, MPI_COMM_WORLD), myNumSurfaces(numSurfaces)
  {
    stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    myLSFields = LSPerBoundingSurfacePolicy::setup_levelsets_on_all_blocks(meta, numSurfaces);

    CDFEM_Support & cdfemSupport = CDFEM_Support::get(meta);
    cdfemSupport.set_coords_field(meta.coordinate_field());
    cdfemSupport.set_cdfem_edge_degeneracy_handling(edgeDegeneracyHandling);
    if (isCaptureLengthScaleNodalEdgeRms) cdfemSupport.set_nodal_capture_length_scale();
    cdfemSupport.register_cdfem_snap_displacements_field();
    cdfemSupport.register_parent_node_ids_field();
    cdfemSupport.finalize_fields();

    myBBoxMesh.set_mesh_structure_type(elemTopology == stk::topology::TETRAHEDRON_4 ?
            FLAT_WALLED_BCC_BOUNDING_BOX_MESH :
            FLAT_WALLED_TRIANGULAR_LATTICE_BOUNDING_BOX_MESH);
    populate_bounding_box_mesh_and_activate(myBBoxMesh, domain.get_min(), domain.get_max(), meshSize);
  }

  MatingDecompositionMeasures decompose_and_measure(const std::vector<const Surface *> & surfaces)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    const AuxMetaData & auxMeta = AuxMetaData::get(meta);
    const Phase_Support & phaseSupport = Phase_Support::get(meta);

    const std::vector<Surface_Identifier> surfaceIdentifiers = surface_identifiers();
    const AnalyticSurfaceInterfaceGeometry geometry(
        surfaceIdentifiers, surfaces, auxMeta.active_part(), CDFEM_Support::get(meta), phaseSupport);
    CDMesh::decompose_mesh(mesh, geometry);

    const stk::mesh::Selector ownedActive = meta.locally_owned_part() & auxMeta.active_part();
    MatingDecompositionMeasures measures;
    for (const Surface_Identifier surfaceIdentifier : surfaceIdentifiers)
    {
      measures.phaseVolumes.push_back(compute_volume_or_surface_area(mesh,
          stk::topology::ELEMENT_RANK,
          phaseSupport.get_negative_levelset_block_selector(surfaceIdentifier) & ownedActive));
      measures.phaseInterfaceAreas.push_back(compute_volume_or_surface_area(mesh,
          meta.side_rank(),
          phaseSupport.get_negative_levelset_interface_selector(surfaceIdentifier) & ownedActive));
    }
    for (std::vector<double> * values : {&measures.phaseVolumes, &measures.phaseInterfaceAreas})
    {
      const std::vector<double> local = *values;
      stk::all_reduce_sum(mesh.parallel(), local.data(), values->data(), local.size());
    }
    measures.elsewhereVolume = compute_volume_or_surface_area(mesh,
        stk::topology::ELEMENT_RANK,
        phaseSupport.get_selector_of_blocks_with_phase(LSPerBoundingSurfacePolicy::elsewhere_phase_tag(myNumSurfaces)) &
            ownedActive);
    all_reduce_sum(mesh.parallel(), measures.elsewhereVolume);
    measures.allInterfacesArea = compute_volume_or_surface_area(
        mesh, meta.side_rank(), phaseSupport.get_all_interface_surfaces_selector() & ownedActive);
    all_reduce_sum(mesh.parallel(), measures.allInterfacesArea);
    measures.worstQuality =
        compute_mesh_quality(mesh, auxMeta.active_part(), meta.coordinate_field(), MeanRatioQualityMetric());
    return measures;
  }

  // Collective.  After decomposing, the measures near the features (MatingFeatureMeasures), given points sampled on
  // the features inside the domain and the radius within which an element (by its centroid) is near them.
  MatingFeatureMeasures measure_near_features(const std::vector<const Surface *> & surfaces,
      const std::vector<stk::math::Vector3d> & featurePoints,
      const double nearFeatureRadius)
  {
    const stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    const AuxMetaData & auxMeta = AuxMetaData::get(meta);
    const Phase_Support & phaseSupport = Phase_Support::get(meta);
    const FieldRef coordsField(meta.coordinate_field());
    const unsigned dim = meta.spatial_dimension();
    const stk::mesh::Selector ownedActive = meta.locally_owned_part() & auxMeta.active_part();

    MatingFeatureMeasures measures{};
    measures.numMultipleCrossingRounds = CDMesh::get_decomposed_mesh(mesh).num_multiple_crossing_rounds();
    double worstNear = 1.;
    uint64_t digest = 0;
    const MeanRatioQualityMetric qualityMetric;
    std::vector<stk::math::Vector3d> nodeCoords;
    for (const auto * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, ownedActive))
    {
      std::string blockName;
      for (const stk::mesh::Part * part : bucket->supersets())
        if (part->primary_entity_rank() == stk::topology::ELEMENT_RANK && part->name().rfind("block_", 0) == 0)
          blockName = part->name();
      for (const auto elem : *bucket)
      {
        nodeCoords.clear();
        for (const auto node : StkMeshEntities{mesh.begin_nodes(elem), mesh.end_nodes(elem)})
          nodeCoords.push_back(get_vector_field(mesh, coordsField, node, dim));
        nodeCoords.resize(dim + 1);
        const double quality = qualityMetric.get_element_quality_metric(dim, nodeCoords);
        ++measures.numElements;
        if (quality < 0.1) ++measures.numBelow01;
        if (quality < 0.2) ++measures.numBelow02;
        stk::math::Vector3d centroid = stk::math::Vector3d::ZERO;
        for (const auto & x : nodeCoords) centroid += x;
        centroid /= nodeCoords.size();
        for (const auto & p : featurePoints)
          if ((centroid - p).length() < nearFeatureRadius)
          {
            worstNear = std::min(worstNear, quality);
            break;
          }
        // The element as its block and its sorted vertices, rounded: the same wherever it is owned.
        std::vector<std::array<long long, 3>> vertices;
        for (const auto & x : nodeCoords)
          vertices.push_back({{std::llround(x[0] * 1.e9), std::llround(x[1] * 1.e9), std::llround(x[2] * 1.e9)}});
        std::sort(vertices.begin(), vertices.end());
        std::string key = blockName;
        for (const auto & v : vertices)
          for (const long long c : v) key += " " + std::to_string(c);
        digest += std::hash<std::string>{}(key);
      }
    }

    // The interface sides, as facets, and their nodes' distances from the surfaces.
    std::vector<std::vector<stk::math::Vector3d>> sides;
    double farthestNode = 0.;
    for (const auto * bucket : mesh.get_buckets(meta.side_rank(), phaseSupport.get_all_interface_surfaces_selector() & ownedActive))
    {
      for (const auto side : *bucket)
      {
        std::vector<stk::math::Vector3d> sideCoords;
        for (const auto node : StkMeshEntities{mesh.begin_nodes(side), mesh.end_nodes(side)})
          sideCoords.push_back(get_vector_field(mesh, coordsField, node, dim));
        sideCoords.resize(dim);
        for (const auto & x : sideCoords)
        {
          double nearest = std::numeric_limits<double>::max();
          for (const Surface * surface : surfaces) nearest = std::min(nearest, std::abs(surface->point_signed_distance(x)));
          farthestNode = std::max(farthestNode, nearest);
        }
        sides.push_back(sideCoords);
      }
    }
    std::vector<double> localNearest(featurePoints.size(), std::numeric_limits<double>::max());
    for (size_t i = 0; i < featurePoints.size(); ++i)
      for (const auto & side : sides)
      {
        const double d2 = (dim == 3) ? Facet3d(side[0], side[1], side[2]).point_distance_squared(featurePoints[i]) :
                                       Facet2d(side[0], side[1]).point_distance_squared(featurePoints[i]);
        localNearest[i] = std::min(localNearest[i], d2);
      }
    std::vector<double> nearest(featurePoints.size());
    if (!featurePoints.empty())
      stk::all_reduce_min(mesh.parallel(), localNearest.data(), nearest.data(), nearest.size());
    for (const double d2 : nearest) measures.farthestFeaturePointFromInterface = std::max(measures.farthestFeaturePointFromInterface, std::sqrt(d2));

    const size_t localCounts[3] = {measures.numBelow01, measures.numBelow02, measures.numElements};
    size_t counts[3];
    stk::all_reduce_sum(mesh.parallel(), localCounts, counts, 3);
    measures.numBelow01 = counts[0];
    measures.numBelow02 = counts[1];
    measures.numElements = counts[2];
    stk::all_reduce_min(mesh.parallel(), &worstNear, &measures.worstNearFeatures, 1);
    stk::all_reduce_max(mesh.parallel(), &farthestNode, &measures.farthestInterfaceNodeFromSurfaces, 1);
    const unsigned long localDigest = digest;
    unsigned long globalDigest = 0;
    stk::all_reduce_sum(mesh.parallel(), &localDigest, &globalDigest, 1);
    measures.digest = globalDigest;
    return measures;
  }

  // Collective.  After decomposing, the volume of the elsewhere phase where isPointIncluded accepts, by sampling each
  // element at numSamplesPerEdge points along each edge (so that a thin element only partly included counts).
  double elsewhere_volume_in_region(const std::function<bool(const stk::math::Vector3d &)> & isPointIncluded,
      const unsigned numSamplesPerEdge = 12)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    const Phase_Support & phaseSupport = Phase_Support::get(meta);
    const stk::mesh::Selector elsewhere = meta.locally_owned_part() & AuxMetaData::get(meta).active_part() &
        phaseSupport.get_selector_of_blocks_with_phase(LSPerBoundingSurfacePolicy::elsewhere_phase_tag(myNumSurfaces));
    const FieldRef coordsField(meta.coordinate_field());
    const unsigned dim = meta.spatial_dimension();
    const unsigned n = numSamplesPerEdge;
    double volume = 0.;
    std::vector<stk::math::Vector3d> nodeCoords;
    for (const auto * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, elsewhere))
    {
      for (const auto elem : *bucket)
      {
        nodeCoords.clear();
        for (const auto node : StkMeshEntities{mesh.begin_nodes(elem), mesh.end_nodes(elem)})
          nodeCoords.push_back(get_vector_field(mesh, coordsField, node, dim));
        unsigned numIncluded = 0;
        unsigned numSamples = 0;
        for (unsigned i = 0; i <= n; ++i)
          for (unsigned j = 0; i + j <= n; ++j)
            for (unsigned k = 0; i + j + k <= n; ++k)
            {
              if (dim == 2 && k > 0) break;
              const double wi = (i + 0.5) / (n + 1.5), wj = (j + 0.5) / (n + 1.5), wk = (dim == 3) ? (k + 0.5) / (n + 1.5) : 0.;
              const stk::math::Vector3d x = (1. - wi - wj - wk) * nodeCoords[0] + wi * nodeCoords[1] + wj * nodeCoords[2] +
                  ((dim == 3) ? wk * nodeCoords[3] : stk::math::Vector3d::ZERO);
              ++numSamples;
              if (isPointIncluded(x)) ++numIncluded;
            }
        if (numIncluded > 0) volume += compute_tri_or_tet_volume(nodeCoords) * numIncluded / numSamples;
      }
    }
    all_reduce_sum(mesh.parallel(), volume);
    return volume;
  }

  // Collective.  After decomposing, the volume of the elsewhere phase in the elements whose centroids
  // isCentroidIncluded accepts.
  double elsewhere_volume_where(const std::function<bool(const stk::math::Vector3d &)> & isCentroidIncluded)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    const Phase_Support & phaseSupport = Phase_Support::get(meta);
    const stk::mesh::Selector elsewhere = meta.locally_owned_part() & AuxMetaData::get(meta).active_part() &
        phaseSupport.get_selector_of_blocks_with_phase(LSPerBoundingSurfacePolicy::elsewhere_phase_tag(myNumSurfaces));
    const FieldRef coordsField(meta.coordinate_field());
    const unsigned dim = meta.spatial_dimension();
    double volume = 0.;
    std::vector<stk::math::Vector3d> nodeCoords;
    for (const auto * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, elsewhere))
    {
      for (const auto elem : *bucket)
      {
        nodeCoords.clear();
        stk::math::Vector3d centroid = stk::math::Vector3d::ZERO;
        for (const auto node : StkMeshEntities{mesh.begin_nodes(elem), mesh.end_nodes(elem)})
        {
          nodeCoords.push_back(get_vector_field(mesh, coordsField, node, dim));
          centroid += nodeCoords.back();
        }
        centroid /= nodeCoords.size();
        if (isCentroidIncluded(centroid)) volume += compute_tri_or_tet_volume(nodeCoords);
      }
    }
    all_reduce_sum(mesh.parallel(), volume);
    return volume;
  }

  // Collective.  After decomposing, the number of nodes on elements of the phases inside both surfaces: where those
  // phases touch.
  size_t num_nodes_touching_phases_of_both_surfaces(const unsigned surface0, const unsigned surface1)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    const Phase_Support & phaseSupport = Phase_Support::get(meta);
    const std::vector<Surface_Identifier> surfaceIdentifiers = surface_identifiers();
    const stk::mesh::Selector active = AuxMetaData::get(meta).active_part();
    const stk::mesh::Selector inside0 = phaseSupport.get_negative_levelset_block_selector(surfaceIdentifiers[surface0]) & active;
    const stk::mesh::Selector inside1 = phaseSupport.get_negative_levelset_block_selector(surfaceIdentifiers[surface1]) & active;
    size_t numTouching = 0;
    for (const auto * bucket : mesh.get_buckets(stk::topology::NODE_RANK, meta.locally_owned_part()))
    {
      for (const auto node : *bucket)
      {
        bool isOnInside0 = false;
        bool isOnInside1 = false;
        for (const auto elem : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
        {
          isOnInside0 = isOnInside0 || inside0(mesh.bucket(elem));
          isOnInside1 = isOnInside1 || inside1(mesh.bucket(elem));
        }
        if (isOnInside0 && isOnInside1) ++numTouching;
      }
    }
    size_t globalNumTouching = 0;
    stk::all_reduce_sum(mesh.parallel(), &numTouching, &globalNumTouching, 1);
    return globalNumTouching;
  }

  // After decomposing, the decomposition's node for the mesh node at x on this processor, or nullptr.
  const SubElementNode * decomposed_mesh_node_at(const stk::math::Vector3d & x)
  {
    stk::mesh::BulkData & mesh = myBBoxMesh.bulk_data();
    const FieldRef coordsField(myBBoxMesh.meta_data().coordinate_field());
    const unsigned dim = myBBoxMesh.meta_data().spatial_dimension();
    for (const auto * bucket : mesh.buckets(stk::topology::NODE_RANK))
      for (const auto node : *bucket)
        if ((get_vector_field(mesh, coordsField, node, dim) - x).length() < 1.e-6)
          return CDMesh::get_decomposed_mesh(mesh).get_mesh_node(mesh.identifier(node));
    return nullptr;
  }

  // The CDFEM settings, for tests that change them before decomposing.
  CDFEM_Support & cdfem_support() { return CDFEM_Support::get(myBBoxMesh.meta_data()); }

  // Whether CDFEM would decompose the mesh again for the surfaces, as an application asks before each
  // step.
  bool does_decomposition_need_update(const std::vector<const Surface *> & surfaces)
  {
    const stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    const AnalyticSurfaceInterfaceGeometry geometry(surface_identifiers(),
        surfaces,
        AuxMetaData::get(meta).active_part(),
        CDFEM_Support::get(meta),
        Phase_Support::get(meta));
    return CDMesh::decomposition_needs_update(myBBoxMesh.bulk_data(), geometry);
  }

  stk::mesh::BulkData & bulk_data() { return myBBoxMesh.bulk_data(); }

private:
  std::vector<Surface_Identifier> surface_identifiers() const
  {
    std::vector<Surface_Identifier> surfaceIdentifiers;
    for (unsigned i = 0; i < myNumSurfaces; ++i)
      surfaceIdentifiers.push_back(myLSFields[i].identifier);
    return surfaceIdentifiers;
  }

  BoundingBoxMesh myBBoxMesh;
  unsigned myNumSurfaces;
  std::vector<LS_Field> myLSFields;
};

inline const BoundingBoxMesh::BoundingBoxType matingDomain(stk::math::Vector3d(-1., -1., -1.), stk::math::Vector3d(1., 1., 1.));
inline const stk::math::Vector3d matingCuboidDimensions(1.0, 0.7, 0.8);
inline const Cuboid matingCuboid(stk::math::Vector3d(0.03, -0.02, 0.05), matingCuboidDimensions, stk::math::Vector3d(0.3, 0.5, 0.2));
inline const BoundingBoxMesh::BoundingBoxType matingSquareDomain(stk::math::Vector3d(-1., -1., 0.), stk::math::Vector3d(1., 1., 0.));
inline const stk::math::Vector3d matingRectangleCenter(0.03, -0.02, 0.);
inline const std::array<double, 2> matingRectangleDimensions{{1.0, 0.7}};
inline constexpr double matingRectangleAngle = 0.3;

// The volume of each half, the area of its interface (its whole boundary), the volume of the elsewhere
// phase, and the area of all the interfaces (with the middle face between the halves once), within relTol
// of the exact ones.
inline void expect_halves_of_cuboid(const MatingDecompositionMeasures & measures, const double relTol)
{
  const stk::math::Vector3d & d = matingCuboidDimensions;
  const double halfVolume = 0.5 * d[0] * d[1] * d[2];
  const double middleFaceArea = d[0] * d[1];
  const double halfAreaWithElsewhere = d[0] * d[1] + d[0] * d[2] + d[1] * d[2];
  const double halfArea = halfAreaWithElsewhere + middleFaceArea;
  const double domainVolume = 8.;
  for (unsigned i = 0; i < 2; ++i)
  {
    EXPECT_NEAR(halfVolume, measures.phaseVolumes[i], relTol * halfVolume) << "half " << i;
    EXPECT_NEAR(halfArea, measures.phaseInterfaceAreas[i], relTol * halfArea) << "half " << i;
  }
  EXPECT_NEAR(domainVolume - 2. * halfVolume, measures.elsewhereVolume, relTol * domainVolume);
  const double allInterfacesArea = 2. * halfAreaWithElsewhere + middleFaceArea;
  EXPECT_NEAR(allInterfacesArea, measures.allInterfacesArea, relTol * allInterfacesArea);
  EXPECT_LT(0., measures.worstQuality);
}

// As expect_halves_of_cuboid, for the halves of the rectangle in 2D (areas and lengths).
inline void expect_halves_of_rectangle(const MatingDecompositionMeasures & measures, const double relTol)
{
  const std::array<double, 2> & d = matingRectangleDimensions;
  const double halfArea = 0.5 * d[0] * d[1];
  const double middleSegmentLength = d[0];
  const double halfLengthWithElsewhere = d[0] + d[1];
  const double halfLength = halfLengthWithElsewhere + middleSegmentLength;
  const double domainArea = 4.;
  for (unsigned i = 0; i < 2; ++i)
  {
    EXPECT_NEAR(halfArea, measures.phaseVolumes[i], relTol * halfArea) << "half " << i;
    EXPECT_NEAR(halfLength, measures.phaseInterfaceAreas[i], relTol * halfLength) << "half " << i;
  }
  EXPECT_NEAR(domainArea - 2. * halfArea, measures.elsewhereVolume, relTol * domainArea);
  const double allInterfacesLength = 2. * halfLengthWithElsewhere + middleSegmentLength;
  EXPECT_NEAR(allInterfacesLength, measures.allInterfacesArea, relTol * allInterfacesLength);
  EXPECT_LT(0., measures.worstQuality);
}

} // namespace krino

#endif /* KRINO_KRINO_DECOMP_UNIT_TESTS_AKRI_UNIT_MATINGSURFACESDECOMPOSITION_HPP_ */
