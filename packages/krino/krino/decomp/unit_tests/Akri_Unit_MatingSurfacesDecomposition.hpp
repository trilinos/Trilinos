// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_DECOMP_UNIT_TESTS_AKRI_UNIT_MATINGSURFACESDECOMPOSITION_HPP_
#define KRINO_KRINO_DECOMP_UNIT_TESTS_AKRI_UNIT_MATINGSURFACESDECOMPOSITION_HPP_

#include <array>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_AllReduce.hpp>
#include <Akri_AnalyticSurf.hpp>
#include <Akri_AnalyticSurfaceInterfaceGeometry.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh.hpp>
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
      const stk::topology elemTopology = stk::topology::TETRAHEDRON_4)
      : myBBoxMesh(elemTopology, MPI_COMM_WORLD), myNumSurfaces(numSurfaces)
  {
    stk::mesh::MetaData & meta = myBBoxMesh.meta_data();
    myLSFields = LSPerBoundingSurfacePolicy::setup_levelsets_on_all_blocks(meta, numSurfaces);

    CDFEM_Support & cdfemSupport = CDFEM_Support::get(meta);
    cdfemSupport.set_coords_field(meta.coordinate_field());
    cdfemSupport.set_cdfem_edge_degeneracy_handling(edgeDegeneracyHandling);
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
