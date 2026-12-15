// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_RCP.hpp>
#include <Teuchos_TimeMonitor.hpp>

#include <sstream>

#include "Panzer_CellData.hpp"
#include "Panzer_IntegrationRule.hpp"
#include "Panzer_IntegrationValues2.hpp"
#include "Panzer_ArrayTraits.hpp"
#include "Panzer_CommonArrayFactories.hpp"
#include "Panzer_SubcellConnectivity.hpp"
#include "Panzer_LocalMeshInfo.hpp"
#include "Panzer_BasisIRLayout.hpp"
#include "Panzer_BasisValues2.hpp"
#include "Panzer_PureBasis.hpp"
#include "Panzer_Workset.hpp"
#include "Panzer_WorksetNeeds.hpp"
#include "Panzer_Workset_Builder_decl.hpp"

using Teuchos::RCP;
using Teuchos::rcp;
using panzer::IntegrationRule;

namespace panzer {

  static PHX::MDField<double,Cell,NODE,Dim>
  buildUnitQuadNodeCoordinates(const int num_cells,
                               const int num_nodes)
  {
    const int base_cell_dimension = 2;
    panzer::MDFieldArrayFactory af("prefix_",true);
    auto node_coordinates = af.buildStaticArray<double,Cell,NODE,Dim>("nc",num_cells,num_nodes,base_cell_dimension);

    typedef panzer::ArrayTraits<double,PHX::MDField<double> >::size_type size_type;
    const size_type x = 0;
    const size_type y = 1;
    auto node_coordinates_k = node_coordinates.get_view();
    Kokkos::parallel_for("initialize unit quad node coords",node_coordinates.extent(0),
                         KOKKOS_LAMBDA (const int cell) {
      node_coordinates_k(cell,0,x) = 0.0;
      node_coordinates_k(cell,0,y) = 0.0;
      node_coordinates_k(cell,1,x) = 1.0;
      node_coordinates_k(cell,1,y) = 0.0;
      node_coordinates_k(cell,2,x) = 1.0;
      node_coordinates_k(cell,2,y) = 1.0;
      node_coordinates_k(cell,3,x) = 0.0;
      node_coordinates_k(cell,3,y) = 1.0;
    });

    return node_coordinates;
  }

  template <typename ViewA, typename ViewB>
  static void
  testFloatingEqualityRank2(const ViewA& expected,
                            const ViewB& actual,
                            const double tolerance,
                            Teuchos::FancyOStream& out,
                            bool& success)
  {
    TEST_EQUALITY(expected.extent_int(0), actual.extent_int(0));
    TEST_EQUALITY(expected.extent_int(1), actual.extent_int(1));
    for(int i=0; i<expected.extent_int(0); ++i)
      for(int j=0; j<expected.extent_int(1); ++j)
        TEST_FLOATING_EQUALITY(expected(i,j), actual(i,j), tolerance);
  }

  template <typename ViewA, typename ViewB>
  static void
  testFloatingEqualityRank3(const ViewA& expected,
                            const ViewB& actual,
                            const double tolerance,
                            Teuchos::FancyOStream& out,
                            bool& success)
  {
    TEST_EQUALITY(expected.extent_int(0), actual.extent_int(0));
    TEST_EQUALITY(expected.extent_int(1), actual.extent_int(1));
    TEST_EQUALITY(expected.extent_int(2), actual.extent_int(2));
    for(int i=0; i<expected.extent_int(0); ++i)
      for(int j=0; j<expected.extent_int(1); ++j)
        for(int k=0; k<expected.extent_int(2); ++k)
          TEST_FLOATING_EQUALITY(expected(i,j,k), actual(i,j,k), tolerance);
  }

  template <typename ViewA, typename ViewB>
  static void
  testFloatingEqualityRank4(const ViewA& expected,
                            const ViewB& actual,
                            const double tolerance,
                            Teuchos::FancyOStream& out,
                            bool& success)
  {
    TEST_EQUALITY(expected.extent_int(0), actual.extent_int(0));
    TEST_EQUALITY(expected.extent_int(1), actual.extent_int(1));
    TEST_EQUALITY(expected.extent_int(2), actual.extent_int(2));
    TEST_EQUALITY(expected.extent_int(3), actual.extent_int(3));
    for(int i=0; i<expected.extent_int(0); ++i)
      for(int j=0; j<expected.extent_int(1); ++j)
        for(int k=0; k<expected.extent_int(2); ++k)
          for(int l=0; l<expected.extent_int(3); ++l)
            TEST_FLOATING_EQUALITY(expected(i,j,k,l), actual(i,j,k,l), tolerance);
  }

  TEUCHOS_UNIT_TEST(integration_values, volume)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 20;
    const int base_cell_dimension = 2;
    const panzer::CellData cell_data(num_cells,topo);

    const int cubature_degree = 2;
    RCP<IntegrationRule> int_rule =
      rcp(new IntegrationRule(cubature_degree, cell_data));

    panzer::MDFieldArrayFactory af("prefix_",true);

    const int num_nodes = int_rule->topology->getNodeCount();
    PHX::MDField<double,Cell,NODE,Dim> node_coordinates
        = af.buildStaticArray<double,Cell,NODE,Dim>("nc",num_cells, num_nodes, base_cell_dimension);

    // Set up node coordinates.  Here we assume the following
    // ordering.  This needs to be consistent with shards topology,
    // otherwise we will get negative determinates

    // 3(0,1)---2(1,1)
    //   |    0  |
    //   |       |
    // 0(0,0)---1(1,0)

    typedef panzer::ArrayTraits<double,PHX::MDField<double> >::size_type size_type;
    const size_type x = 0;
    const size_type y = 1;
    auto node_coordinates_k = node_coordinates.get_view();
    Kokkos::parallel_for("initialize node coords",node_coordinates.extent(0),
                         KOKKOS_LAMBDA (const int cell) {
      node_coordinates_k(cell,0,x) = 0.0;
      node_coordinates_k(cell,0,y) = 0.0;
      node_coordinates_k(cell,1,x) = 1.0;
      node_coordinates_k(cell,1,y) = 0.0;
      node_coordinates_k(cell,2,x) = 1.0;
      node_coordinates_k(cell,2,y) = 1.0;
      node_coordinates_k(cell,3,x) = 0.0;
      node_coordinates_k(cell,3,y) = 1.0;
    });

    panzer::IntegrationValues2<double> int_values("prefix_");
    int_values.setup(int_rule, node_coordinates);

    TEST_EQUALITY(int_values.getCubaturePoints().extent(1), 4);
    double realspace_x_coord = (1.0/std::sqrt(3.0) + 1.0) / 2.0;
    double realspace_y_coord = (1.0/std::sqrt(3.0) + 1.0) / 2.0;
    auto tmp_coords = int_values.getCubaturePoints();
    auto tmp_coords_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),tmp_coords.get_view());
    TEST_FLOATING_EQUALITY(tmp_coords_host(0,0,0),
                           realspace_x_coord, 1.0e-8);
    TEST_FLOATING_EQUALITY(tmp_coords_host(0,0,1),
                           realspace_y_coord, 1.0e-8);
  }

  // Mirrors the placeholder values buildWorksets() creates for an element
  // block with no local cells: arrays are allocated but never evaluated.
  static void
  testEmptyWorksetGetters(const RCP<IntegrationRule> & int_rule,
                          Teuchos::FancyOStream& out,
                          bool& success)
  {
    using ID = panzer::IntegrationDescriptor;
    const bool is_cv = (int_rule->getType() == ID::CV_VOLUME) or
                       (int_rule->getType() == ID::CV_SIDE) or
                       (int_rule->getType() == ID::CV_BOUNDARY);

    panzer::IntegrationValues2<double> int_values("",true);
    int_values.setupArrays(int_rule);

    TEST_NOTHROW(int_values.getCubaturePointsRef());
    TEST_NOTHROW(int_values.getCubaturePoints());
    TEST_NOTHROW(int_values.getJacobian());
    TEST_NOTHROW(int_values.getJacobianDeterminant());
    TEST_NOTHROW(int_values.getJacobianInverse());

    if(int_rule->cv_type == "side") {
      TEST_NOTHROW(int_values.getWeightedNormals());
    }
    else {
      TEST_NOTHROW(int_values.getWeightedMeasure());
      TEST_EQUALITY(int_values.getWeightedMeasure().extent_int(1), int_rule->num_points);
    }

    if(not is_cv) {
      TEST_NOTHROW(int_values.getCovarientMatrix());
      TEST_NOTHROW(int_values.getContravarientMatrix());
      TEST_NOTHROW(int_values.getNormContravarientMatrix());
    }
  }

  TEUCHOS_UNIT_TEST(integration_values, empty_workset_lazy_getters)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int workset_size = 10;
    const panzer::CellData cell_data(workset_size,topo);
    const panzer::CellData side_cell_data(workset_size,1,topo);

    out << "volume" << std::endl;
    testEmptyWorksetGetters(rcp(new IntegrationRule(2, cell_data)), out, success);
    out << "side" << std::endl;
    testEmptyWorksetGetters(rcp(new IntegrationRule(2, side_cell_data)), out, success);
    out << "cv volume" << std::endl;
    testEmptyWorksetGetters(rcp(new IntegrationRule(cell_data, "volume")), out, success);
    out << "cv side" << std::endl;
    testEmptyWorksetGetters(rcp(new IntegrationRule(cell_data, "side")), out, success);
    out << "cv boundary" << std::endl;
    testEmptyWorksetGetters(rcp(new IntegrationRule(side_cell_data, "boundary")), out, success);
  }

  TEUCHOS_UNIT_TEST(integration_values, print_does_not_evaluate)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 2;
    const panzer::CellData cell_data(num_cells,topo);
    RCP<IntegrationRule> int_rule = rcp(new IntegrationRule(2, cell_data));
    const auto node_coordinates = buildUnitQuadNodeCoordinates(num_cells,int_rule->topology->getNodeCount());

    panzer::IntegrationValues2<double> int_values("prefix_");
    int_values.setup(int_rule, node_coordinates);

    // Printing twice checks that the first print did not cache anything
    std::ostringstream before, before_again;
    int_values.print(before);
    int_values.print(before_again);
    TEST_EQUALITY(before.str(), before_again.str());
    TEST_ASSERT(before.str().find("    jac:\n") == std::string::npos);
    TEST_ASSERT(before.str().find("    weighted_measure:\n") == std::string::npos);

    int_values.getJacobian();

    std::ostringstream after;
    int_values.print(after);
    TEST_ASSERT(after.str().find("    jac:\n") != std::string::npos);
    TEST_ASSERT(after.str().find("    jac_det:\n") == std::string::npos);
    TEST_ASSERT(after.str().find("    weighted_measure:\n") == std::string::npos);
  }

  TEUCHOS_UNIT_TEST(integration_values, lazy_getter_cache_control)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 2;
    const int base_cell_dimension = 2;
    const panzer::CellData cell_data(num_cells,topo);

    const int cubature_degree = 2;
    RCP<IntegrationRule> int_rule =
      rcp(new IntegrationRule(cubature_degree, cell_data));

    const int num_nodes = int_rule->topology->getNodeCount();
    PHX::MDField<double,Cell,NODE,Dim> node_coordinates("nc","nc",num_cells,num_nodes,base_cell_dimension);

    typedef panzer::ArrayTraits<double,PHX::MDField<double> >::size_type size_type;
    const size_type x = 0;
    const size_type y = 1;
    auto node_coordinates_k = node_coordinates.get_view();
    Kokkos::parallel_for("initialize node coords for lazy cache test",node_coordinates.extent(0),
                         KOKKOS_LAMBDA (const int cell) {
      node_coordinates_k(cell,0,x) = 0.0;
      node_coordinates_k(cell,0,y) = 0.0;
      node_coordinates_k(cell,1,x) = 1.0;
      node_coordinates_k(cell,1,y) = 0.0;
      node_coordinates_k(cell,2,x) = 1.0;
      node_coordinates_k(cell,2,y) = 1.0;
      node_coordinates_k(cell,3,x) = 0.0;
      node_coordinates_k(cell,3,y) = 1.0;
    });

    panzer::IntegrationValues2<double> int_values("prefix_");
    int_values.setup(int_rule, node_coordinates);

    auto uncached_jac = int_values.getJacobian(CacheValues::No);
    TEST_EQUALITY(uncached_jac.extent(0), num_cells);

    auto cached_jac = int_values.getJacobian(CacheValues::Yes);
    TEST_EQUALITY(cached_jac.extent(0), num_cells);

    auto cached_jac_again = int_values.getJacobian(CacheValues::Yes);
    TEST_EQUALITY(cached_jac_again.get_view().data(), cached_jac.get_view().data());

    auto cached_ref_points =
      int_values.getUniformCubaturePointsRef(CacheValues::Yes,
                                             ForceRecompute::No,
                                             ApplyPermutation::No);
    auto cached_weights =
      int_values.getUniformCubatureWeightsRef(CacheValues::Yes,
                                              ForceRecompute::No,
                                              ApplyPermutation::No);
    TEST_EQUALITY(cached_ref_points.extent_int(0), int_rule->num_points);
    TEST_EQUALITY(cached_weights.extent_int(0), int_rule->num_points);

    int_values.releaseCachedData();

    auto rebuilt_cached_jac = int_values.getJacobian(CacheValues::Yes);
    TEST_EQUALITY(rebuilt_cached_jac.extent(0), num_cells);

    // Without an explicit CacheDependencies, getters use the runtime default (Yes)
    TEST_ASSERT(getDefaultCacheDependencies() == CacheDependencies::Yes);
    panzer::IntegrationValues2<double> default_values("prefix_");
    default_values.setup(int_rule, node_coordinates);
    default_values.getJacobianInverse(CacheValues::Yes);
    {
      std::ostringstream os;
      default_values.print(os);
      TEST_ASSERT(os.str().find("    jac_inv:\n") != std::string::npos);
      TEST_ASSERT(os.str().find("    jac:\n") != std::string::npos);
    }

    panzer::IntegrationValues2<double> no_dependency_values("prefix_");
    no_dependency_values.setup(int_rule, node_coordinates);
    no_dependency_values.getJacobianInverse(CacheValues::Yes, ForceRecompute::No, CacheDependencies::No);
    {
      std::ostringstream os;
      no_dependency_values.print(os);
      TEST_ASSERT(os.str().find("    jac_inv:\n") != std::string::npos);
      TEST_ASSERT(os.str().find("    jac:\n") == std::string::npos);
    }

    // Changing the runtime default changes getters that do not take CacheDependencies
    setDefaultCacheDependencies(CacheDependencies::No);
    {
      panzer::IntegrationValues2<double> toggled_values("prefix_");
      toggled_values.setup(int_rule, node_coordinates);
      toggled_values.getJacobianInverse(CacheValues::Yes);
      std::ostringstream os;
      toggled_values.print(os);
      TEST_ASSERT(os.str().find("    jac:\n") == std::string::npos);
    }
    setDefaultCacheDependencies(CacheDependencies::Yes);

    // Control volume Jacobians depend on the reference points
    RCP<IntegrationRule> cv_rule = rcp(new IntegrationRule(cell_data, "volume"));
    for(const auto cache_dependencies : {CacheDependencies::No, CacheDependencies::Yes}) {
      panzer::IntegrationValues2<double> cv_values("prefix_");
      cv_values.setup(cv_rule, node_coordinates);
      cv_values.getJacobian(CacheValues::Yes, ForceRecompute::No, cache_dependencies);
      std::ostringstream os;
      cv_values.print(os);
      TEST_ASSERT(os.str().find("    jac:\n") != std::string::npos);
      const bool ref_points_cached = os.str().find("    ref_ip_coordinates:\n") != std::string::npos;
      TEST_EQUALITY(ref_points_cached, cache_dependencies == CacheDependencies::Yes);
    }

    panzer::IntegrationValues2<double> det_values("prefix_");
    det_values.setup(int_rule, node_coordinates);

    auto uncached_det_with_cached_dependencies =
      det_values.getJacobianDeterminant(CacheValues::No,
                                        ForceRecompute::No,
                                        CacheDependencies::Yes);
    TEST_EQUALITY(uncached_det_with_cached_dependencies.extent(0), num_cells);

    panzer::IntegrationValues2<double> det_values_default_cache("prefix_");
    det_values_default_cache.setup(int_rule, node_coordinates);

    auto cached_det_default =
      det_values_default_cache.getJacobianDeterminant(CacheValues::Yes,
                                                      ForceRecompute::No);
    TEST_EQUALITY(cached_det_default.extent(0), num_cells);

    panzer::IntegrationValues2<double> det_values_without_dependencies("prefix_");
    det_values_without_dependencies.setup(int_rule, node_coordinates);

    auto cached_det_without_dependencies =
      det_values_without_dependencies.getJacobianDeterminant(CacheValues::Yes,
                                                             ForceRecompute::No,
                                                             CacheDependencies::No);
    TEST_EQUALITY(cached_det_without_dependencies.extent(0), num_cells);

    panzer::IntegrationValues2<double> det_values_with_dependencies("prefix_");
    det_values_with_dependencies.setup(int_rule, node_coordinates);

    auto cached_det_with_dependencies =
      det_values_with_dependencies.getJacobianDeterminant(CacheValues::Yes,
                                                          ForceRecompute::No,
                                                          CacheDependencies::Yes);
    TEST_EQUALITY(cached_det_with_dependencies.extent(0), num_cells);

    panzer::IntegrationValues2<double> weighted_values("prefix_");
    weighted_values.setup(int_rule, node_coordinates);

    auto uncached_weighted_with_cached_dependencies =
      weighted_values.getWeightedMeasure(CacheValues::No,
                                         ForceRecompute::No,
                                         CacheDependencies::Yes);
    TEST_EQUALITY(uncached_weighted_with_cached_dependencies.extent(0), num_cells);

    panzer::IntegrationValues2<double> weighted_values_default_cache("prefix_");
    weighted_values_default_cache.setup(int_rule, node_coordinates);

    auto cached_weighted_default =
      weighted_values_default_cache.getWeightedMeasure(CacheValues::Yes,
                                                       ForceRecompute::No);
    TEST_EQUALITY(cached_weighted_default.extent(0), num_cells);

    panzer::IntegrationValues2<double> weighted_values_without_dependencies("prefix_");
    weighted_values_without_dependencies.setup(int_rule, node_coordinates);

    auto cached_weighted_without_dependencies =
      weighted_values_without_dependencies.getWeightedMeasure(CacheValues::Yes,
                                                              ForceRecompute::No,
                                                              CacheDependencies::No);
    TEST_EQUALITY(cached_weighted_without_dependencies.extent(0), num_cells);

    panzer::IntegrationValues2<double> weighted_values_with_dependencies("prefix_");
    weighted_values_with_dependencies.setup(int_rule, node_coordinates);

    auto cached_weighted_with_dependencies =
      weighted_values_with_dependencies.getWeightedMeasure(CacheValues::Yes,
                                                           ForceRecompute::No,
                                                           CacheDependencies::Yes);
    TEST_EQUALITY(cached_weighted_with_dependencies.extent(0), num_cells);

    weighted_values_with_dependencies.releaseCachedData();

    auto rebuilt_cached_weighted =
      weighted_values_with_dependencies.getWeightedMeasure(CacheValues::Yes,
                                                           ForceRecompute::No,
                                                           CacheDependencies::Yes);
    TEST_EQUALITY(rebuilt_cached_weighted.extent(0), num_cells);
  }

  TEUCHOS_UNIT_TEST(integration_values, geometry_metric_release_rebuild)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 2;
    const panzer::CellData cell_data(num_cells,topo);

    const int cubature_degree = 2;
    RCP<IntegrationRule> int_rule =
      rcp(new IntegrationRule(cubature_degree, cell_data));

    const int num_nodes = int_rule->topology->getNodeCount();
    auto node_coordinates = buildUnitQuadNodeCoordinates(num_cells,num_nodes);

    panzer::IntegrationValues2<double> int_values("prefix_");
    int_values.setup(int_rule, node_coordinates);

    auto cached_jacobian = int_values.getJacobian(CacheValues::Yes);
    auto cached_jacobian_inverse =
      int_values.getJacobianInverse(CacheValues::Yes,
                                    ForceRecompute::No,
                                    CacheDependencies::Yes);
    auto cached_jacobian_determinant =
      int_values.getJacobianDeterminant(CacheValues::Yes,
                                        ForceRecompute::No,
                                        CacheDependencies::Yes);
    auto cached_weighted_measure =
      int_values.getWeightedMeasure(CacheValues::Yes,
                                    ForceRecompute::No,
                                    CacheDependencies::Yes);
    auto cached_covarient =
      int_values.getCovarientMatrix(CacheValues::Yes,
                                    ForceRecompute::No,
                                    CacheDependencies::Yes);
    auto cached_contravarient =
      int_values.getContravarientMatrix(CacheValues::Yes,
                                        ForceRecompute::No,
                                        CacheDependencies::Yes);
    auto cached_norm_contravarient =
      int_values.getNormContravarientMatrix(CacheValues::Yes,
                                            ForceRecompute::No,
                                            CacheDependencies::Yes);

    auto cached_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_jacobian.get_view());
    auto cached_jacobian_inverse_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_jacobian_inverse.get_view());
    auto cached_jacobian_determinant_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_jacobian_determinant.get_view());
    auto cached_weighted_measure_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_weighted_measure.get_view());
    auto cached_covarient_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_covarient.get_view());
    auto cached_contravarient_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_contravarient.get_view());
    auto cached_norm_contravarient_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_norm_contravarient.get_view());

    int_values.releaseCachedData();

    TEST_NOTHROW(int_values.getJacobian(CacheValues::Yes));
    TEST_NOTHROW(int_values.getJacobianInverse(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes));
    TEST_NOTHROW(int_values.getJacobianDeterminant(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes));
    TEST_NOTHROW(int_values.getWeightedMeasure(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes));
    TEST_NOTHROW(int_values.getCovarientMatrix(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes));
    TEST_NOTHROW(int_values.getContravarientMatrix(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes));
    TEST_NOTHROW(int_values.getNormContravarientMatrix(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes));

    auto rebuilt_jacobian = int_values.getJacobian(CacheValues::Yes);
    auto rebuilt_jacobian_inverse = int_values.getJacobianInverse(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes);
    auto rebuilt_jacobian_determinant = int_values.getJacobianDeterminant(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes);
    auto rebuilt_weighted_measure = int_values.getWeightedMeasure(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes);
    auto rebuilt_covarient = int_values.getCovarientMatrix(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes);
    auto rebuilt_contravarient = int_values.getContravarientMatrix(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes);
    auto rebuilt_norm_contravarient = int_values.getNormContravarientMatrix(CacheValues::Yes, ForceRecompute::No, CacheDependencies::Yes);

    TEST_EQUALITY(rebuilt_jacobian.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_jacobian_inverse.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_jacobian_determinant.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_weighted_measure.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_covarient.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_contravarient.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_norm_contravarient.extent(0), num_cells);

    auto rebuilt_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_jacobian.get_view());
    auto rebuilt_jacobian_inverse_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_jacobian_inverse.get_view());
    auto rebuilt_jacobian_determinant_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_jacobian_determinant.get_view());
    auto rebuilt_weighted_measure_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_weighted_measure.get_view());
    auto rebuilt_covarient_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_covarient.get_view());
    auto rebuilt_contravarient_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_contravarient.get_view());
    auto rebuilt_norm_contravarient_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_norm_contravarient.get_view());

    testFloatingEqualityRank4(cached_jacobian_host, rebuilt_jacobian_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(cached_jacobian_inverse_host, rebuilt_jacobian_inverse_host, 1.0e-14, out, success);
    testFloatingEqualityRank2(cached_jacobian_determinant_host, rebuilt_jacobian_determinant_host, 1.0e-14, out, success);
    testFloatingEqualityRank2(cached_weighted_measure_host, rebuilt_weighted_measure_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(cached_covarient_host, rebuilt_covarient_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(cached_contravarient_host, rebuilt_contravarient_host, 1.0e-14, out, success);
    testFloatingEqualityRank2(cached_norm_contravarient_host, rebuilt_norm_contravarient_host, 1.0e-14, out, success);
  }

  TEUCHOS_UNIT_TEST(integration_values, control_volume)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 20;
    const int base_cell_dimension = 2;
    const panzer::CellData cell_data(num_cells,topo);

    std::string cv_type = "volume";
    RCP<IntegrationRule> int_rule_vol =
      rcp(new IntegrationRule(cell_data, cv_type));

    panzer::MDFieldArrayFactory af("prefix_",true);

    cv_type = "side";
    RCP<IntegrationRule> int_rule_side =
      rcp(new IntegrationRule(cell_data, cv_type));

    const int num_nodes = int_rule_vol->topology->getNodeCount();
    PHX::MDField<double,Cell,NODE,Dim> node_coordinates
        = af.buildStaticArray<double,Cell,NODE,Dim>("nc",num_cells, num_nodes, base_cell_dimension);

    // Set up node coordinates.  Here we assume the following
    // ordering.  This needs to be consistent with shards topology,
    // otherwise we will get negative determinates

    // 3(0,1)---2(1,1)
    //   |    0  |
    //   |       |
    // 0(0,0)---1(1,0)

    typedef panzer::ArrayTraits<double,PHX::MDField<double> >::size_type size_type;
    const size_type x = 0;
    const size_type y = 1;
    auto node_coordinates_k = node_coordinates.get_view();
    Kokkos::parallel_for("initialize node coords",node_coordinates.extent(0),
                         KOKKOS_LAMBDA (const int cell) {
      node_coordinates_k(cell,0,x) = 0.0;
      node_coordinates_k(cell,0,y) = 0.0;
      node_coordinates_k(cell,1,x) = 1.0;
      node_coordinates_k(cell,1,y) = 0.0;
      node_coordinates_k(cell,2,x) = 1.0;
      node_coordinates_k(cell,2,y) = 1.0;
      node_coordinates_k(cell,3,x) = 0.0;
      node_coordinates_k(cell,3,y) = 1.0;
    });


    panzer::IntegrationValues2<double> int_values_vol("prefix_");
    int_values_vol.setup(int_rule_vol, node_coordinates);

    panzer::IntegrationValues2<double> int_values_side("prefix_");
    int_values_side.setup(int_rule_side, node_coordinates);

    TEST_EQUALITY(int_values_vol.getCubaturePoints().extent(1), 4);
    TEST_EQUALITY(int_values_side.getCubaturePoints().extent(1), 4);
    TEST_EQUALITY(int_values_side.getWeightedNormals().extent(1), 4);
    double realspace_x_coord_1 = 0.25;
    double realspace_y_coord_1 = 0.25;
    auto tmp_coords = int_values_vol.getCubaturePoints();
    auto tmp_coords_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),tmp_coords.get_view());
    TEST_FLOATING_EQUALITY(tmp_coords_host(0,0,0),
                           realspace_x_coord_1, 1.0e-8);
    TEST_FLOATING_EQUALITY(tmp_coords_host(0,0,1),
                           realspace_y_coord_1, 1.0e-8);
    double realspace_x_coord_2 = 0.5;
    double realspace_y_coord_2 = 0.25;
    auto tmp_side_coords = int_values_side.getCubaturePoints();
    auto tmp_side_coords_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),tmp_side_coords.get_view());
    TEST_FLOATING_EQUALITY(tmp_side_coords_host(0,0,0),
                           realspace_x_coord_2, 1.0e-8);
    TEST_FLOATING_EQUALITY(tmp_side_coords_host(0,0,1),
                           realspace_y_coord_2, 1.0e-8);

  }

  TEUCHOS_UNIT_TEST(integration_values, control_volume_boundary)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 2;
    const int base_cell_dimension = 2;
    const int cell_side = 1;
    const panzer::CellData cell_data(num_cells,cell_side,topo);

    std::string cv_type = "boundary";
    RCP<IntegrationRule> int_rule_bc =
      rcp(new IntegrationRule(cell_data, cv_type));

    panzer::MDFieldArrayFactory af("prefix_",true);

    const int num_nodes = int_rule_bc->topology->getNodeCount();
    PHX::MDField<double,Cell,NODE,Dim> node_coordinates
        = af.buildStaticArray<double,Cell,NODE,Dim>("nc",num_cells, num_nodes, base_cell_dimension);

    // Set up node coordinates.  Here we assume the following
    // ordering.  This needs to be consistent with shards topology,
    // otherwise we will get negative determinates

    // 3(0,1)---2(1,1)
    //   |    0  |
    //   |       |
    // 0(0,0)---1(1,0)

    typedef panzer::ArrayTraits<double,PHX::MDField<double> >::size_type size_type;
    const size_type x = 0;
    const size_type y = 1;
    auto node_coordinates_k = node_coordinates.get_view();
    Kokkos::parallel_for("initialize node coords",node_coordinates.extent(0),
                         KOKKOS_LAMBDA (const int cell) {
      node_coordinates_k(cell,0,x) = 0.0;
      node_coordinates_k(cell,0,y) = 0.0;
      node_coordinates_k(cell,1,x) = 1.0;
      node_coordinates_k(cell,1,y) = 0.0;
      node_coordinates_k(cell,2,x) = 1.0;
      node_coordinates_k(cell,2,y) = 1.0;
      node_coordinates_k(cell,3,x) = 0.0;
      node_coordinates_k(cell,3,y) = 1.0;
    });


    panzer::IntegrationValues2<double> int_values_bc("prefix_");
    int_values_bc.setup(int_rule_bc, node_coordinates);

    auto ip_coords = int_values_bc.getCubaturePoints();
    auto ip_coords_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),ip_coords.get_view());

    out << "Points:\n";
    for(int i=0; i<ip_coords_host.extent_int(0); ++i){
      for(int j=0; j<ip_coords_host.extent_int(1); ++j){
        out << "("<<i<<", "<<j<<"): ";
        for(int k=0; k<ip_coords_host.extent_int(2); ++k)
          out << ip_coords_host(i,j,k) << " ";
        out << "\n";
      }
    }

    TEST_EQUALITY(int_values_bc.getCubaturePoints().extent(1), 2);
    double realspace_x_coord_1 = 1.0;
    double realspace_y_coord_1 = 0.25;
    TEST_FLOATING_EQUALITY(ip_coords_host(0,0,0),
                           realspace_x_coord_1, 1.0e-8);
    TEST_FLOATING_EQUALITY(ip_coords_host(0,0,1),
                           realspace_y_coord_1, 1.0e-8);

  }

  TEUCHOS_UNIT_TEST(integration_values, control_volume_release_rebuild)
  {
    Teuchos::RCP<shards::CellTopology> topo =
       Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));

    const int num_cells = 2;
    const panzer::CellData cell_data(num_cells,topo);

    std::string cv_type = "volume";
    RCP<IntegrationRule> int_rule_vol =
      rcp(new IntegrationRule(cell_data, cv_type));

    cv_type = "side";
    RCP<IntegrationRule> int_rule_side =
      rcp(new IntegrationRule(cell_data, cv_type));

    const int num_nodes = int_rule_vol->topology->getNodeCount();
    auto node_coordinates = buildUnitQuadNodeCoordinates(num_cells,num_nodes);

    panzer::IntegrationValues2<double> int_values_vol("prefix_");
    int_values_vol.setup(int_rule_vol, node_coordinates);

    auto cached_vol_points = int_values_vol.getCubaturePoints(CacheValues::Yes);
    auto cached_vol_ref_points = int_values_vol.getCubaturePointsRef(CacheValues::Yes);
    auto cached_vol_jacobian = int_values_vol.getJacobian(CacheValues::Yes);
    TEST_EQUALITY(cached_vol_points.extent(0), num_cells);
    TEST_EQUALITY(cached_vol_ref_points.extent(0), num_cells);
    auto cached_vol_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_vol_points.get_view());
    auto cached_vol_ref_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_vol_ref_points.get_view());
    auto cached_vol_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_vol_jacobian.get_view());

    int_values_vol.releaseCachedData();

    TEST_NOTHROW(int_values_vol.getCubaturePoints(CacheValues::Yes));
    TEST_NOTHROW(int_values_vol.getCubaturePointsRef(CacheValues::Yes));
    TEST_NOTHROW(int_values_vol.getJacobian(CacheValues::Yes));
    auto rebuilt_vol_points = int_values_vol.getCubaturePoints(CacheValues::Yes);
    auto rebuilt_vol_ref_points = int_values_vol.getCubaturePointsRef(CacheValues::Yes);
    auto rebuilt_vol_jacobian = int_values_vol.getJacobian(CacheValues::Yes);
    TEST_EQUALITY(rebuilt_vol_points.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_vol_points.extent_int(1), int_rule_vol->num_points);
    TEST_EQUALITY(rebuilt_vol_ref_points.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_vol_ref_points.extent_int(1), int_rule_vol->num_points);
    TEST_EQUALITY(rebuilt_vol_jacobian.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_vol_jacobian.extent_int(1), int_rule_vol->num_points);
    auto rebuilt_vol_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_vol_points.get_view());
    auto rebuilt_vol_ref_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_vol_ref_points.get_view());
    auto rebuilt_vol_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_vol_jacobian.get_view());
    testFloatingEqualityRank3(cached_vol_points_host, rebuilt_vol_points_host, 1.0e-14, out, success);
    testFloatingEqualityRank3(cached_vol_ref_points_host, rebuilt_vol_ref_points_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(cached_vol_jacobian_host, rebuilt_vol_jacobian_host, 1.0e-14, out, success);

    panzer::IntegrationValues2<double> int_values_side("prefix_");
    int_values_side.setup(int_rule_side, node_coordinates);

    TEST_NOTHROW(int_values_side.getCubaturePoints(CacheValues::Yes));
    TEST_NOTHROW(int_values_side.getCubaturePointsRef(CacheValues::Yes));
    TEST_NOTHROW(int_values_side.getJacobian(CacheValues::Yes));
    TEST_NOTHROW(int_values_side.getWeightedNormals(CacheValues::Yes));
    auto cached_side_points = int_values_side.getCubaturePoints(CacheValues::Yes);
    auto cached_side_ref_points = int_values_side.getCubaturePointsRef(CacheValues::Yes);
    auto cached_side_jacobian = int_values_side.getJacobian(CacheValues::Yes);
    auto cached_side_weighted_normals = int_values_side.getWeightedNormals(CacheValues::Yes);
    auto cached_side_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_side_points.get_view());
    auto cached_side_ref_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_side_ref_points.get_view());
    auto cached_side_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_side_jacobian.get_view());
    auto cached_side_weighted_normals_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),cached_side_weighted_normals.get_view());

    int_values_side.releaseCachedData();

    TEST_NOTHROW(int_values_side.getCubaturePoints(CacheValues::Yes));
    TEST_NOTHROW(int_values_side.getCubaturePointsRef(CacheValues::Yes));
    TEST_NOTHROW(int_values_side.getJacobian(CacheValues::Yes));
    TEST_NOTHROW(int_values_side.getWeightedNormals(CacheValues::Yes));
    auto rebuilt_side_points = int_values_side.getCubaturePoints(CacheValues::Yes);
    auto rebuilt_side_ref_points = int_values_side.getCubaturePointsRef(CacheValues::Yes);
    auto rebuilt_side_jacobian = int_values_side.getJacobian(CacheValues::Yes);
    auto rebuilt_side_weighted_normals = int_values_side.getWeightedNormals(CacheValues::Yes);
    TEST_EQUALITY(rebuilt_side_points.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_side_points.extent_int(1), int_rule_side->num_points);
    TEST_EQUALITY(rebuilt_side_ref_points.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_side_ref_points.extent_int(1), int_rule_side->num_points);
    TEST_EQUALITY(rebuilt_side_jacobian.extent(0), num_cells);
    TEST_EQUALITY(rebuilt_side_jacobian.extent_int(1), int_rule_side->num_points);
    auto rebuilt_side_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_side_points.get_view());
    auto rebuilt_side_ref_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_side_ref_points.get_view());
    auto rebuilt_side_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_side_jacobian.get_view());
    auto rebuilt_side_weighted_normals_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_side_weighted_normals.get_view());
    testFloatingEqualityRank3(cached_side_points_host, rebuilt_side_points_host, 1.0e-14, out, success);
    testFloatingEqualityRank3(cached_side_ref_points_host, rebuilt_side_ref_points_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(cached_side_jacobian_host, rebuilt_side_jacobian_host, 1.0e-14, out, success);
    testFloatingEqualityRank3(cached_side_weighted_normals_host, rebuilt_side_weighted_normals_host, 1.0e-14, out, success);
  }

  TEUCHOS_UNIT_TEST(integration_values, surface_quadrature){

    /*

      We are going to apply a periodic boundary condition set at an angle to make sure we can align points across the boundary.
      The mesh takes the form:

      0-----1-----2
       \    |    /
        \   |   /
         3--4--5

      Cell 0: 0,3,4,1
      Cell 1: 1,4,5,2

      Face connectivity will be:
      face ID, Cell 0, Cell 1, (Node 0, Node 1)
      0:  0,  1 (0,3) = (5,2)
      1:  0, -1 (3,4)
      2:  0,  1 (4,1) = (1,4)
      3:  0, -1 (1,0)
      4:  1, -1 (4,5)
      5:  1, -1 (2,1)

     */

    // First we build the mesh
    panzer::LocalMeshPartition mesh;
    {
      mesh.num_owned_cells = 2;
      mesh.num_ghstd_cells = 0;
      mesh.num_virtual_cells = 0;
      mesh.cell_topology = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));
      mesh.local_cells = PHX::View<panzer::LocalOrdinal*>("local_cells",2);
      auto local_cells_host = Kokkos::create_mirror_view(mesh.local_cells);
      local_cells_host(0) = 0;
      local_cells_host(1) = 1;
      Kokkos::deep_copy(mesh.local_cells,local_cells_host);
      mesh.cell_nodes = PHX::View<double***>("cell_nodes",2,4,2);

      PHX::View<double**> coordinates("coordinates",6,2);
      auto coordinates_host = Kokkos::create_mirror_view(coordinates);
      coordinates_host(0,0) = 1.; coordinates_host(0,1) = 3.;
      coordinates_host(1,0) = 3.; coordinates_host(1,1) = 3.;
      coordinates_host(2,0) = 5.; coordinates_host(2,1) = 3.;
      coordinates_host(3,0) = 2.; coordinates_host(3,1) = 1.;
      coordinates_host(4,0) = 3.; coordinates_host(4,1) = 1.;
      coordinates_host(5,0) = 4.; coordinates_host(5,1) = 1.;
      Kokkos::deep_copy(coordinates,coordinates_host);

      auto cell_nodes_host = Kokkos::create_mirror_view(mesh.cell_nodes);
#define SET_NC(cell,node,vertex) cell_nodes_host(cell,node,0) = coordinates_host(vertex,0); cell_nodes_host(cell,node,1) = coordinates_host(vertex,1);
      SET_NC(0,0, 0);
      SET_NC(0,1, 3);
      SET_NC(0,2, 4);
      SET_NC(0,3, 1);
      SET_NC(1,0, 1);
      SET_NC(1,1, 4);
      SET_NC(1,2, 5);
      SET_NC(1,3, 2);
#undef SET_NC
      Kokkos::deep_copy(mesh.cell_nodes,cell_nodes_host);

      mesh.face_to_cells = PHX::View<panzer::LocalOrdinal*[2]>("face_to_cells",6);
      auto face_to_cells_host = Kokkos::create_mirror_view(mesh.face_to_cells);
      face_to_cells_host(0,0) = 0; face_to_cells_host(0,1) =  1;
      face_to_cells_host(1,0) = 0; face_to_cells_host(1,1) = -1;
      face_to_cells_host(2,0) = 0; face_to_cells_host(2,1) =  1;
      face_to_cells_host(3,0) = 0; face_to_cells_host(3,1) = -1;
      face_to_cells_host(4,0) = 1; face_to_cells_host(4,1) = -1;
      face_to_cells_host(5,0) = 1; face_to_cells_host(5,1) = -1;
      Kokkos::deep_copy(mesh.face_to_cells,face_to_cells_host);

      mesh.face_to_lidx = PHX::View<panzer::LocalOrdinal*[2]>("face_to_lidx",6);
      auto face_to_lidx_host = Kokkos::create_mirror_view(mesh.face_to_lidx);
      face_to_lidx_host(0,0) = 0; face_to_lidx_host(0,1) =  2;
      face_to_lidx_host(1,0) = 1; face_to_lidx_host(1,1) = -1;
      face_to_lidx_host(2,0) = 2; face_to_lidx_host(2,1) =  0;
      face_to_lidx_host(3,0) = 3; face_to_lidx_host(3,1) = -1;
      face_to_lidx_host(4,0) = 1; face_to_lidx_host(4,1) = -1;
      face_to_lidx_host(5,0) = 3; face_to_lidx_host(5,1) = -1;
      Kokkos::deep_copy(mesh.face_to_lidx,face_to_lidx_host);

      mesh.cell_to_faces = PHX::View<panzer::LocalOrdinal**>("cell_to_faces",2,4);
      auto cell_to_faces_host = Kokkos::create_mirror_view(mesh.cell_to_faces);
      cell_to_faces_host(0,0) = 0; cell_to_faces_host(0,1) = 1; cell_to_faces_host(0,2) = 2; cell_to_faces_host(0,3) = 3;
      cell_to_faces_host(1,0) = 2; cell_to_faces_host(1,1) = 4; cell_to_faces_host(1,2) = 0; cell_to_faces_host(1,3) = 5;
      Kokkos::deep_copy(mesh.cell_to_faces,cell_to_faces_host);
    }

    const auto id = panzer::IntegrationDescriptor(2, panzer::IntegrationDescriptor::SURFACE);
    auto int_rule = Teuchos::rcp(new IntegrationRule(id, mesh.cell_topology, 2, 6));

    // Fill node coordinates
    panzer::MDFieldArrayFactory af("prefix_",true);
    auto node_coordinates = af.buildStaticArray<double,Cell,NODE,Dim>("node_coordinates",2,4,2);
    {
      auto node_coordinates_host = Kokkos::create_mirror_view(node_coordinates.get_static_view());
      auto cell_nodes_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),mesh.cell_nodes);
      for(int i=0; i<mesh.cell_nodes.extent_int(0); ++i)
        for(int j=0; j<mesh.cell_nodes.extent_int(1); ++j)
          for(int k=0; k<mesh.cell_nodes.extent_int(2); ++k)
            node_coordinates_host(i,j,k) = cell_nodes_host(i,j,k);
      Kokkos::deep_copy(node_coordinates.get_static_view(),node_coordinates_host);
    }

    panzer::IntegrationValues2<double> int_values("prefix_");
    int_values.setup(int_rule, node_coordinates);

    // Make sure the integration values fail to construct without the subcell connectivity
    TEST_THROW(int_values.evaluateValues(node_coordinates), std::logic_error);

    // Build the subcell connectivity
    auto connectivity = Teuchos::rcp(new panzer::FaceConnectivity);
    connectivity->setup(mesh);

    TEST_THROW(int_values.setupPermutations(connectivity,-1), std::logic_error);

    // Now we try again
    int_values.evaluateValues(node_coordinates,-1,connectivity,0);

    // This test will focus on normals and points
    const auto normals_field = int_values.getSurfaceNormals();
    const auto normals = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),normals_field.get_static_view());
    const auto rotation_matrices_field = int_values.getSurfaceRotationMatrices();
    const auto rotation_matrices = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rotation_matrices_field.get_static_view());
    const auto points_field = int_values.getCubaturePoints();
    const auto points = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),points_field.get_static_view());
    const auto ref_points_field = int_values.getCubaturePointsRef();
    const auto ref_points = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),ref_points_field.get_static_view());
    const auto jacobian_field = int_values.getJacobian();
    const auto jacobian = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),jacobian_field.get_static_view());
    const int num_points_per_cell = points.extent_int(1);
    const int num_points_per_face = num_points_per_cell / 4;

    for(int cell=0; cell<2; ++cell){
      out << "CELL " << cell << ":\n";
      for(int face=0; face<4; ++face){
        out << "\tFACE " << face << ":\n";
        for(int face_point=0; face_point<num_points_per_face; ++face_point){
          const int point = face*num_points_per_face + face_point;
          out << "\t\tPOINT  "<<face_point<<": ("<<points(cell,point,0)<<", "<<points(cell,point,1)<<")\n";
          out << "\t\tNORMAL "<<face_point<<": ("<<normals(cell,point,0)<<", "<<normals(cell,point,1)<<")\n";
        }
      }
    }

    // We need to make sure that face 0 and 2 have aligned quadrature points

    const double tolerance = 1.e-14;

    // Face 0
    {
      const int cell_0 = connectivity->cellForSubcellHost(0,0);
      const int cell_1 = connectivity->cellForSubcellHost(0,1);

      const int lidx_0 = connectivity->localSubcellForSubcellHost(0,0);
      const int lidx_1 = connectivity->localSubcellForSubcellHost(0,1);

      TEST_EQUALITY(cell_0,0);
      TEST_EQUALITY(cell_1,1);

      TEST_EQUALITY(lidx_0,0);
      TEST_EQUALITY(lidx_1,2);

      const double sqrt5 = std::sqrt(5.);
      const double normal_0[2] = {-2./sqrt5,-1./sqrt5};
      const double normal_1[2] = { 2./sqrt5,-1./sqrt5};

      // Note that y will be equal, but x will be different
      out << "Comparing cell_0 "<<cell_0<<" to cell_1 "<<cell_1<<"\n";

      for(int face_point=0; face_point<num_points_per_face; ++face_point){
        const int point_0 = lidx_0*num_points_per_face+face_point;
        const int point_1 = lidx_1*num_points_per_face+face_point;

        out << "Comparing point_0 "<<point_0<<" to point_1 "<<point_1<<"\n";

        TEST_ASSERT(std::fabs(points(cell_0,point_0,0) - points(cell_1,point_1,0)) > 0.5);
        TEST_FLOATING_EQUALITY(points(cell_0,point_0,1), points(cell_1,point_1,1), tolerance);

        TEST_FLOATING_EQUALITY(normals(cell_0,point_0,0), normal_0[0], tolerance);
        TEST_FLOATING_EQUALITY(normals(cell_0,point_0,1), normal_0[1], tolerance);

        TEST_FLOATING_EQUALITY(normals(cell_1,point_1,0), normal_1[0], tolerance);
        TEST_FLOATING_EQUALITY(normals(cell_1,point_1,1), normal_1[1], tolerance);

      }
    }

    // Face 2
    {
      const int cell_0 = connectivity->cellForSubcellHost(2,0);
      const int cell_1 = connectivity->cellForSubcellHost(2,1);

      const int lidx_0 = connectivity->localSubcellForSubcellHost(2,0);
      const int lidx_1 = connectivity->localSubcellForSubcellHost(2,1);

      TEST_EQUALITY(cell_0,0);
      TEST_EQUALITY(cell_1,1);

      TEST_EQUALITY(lidx_0,2);
      TEST_EQUALITY(lidx_1,0);

      const double normal_0[2] = { 1.,0.};
      const double normal_1[2] = {-1.,0.};

      out << "Comparing cell_0 "<<cell_0<<" to cell_1 "<<cell_1<<"\n";

      for(int face_point=0; face_point<num_points_per_face; ++face_point){
        const int point_0 = lidx_0*num_points_per_face+face_point;
        const int point_1 = lidx_1*num_points_per_face+face_point;

        out << "Comparing point_0 "<<point_0<<" to point_1 "<<point_1<<"\n";

        TEST_FLOATING_EQUALITY(points(cell_0,point_0,0), points(cell_1,point_1,0), tolerance);
        TEST_FLOATING_EQUALITY(points(cell_0,point_0,1), points(cell_1,point_1,1), tolerance);

        TEST_FLOATING_EQUALITY(normals(cell_0,point_0,0), normal_0[0], tolerance);
        TEST_FLOATING_EQUALITY(normals(cell_0,point_0,1), normal_0[1], tolerance);

        TEST_FLOATING_EQUALITY(normals(cell_1,point_1,0), normal_1[0], tolerance);
        TEST_FLOATING_EQUALITY(normals(cell_1,point_1,1), normal_1[1], tolerance);

      }
    }

    int_values.releaseCachedData();

    TEST_NOTHROW(int_values.getCubaturePoints(CacheValues::Yes));
    TEST_NOTHROW(int_values.getCubaturePointsRef(CacheValues::Yes));
    TEST_NOTHROW(int_values.getJacobian(CacheValues::Yes));
    TEST_NOTHROW(int_values.getSurfaceNormals(CacheValues::Yes));
    TEST_NOTHROW(int_values.getSurfaceRotationMatrices(CacheValues::Yes));

    auto rebuilt_points = int_values.getCubaturePoints(CacheValues::Yes);
    auto rebuilt_ref_points = int_values.getCubaturePointsRef(CacheValues::Yes);
    auto rebuilt_jacobian = int_values.getJacobian(CacheValues::Yes);
    auto rebuilt_normals = int_values.getSurfaceNormals(CacheValues::Yes);
    auto rebuilt_rotation_matrices = int_values.getSurfaceRotationMatrices(CacheValues::Yes);
    TEST_EQUALITY(rebuilt_points.extent(0), 2);
    TEST_EQUALITY(rebuilt_points.extent_int(1), int_rule->num_points);
    TEST_EQUALITY(rebuilt_ref_points.extent(0), 2);
    TEST_EQUALITY(rebuilt_ref_points.extent_int(1), int_rule->num_points);
    TEST_EQUALITY(rebuilt_jacobian.extent(0), 2);
    TEST_EQUALITY(rebuilt_jacobian.extent_int(1), int_rule->num_points);
    const auto rebuilt_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_points.get_static_view());
    const auto rebuilt_ref_points_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_ref_points.get_static_view());
    const auto rebuilt_jacobian_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_jacobian.get_static_view());
    const auto rebuilt_normals_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_normals.get_static_view());
    const auto rebuilt_rotation_matrices_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),rebuilt_rotation_matrices.get_static_view());
    testFloatingEqualityRank3(points, rebuilt_points_host, 1.0e-14, out, success);
    testFloatingEqualityRank3(ref_points, rebuilt_ref_points_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(jacobian, rebuilt_jacobian_host, 1.0e-14, out, success);
    testFloatingEqualityRank3(normals, rebuilt_normals_host, 1.0e-14, out, success);
    testFloatingEqualityRank4(rotation_matrices, rebuilt_rotation_matrices_host, 1.0e-14, out, success);
  }

  // Two unit quads sharing an edge with opposite orientation, so face points need a permutation
  static void
  buildTwoQuadSurfaceMesh(panzer::LocalMeshPartition & mesh,
                          PHX::MDField<double,Cell,NODE,Dim> & node_coordinates)
  {
    mesh.num_owned_cells = 2;
    mesh.num_ghstd_cells = 0;
    mesh.num_virtual_cells = 0;
    mesh.cell_topology = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));
    mesh.local_cells = PHX::View<panzer::LocalOrdinal*>("local_cells",2);
    auto local_cells_host = Kokkos::create_mirror_view(mesh.local_cells);
    local_cells_host(0) = 0;
    local_cells_host(1) = 1;
    Kokkos::deep_copy(mesh.local_cells,local_cells_host);

    // Cell 0 is [0,1]x[0,1], cell 1 is [1,2]x[0,1]
    mesh.cell_nodes = PHX::View<double***>("cell_nodes",2,4,2);
    auto cell_nodes_host = Kokkos::create_mirror_view(mesh.cell_nodes);
    const double xs[2][4] = {{0.,1.,1.,0.},{1.,2.,2.,1.}};
    const double ys[4] = {0.,0.,1.,1.};
    for(int cell=0; cell<2; ++cell)
      for(int node=0; node<4; ++node){
        cell_nodes_host(cell,node,0) = xs[cell][node];
        cell_nodes_host(cell,node,1) = ys[node];
      }
    Kokkos::deep_copy(mesh.cell_nodes,cell_nodes_host);

    // Face 0 is the shared edge: side 1 of cell 0 and side 3 of cell 1
    const int face_cells[7][2] = {{0,1},{0,-1},{0,-1},{0,-1},{1,-1},{1,-1},{1,-1}};
    const int face_lidx[7][2]  = {{1,3},{0,-1},{2,-1},{3,-1},{0,-1},{1,-1},{2,-1}};
    mesh.face_to_cells = PHX::View<panzer::LocalOrdinal*[2]>("face_to_cells",7);
    mesh.face_to_lidx = PHX::View<panzer::LocalOrdinal*[2]>("face_to_lidx",7);
    auto face_to_cells_host = Kokkos::create_mirror_view(mesh.face_to_cells);
    auto face_to_lidx_host = Kokkos::create_mirror_view(mesh.face_to_lidx);
    for(int face=0; face<7; ++face)
      for(int i=0; i<2; ++i){
        face_to_cells_host(face,i) = face_cells[face][i];
        face_to_lidx_host(face,i) = face_lidx[face][i];
      }
    Kokkos::deep_copy(mesh.face_to_cells,face_to_cells_host);
    Kokkos::deep_copy(mesh.face_to_lidx,face_to_lidx_host);

    const int cell_faces[2][4] = {{1,0,2,3},{4,5,6,0}};
    mesh.cell_to_faces = PHX::View<panzer::LocalOrdinal**>("cell_to_faces",2,4);
    auto cell_to_faces_host = Kokkos::create_mirror_view(mesh.cell_to_faces);
    for(int cell=0; cell<2; ++cell)
      for(int side=0; side<4; ++side)
        cell_to_faces_host(cell,side) = cell_faces[cell][side];
    Kokkos::deep_copy(mesh.cell_to_faces,cell_to_faces_host);

    panzer::MDFieldArrayFactory af("prefix_",true);
    node_coordinates = af.buildStaticArray<double,Cell,NODE,Dim>("node_coordinates",2,4,2);
    auto node_coordinates_host = Kokkos::create_mirror_view(node_coordinates.get_static_view());
    for(int cell=0; cell<2; ++cell)
      for(int node=0; node<4; ++node)
        for(int dim=0; dim<2; ++dim)
          node_coordinates_host(cell,node,dim) = cell_nodes_host(cell,node,dim);
    Kokkos::deep_copy(node_coordinates.get_static_view(),node_coordinates_host);
  }

  // Each cell orders the points of its faces by its own side orientation, and the two cells
  // traverse the shared edge in opposite directions, so the face permutation p is a nontrivial
  // reversal. Slot q must then hold the same physical point on both sides, so every derived
  // field (points, Jacobian, measure, normals, rotations) has to be permuted exactly once.
  // The lazy getters are called with derived fields first so the permutation setup cannot leave
  // unpermuted dependencies cached; checked with dependency caching on and off, and against the
  // eager path.
  TEUCHOS_UNIT_TEST(integration_values, surface_quadrature_lazy_alignment)
  {
    panzer::LocalMeshPartition mesh;
    PHX::MDField<double,Cell,NODE,Dim> node_coordinates;
    buildTwoQuadSurfaceMesh(mesh, node_coordinates);

    auto connectivity = Teuchos::rcp(new panzer::FaceConnectivity);
    connectivity->setup(mesh);

    // Order 4 gives three points per edge
    const auto id = panzer::IntegrationDescriptor(4, panzer::IntegrationDescriptor::SURFACE);
    auto int_rule = Teuchos::rcp(new IntegrationRule(id, mesh.cell_topology, 2, 7));
    const int num_points_per_face = int_rule->num_points / 4;
    TEST_EQUALITY(num_points_per_face, 3);

    // Reference values from the eager path
    panzer::IntegrationValues2<double> eager("prefix_");
    eager.setupArrays(int_rule);
    eager.evaluateValues(node_coordinates,-1,connectivity,0);
    const auto host = [](const auto & field){ return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),field.get_static_view()); };
    const auto eager_points = host(eager.getCubaturePoints());
    const auto eager_ref_points = host(eager.getCubaturePointsRef());
    const auto eager_jacobian = host(eager.getJacobian());
    const auto eager_measure = host(eager.getWeightedMeasure());
    const auto eager_normals = host(eager.getSurfaceNormals());
    const auto eager_rotations = host(eager.getSurfaceRotationMatrices());

    const auto original_cache_dependencies = getDefaultCacheDependencies();
    for(const auto cache_dependencies : {CacheDependencies::Yes, CacheDependencies::No}){
      for(const bool two_step_setup : {false, true}){
        out << "CacheDependencies::" << (cache_dependencies == CacheDependencies::Yes ? "Yes" : "No")
            << ", two step setup: " << two_step_setup << "\n";
        setDefaultCacheDependencies(cache_dependencies);

        panzer::IntegrationValues2<double> lazy("prefix_");
        if(two_step_setup){
          lazy.setup(int_rule, node_coordinates);
          lazy.setupPermutations(connectivity, 0);
        } else {
          lazy.setup(int_rule, node_coordinates, -1, connectivity, 0);
        }

        // Request derived values before the points they depend on
        const auto rotations = host(lazy.getSurfaceRotationMatrices());
        const auto measure = host(lazy.getWeightedMeasure());
        const auto normals = host(lazy.getSurfaceNormals());
        const auto jacobian = host(lazy.getJacobian());
        const auto points = host(lazy.getCubaturePoints());
        const auto ref_points = host(lazy.getCubaturePointsRef());

        // Points on the shared face must coincide and normals must be anti-parallel
        const int lidx_0 = connectivity->localSubcellForSubcellHost(0,0);
        const int lidx_1 = connectivity->localSubcellForSubcellHost(0,1);
        for(int face_point=0; face_point<num_points_per_face; ++face_point){
          const int point_0 = lidx_0*num_points_per_face + face_point;
          const int point_1 = lidx_1*num_points_per_face + face_point;
          for(int dim=0; dim<2; ++dim){
            TEST_FLOATING_EQUALITY(points(0,point_0,dim), points(1,point_1,dim), 1.e-14);
            TEST_FLOATING_EQUALITY(normals(0,point_0,dim), -normals(1,point_1,dim), 1.e-14);
          }
          TEST_FLOATING_EQUALITY(measure(0,point_0), measure(1,point_1), 1.e-14);
        }

        testFloatingEqualityRank3(eager_points, points, 1.e-14, out, success);
        testFloatingEqualityRank3(eager_ref_points, ref_points, 1.e-14, out, success);
        testFloatingEqualityRank4(eager_jacobian, jacobian, 1.e-14, out, success);
        testFloatingEqualityRank2(eager_measure, measure, 1.e-14, out, success);
        testFloatingEqualityRank3(eager_normals, normals, 1.e-14, out, success);
        testFloatingEqualityRank4(eager_rotations, rotations, 1.e-14, out, success);
      }
    }
    setDefaultCacheDependencies(original_cache_dependencies);
  }

  // Classic side integration values aligned to a per-cell reordering of their own
  // points, as the interface workset builder does. Returns the unaligned values in ref
  // and the reordered points in other: other(c,q) = ref points(c,order[c][q]).
  static void
  evaluateAlignedSideValues(const RCP<IntegrationRule> & int_rule,
                            const PHX::MDField<double,Cell,NODE,Dim> & node_coordinates,
                            const std::vector<std::vector<int>> & order,
                            panzer::IntegrationValues2<double> & ref,
                            panzer::IntegrationValues2<double> & aligned,
                            PHX::MDField<double,Cell,IP,Dim> & other)
  {
    const int num_cells = node_coordinates.extent_int(0);
    const int num_ip = int_rule->num_points;
    const int num_dim = node_coordinates.extent_int(2);

    ref.setupArrays(int_rule);
    ref.evaluateValues(node_coordinates, num_cells);
    const auto points = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),ref.getCubaturePoints().get_static_view());

    panzer::MDFieldArrayFactory af("other_",true);
    other = af.buildStaticArray<double,Cell,IP,Dim>("other_ip_coordinates",num_cells,num_ip,num_dim);
    auto other_host = Kokkos::create_mirror_view(other.get_static_view());
    for(int cell=0; cell<num_cells; ++cell)
      for(int ip=0; ip<num_ip; ++ip)
        for(int dim=0; dim<num_dim; ++dim)
          other_host(cell,ip,dim) = points(cell,order[cell][ip],dim);
    Kokkos::deep_copy(other.get_static_view(),other_host);

    aligned.setupArrays(int_rule);
    aligned.evaluateValues(node_coordinates, other, num_cells);
  }

  static PHX::MDField<double,Cell,NODE,Dim>
  buildNodeCoordinates(const std::vector<std::vector<std::vector<double>>> & cell_nodes)
  {
    const int num_cells = cell_nodes.size();
    const int num_nodes = cell_nodes[0].size();
    const int num_dim = cell_nodes[0][0].size();
    panzer::MDFieldArrayFactory af("prefix_",true);
    auto node_coordinates = af.buildStaticArray<double,Cell,NODE,Dim>("node_coordinates",num_cells,num_nodes,num_dim);
    auto host = Kokkos::create_mirror_view(node_coordinates.get_static_view());
    for(int cell=0; cell<num_cells; ++cell)
      for(int node=0; node<num_nodes; ++node)
        for(int dim=0; dim<num_dim; ++dim)
          host(cell,node,dim) = cell_nodes[cell][node][dim];
    Kokkos::deep_copy(node_coordinates.get_static_view(),host);
    return node_coordinates;
  }

  // Alignment must produce the permutation p with points(q) = other(q), not its inverse. The two
  // agree when p is its own inverse, which is always the case on a conforming face: the two cells
  // orient the face by opposite normals, so their face coordinates differ by a reflection. A
  // 3-cycle is used here because it is not its own inverse and so tells p from p^-1.
  TEUCHOS_UNIT_TEST(integration_values, side_alignment_points)
  {
    auto topo = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));
    const int side = 0;
    const panzer::CellData side_cell_data(1, side, topo);
    auto int_rule = rcp(new IntegrationRule(4, side_cell_data));
    TEST_EQUALITY(int_rule->num_points, 3);

    const auto node_coordinates = buildNodeCoordinates({{{0.,0.},{1.,0.},{1.,1.},{0.,1.}}});

    // A 3-cycle
    const std::vector<std::vector<int>> order = {{1,2,0}};

    panzer::IntegrationValues2<double> ref("ref_",true), aligned("aligned_",true);
    PHX::MDField<double,Cell,IP,Dim> other;
    evaluateAlignedSideValues(int_rule, node_coordinates, order, ref, aligned, other);

    const auto other_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),other.get_static_view());
    const auto points = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),aligned.getCubaturePoints().get_static_view());
    for(int ip=0; ip<3; ++ip)
      TEST_FLOATING_EQUALITY(points(0,ip,0), other_host(0,ip,0), 1.e-14);
  }

  // The aligned weighted measure must be w(p(q)) |J(p(q))|. Permuting a measure already built from
  // the permuted Jacobian gives w(p(q)) |J(q)| for a self-inverse p, which only differs when the
  // face area element varies. The face is a planar quadrilateral that is not a parallelogram, so
  // its bilinear map has area element a + b xi + c eta with b and c nonzero, and reversing the
  // 2x2 points pairs points with different area elements (asserted before the check).
  TEUCHOS_UNIT_TEST(integration_values, side_alignment_weighted_measure)
  {
    auto topo = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Hexahedron<8> >()));
    const int side = 4;
    const panzer::CellData side_cell_data(1, side, topo);
    auto int_rule = rcp(new IntegrationRule(2, side_cell_data));
    const int num_ip = int_rule->num_points;
    TEST_EQUALITY(num_ip, 4);

    // Bottom face (side 4) is a general planar quadrilateral, not a parallelogram
    const std::vector<std::vector<double>> base = {{0.,0.},{2.,0.},{1.6,1.3},{0.3,0.9}};
    std::vector<std::vector<double>> nodes;
    for(const double z : {0.,1.})
      for(const auto & xy : base)
        nodes.push_back({xy[0],xy[1],z});
    const auto node_coordinates = buildNodeCoordinates({nodes});

    // Reversal is its own inverse, so this isolates the measure from the permutation direction
    const std::vector<std::vector<int>> order = {{3,2,1,0}};

    panzer::IntegrationValues2<double> ref("ref_",true), aligned("aligned_",true);
    PHX::MDField<double,Cell,IP,Dim> other;
    evaluateAlignedSideValues(int_rule, node_coordinates, order, ref, aligned, other);

    const auto ref_measure = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),ref.getWeightedMeasure().get_static_view());
    const auto measure = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),aligned.getWeightedMeasure().get_static_view());

    // The test only means something if reordering changes the measure
    bool measure_varies = false;
    for(int ip=0; ip<num_ip; ++ip)
      measure_varies = measure_varies or std::fabs(ref_measure(0,ip) - ref_measure(0,order[0][ip])) > 1.e-3*ref_measure(0,ip);
    TEST_ASSERT(measure_varies);

    for(int ip=0; ip<num_ip; ++ip)
      TEST_FLOATING_EQUALITY(measure(0,ip), ref_measure(0,order[0][ip]), 1.e-12);
  }

  // Interpolate each nodal coordinate with Q1 basis values and compare to the expected points
  static void
  testInterpolatesPoints(const panzer::BasisValues2<double> & basis_values,
                         const PHX::MDField<const double,Cell,NODE,Dim> & node_coordinates,
                         const PHX::MDField<const double,Cell,IP,Dim> & expected_points,
                         Teuchos::FancyOStream& out,
                         bool& success)
  {
    const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),basis_values.getBasisValues(false).get_static_view());
    const auto points = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),expected_points.get_static_view());
    const auto nodes = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),node_coordinates.get_static_view());
    for(int cell=0; cell<points.extent_int(0); ++cell)
      for(int ip=0; ip<points.extent_int(1); ++ip)
        for(int dim=0; dim<points.extent_int(2); ++dim){
          double x = 0.;
          for(int node=0; node<nodes.extent_int(1); ++node)
            x += nodes(cell,node,dim) * basis(cell,node,ip);
          out << "cell " << cell << " ip " << ip << " dim " << dim << ": interpolated " << x << ", point " << points(cell,ip,dim) << "\n";
          TEST_FLOATING_EQUALITY(x, points(cell,ip,dim), 1.e-12);
        }
  }

  // A uniform <IP,Dim> reference array holds one point ordering for all cells, so it can only
  // represent a permutation shared by every cell. With cell 0 unpermuted and cell 1 reversed, the
  // uniform getters must throw, and basis values built from the per-cell reference points must
  // be evaluated at each cell's aligned points: the geometry is in the Q1 span, so interpolating
  // the nodal coordinates reproduces the aligned points exactly. With the same permutation in
  // every cell the uniform array is valid and must give the same result.
  TEUCHOS_UNIT_TEST(integration_values, side_alignment_uniform_reference_points)
  {
    auto topo = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Quadrilateral<4> >()));
    const int side = 0;
    const int num_cells = 2;
    const panzer::CellData side_cell_data(num_cells, side, topo);
    auto int_rule = rcp(new IntegrationRule(4, side_cell_data));
    TEST_EQUALITY(int_rule->num_points, 3);

    const auto node_coordinates = buildNodeCoordinates({{{0.,0.},{1.,0.},{1.,1.},{0.,1.}},
                                                        {{1.,0.},{3.,0.},{3.,1.},{1.,1.}}});
    auto layout = rcp(new panzer::BasisIRLayout("Q1", 1, *int_rule));

    // Cells aligned differently: the uniform array throws and per-cell points are correct
    {
      const std::vector<std::vector<int>> order = {{0,1,2},{2,1,0}};
      panzer::IntegrationValues2<double> ref("ref_",true), aligned("aligned_",true);
      PHX::MDField<double,Cell,IP,Dim> other;
      evaluateAlignedSideValues(int_rule, node_coordinates, order, ref, aligned, other);

      TEST_THROW(aligned.getUniformCubaturePointsRef(), std::logic_error);
      TEST_THROW(aligned.getUniformCubatureWeightsRef(), std::logic_error);
      TEST_THROW(aligned.getUniformSideCubaturePointsRef(), std::logic_error);

      panzer::BasisValues2<double> basis_values("",true,true);
      basis_values.setupArrays(layout);
      basis_values.evaluateValues(aligned.getCubaturePointsRef(), aligned.getJacobian(), aligned.getJacobianDeterminant(),
                                  aligned.getJacobianInverse(), aligned.getWeightedMeasure(), node_coordinates, true, num_cells);
      testInterpolatesPoints(basis_values, node_coordinates, aligned.getCubaturePoints(), out, success);
    }

    // Cells aligned the same way: the uniform array is still available and correct
    {
      const std::vector<std::vector<int>> order = {{2,1,0},{2,1,0}};
      panzer::IntegrationValues2<double> ref("ref_",true), aligned("aligned_",true);
      PHX::MDField<double,Cell,IP,Dim> other;
      evaluateAlignedSideValues(int_rule, node_coordinates, order, ref, aligned, other);

      panzer::BasisValues2<double> basis_values("",true,true);
      basis_values.setupArrays(layout);
      basis_values.evaluateValues(aligned.getUniformCubaturePointsRef(), aligned.getJacobian(), aligned.getJacobianDeterminant(),
                                  aligned.getJacobianInverse(), aligned.getWeightedMeasure(), node_coordinates, true, num_cells);
      testInterpolatesPoints(basis_values, node_coordinates, aligned.getCubaturePoints(), out, success);
    }
  }

  // Two-sided interface worksets built by populateValueArrays on conforming hex pairs. The shared
  // face is a trapezoid, so its area element varies and a misplaced measure is detected. The
  // second 'b' cell is rotated 90 degrees about the face normal: its face coordinates still differ
  // from the 'a' side by a reflection (opposite normals), but a different one, so the two cells
  // have different permutations. Side 'b' points, measures and basis values must match side 'a'
  // point by point. Since both permutations are self-inverse, p versus p^-1 is not tested here.
  TEUCHOS_UNIT_TEST(integration_values, interface_workset_alignment)
  {
    auto topo = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData< shards::Hexahedron<8> >()));
    const int num_cells = 2;
    const int side_a = 1; // x = 1 face of the 'a' cells
    const int side_b = 3; // x = 1 face of the 'b' cells

    const std::vector<std::vector<double>> unit_hex = {{0,0,0},{1,0,0},{1,1,0},{0,1,0},
                                                       {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    // Shear y with z so the shared face is a trapezoid, applied identically to both sides
    const auto warp = [](std::vector<double> p){ p[1] *= 1. + 0.3*p[2]; return p; };
    std::vector<std::vector<std::vector<double>>> nodes_a(num_cells), nodes_b(num_cells);
    for(int cell=0; cell<num_cells; ++cell)
      for(const auto & p : unit_hex){
        nodes_a[cell].push_back(warp(p));
        std::vector<double> q = {p[0]+1., p[1], p[2]};
        // Rotate the second 'b' cell 90 degrees about the x axis, relabeling its nodes
        if(cell == 1)
          q = {q[0], 1.-p[2], p[1]};
        nodes_b[cell].push_back(warp(q));
      }
    const auto node_coordinates_a = buildNodeCoordinates(nodes_a);
    const auto node_coordinates_b = buildNodeCoordinates(nodes_b);

    panzer::WorksetNeeds needs;
    needs.cellData = panzer::CellData(num_cells, topo);
    needs.int_rules.push_back(rcp(new IntegrationRule(2, needs.cellData)));
    needs.bases.push_back(rcp(new panzer::PureBasis("HGrad", 1, needs.cellData)));

    const std::vector<size_t> local_cell_ids = {0, 1};
    auto details_a = rcp(new panzer::WorksetDetails);
    panzer::WorksetDetails details_b;
    details_a->setup("a", topo, node_coordinates_a, local_cell_ids, 2, side_a, panzer::WorksetOptions());
    details_b.setup("b", topo, node_coordinates_b, local_cell_ids, 2, side_b, panzer::WorksetOptions());

    panzer::populateValueArrays(num_cells, true, needs, *details_a);
    panzer::populateValueArrays(num_cells, true, needs, details_b, details_a);

    const panzer::IntegrationDescriptor id_a(2, panzer::IntegrationDescriptor::SIDE, side_a);
    const panzer::IntegrationDescriptor id_b(2, panzer::IntegrationDescriptor::SIDE, side_b);
    const auto & iv_a = details_a->getIntegrationValues(id_a);
    const auto & iv_b = details_b.getIntegrationValues(id_b);
    TEST_EQUALITY(iv_b.getCubaturePoints().extent_int(1), 4);

    // The 'b' points must line up with the 'a' points, with matching measures
    const auto host = [](const auto & field){ return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),field.get_static_view()); };
    testFloatingEqualityRank3(host(iv_a.getCubaturePoints()), host(iv_b.getCubaturePoints()), 1.e-12, out, success);
    testFloatingEqualityRank2(host(iv_a.getWeightedMeasure()), host(iv_b.getWeightedMeasure()), 1.e-12, out, success);

    // The 'b' basis values must be evaluated at the aligned points
    const auto & bv_b = details_b.getBasisValues(panzer::BasisDescriptor(1,"HGrad"), id_b);
    testInterpolatesPoints(bv_b, node_coordinates_b, iv_b.getCubaturePoints(), out, success);
  }
}
