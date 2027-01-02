// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_Region.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh.hpp>
#include <Akri_AutomaticAura.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_RefinementDrivers.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_MeshInputOptions.hpp>
#include <stk_mesh/base/Field.hpp>
#include <cmath>
#include <stk_mesh/base/FieldBLAS.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <Akri_LevelSet.hpp>
#include <Akri_CreateInterfaceGeometry.hpp>
#include <Akri_MeshParts.hpp>
#include <Akri_MeshInterface.hpp>
#include <Akri_Phase_Support.hpp>
#include <Akri_ResultsOutputOptions.hpp>
#include <Akri_Simulation.hpp>
#include <stk_io/IossBridge.hpp>
#include <stk_io/StkMeshIoBroker.hpp>
#include <stk_io/WriteMesh.hpp>
#include <stk_util/environment/Env.hpp>
#include <stk_util/environment/EnvData.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <Akri_BoundingSurface.hpp>
#include <Akri_CDMesh_Refinement.hpp>
#include <Akri_MeshFromFile.hpp>
#include <Akri_OutputUtils.hpp>
#include <Akri_PlaneMeshExtent.hpp>
#include <Akri_PostProcess.hpp>
#include <Akri_RefinementManager.hpp>
#include <Akri_Surface_Manager.hpp>
#include <Akri_RefinementSupport.hpp>
#include <Akri_SmoothMeshRespectingMeshBasedGeometry.hpp>
#include <Ioss_GroupingEntity.h>
#include <Ioss_Region.h>
#include <stk_util/environment/RuntimeDoomed.hpp>

namespace krino{

//--------------------------------------------------------------------------------

Region::Region(Simulation & owning_simulation, const std::string & regionName)
: my_simulation(owning_simulation),
  my_name(regionName),
  my_timerRegion(std::string("Region ") + regionName, sierra::Diag::TIMER_REGION, my_simulation.get_timer()),
  my_timerInitialize("Initialize", my_timerRegion),
  my_timerExecute("Execute", my_timerRegion),
  my_timerMeshInput("Mesh input", my_timerRegion),
  my_timerMeshOutput("Mesh output", my_timerRegion)
{ /* %TRACE[ON]% */ Trace trace__("krino::Region::Region()"); /* %TRACE% */
  my_simulation.add_region(this);
  myOutputBroker = std::make_unique<stk::io::StkMeshIoBroker>(stk::EnvData::parallel_comm());

  my_results_options = std::make_unique<ResultsOutputOptions>();
}
//--------------------------------------------------------------------------------
Region::~Region()
{
}

static bool locally_has_64bit_ids_in_use_for_nodes_or_elements(const stk::mesh::BulkData & mesh)
{
  const uint64_t max32bitId = ~0U;
  for (auto entityRank : {stk::topology::NODE_RANK, stk::topology::ELEMENT_RANK})
    for (auto && bucketPtr : mesh.buckets(entityRank))
      for (auto && entity : *bucketPtr)
        if (mesh.identifier(entity) > max32bitId)
          return true;

  return false;
}

static bool cdfem_mesh_displacements_requested_in_results_fields(const std::string & cdfemMeshDisplacementsFieldName, const std::set<FieldName_OutputName_Pair> & resultsFields)
{
  for (auto && resultsField : resultsFields)
    if (stk::equal_case(resultsField.first, cdfemMeshDisplacementsFieldName))
      return true;
  return false;
}

//--------------------------------------------------------------------------------
void Region::commit()
{ /* %TRACE[ON]% */ Trace trace__("krino::Region::commit()"); /* %TRACE% */

  auto & meta = mesh_meta_data();

  if (my_simulation.is_transient())
    LevelSet::set_flag_is_transient(meta);

  LevelSet::setup(meta);
  CDFEM_Support & cdfem_support = CDFEM_Support::get(meta);
  RefinementSupport & refinementSupport = RefinementSupport::get(meta);
  AuxMetaData & auxMeta = AuxMetaData::get(meta);

  myPostProcessors.commit(meta);

  if (krino::CDFEM_Support::is_active(meta))
  {
    if (cdfem_mesh_displacements_requested_in_results_fields(CDFEM_Support::cdfem_mesh_displacements_field_name(), my_results_options->get_nodal_fields()))
      cdfem_support.register_cdfem_mesh_displacements_field();

    if (cdfem_support.get_num_initial_decomposition_cycles() > 1 || my_simulation.is_transient())
      cdfem_support.register_parent_node_ids_field(); // For non-transient simulations, still needed for piecewise linear location on previously cut edges

    cdfem_support.set_coords_field(auxMeta.get_current_coordinates());
  }

  auto & active_part = auxMeta.active_part();
  const stk::mesh::BulkData::AutomaticAuraOption auto_aura_option =
      does_region_need_automatic_aura(cdfem_support, myInitialMeshSmoothing, refinementSupport) ?
      stk::mesh::BulkData::AUTO_AURA : stk::mesh::BulkData::NO_AUTO_AURA;

  // The smoothing's displacements are kept with the snap displacements, so that the first step of a transient
  // simulation undoes them before decomposing again (see smooth_initial_mesh).
  if (cdfem_support.get_cdfem_edge_degeneracy_handling() == SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE ||
      (myInitialMeshSmoothing.smooth && krino::CDFEM_Support::is_active(meta)))
    cdfem_support.register_cdfem_snap_displacements_field();

  if (refinementSupport.get_initial_refinement_levels() > 0 || refinementSupport.get_interface_maximum_refinement_level() > 0 ||
      (krino::CDFEM_Support::is_active(meta) && cdfem_support.get_post_cdfem_refinement_levels() > 0))
  {
    RefinementManager & refinement = RefinementManager::get_or_create(meta);
    refinementSupport.set_non_interface_conforming_refinement(refinement);
  }

  if (krino::CDFEM_Support::is_active(meta))
  {
    cdfem_support.add_edge_interpolation_field(cdfem_support.get_coords_field());
    const Surface_Manager & surfaceManager = Surface_Manager::get(meta);
    for(auto&& ls : surfaceManager.get_levelsets())
    {
      cdfem_support.add_interpolation_field(ls->get_isovar_field());
    }
    cdfem_support.finalize_fields();
  }

  MeshInputOptions * db_options = MeshInputOptions::get(my_input_model_name);
  STK_ThrowRequire(db_options != nullptr && db_options->is_valid());
  if (db_options->use_generated_mesh())
  {
    set_generated_mesh_domain();
  }

  myMesh->populate_mesh(auto_aura_option);
  stkOutput().set_bulk_data( mesh_bulk_data() );

  if (auxMeta.get_assert_32bit_flag())
  {
    const bool has_64bit_ids_in_use = stk::is_true_on_any_proc(mesh_bulk_data().parallel(), locally_has_64bit_ids_in_use_for_nodes_or_elements(mesh_bulk_data()));
    STK_ThrowErrorMsgIf(has_64bit_ids_in_use, "Option use_32_bit ids is active, but input file uses 64 bit ids.");
  }
  else
  {
    mesh_bulk_data().set_large_ids_flag(true);
  }

  activate_all_entities(mesh_bulk_data(), active_part);

  // Before any refinement or decomposition, so these planes are placed from the input mesh.
  set_plane_offsets_from_mesh_extent(mesh_bulk_data());

  LevelSet::post_commit_setup(meta);
}

namespace {

static void zero_error_indicator(stk::mesh::BulkData & mesh)
{
  auto & meta = mesh.mesh_meta_data();
  auto indicator_field = AuxMetaData::get(meta).get_field(stk::topology::ELEMENT_RANK,
      RefinementSupport::get(meta).get_nonconformal_adapt_indicator_name());

  stk::mesh::field_fill(0., indicator_field);
}

static void refine_elements_near_interface(RefinementManager & refinement,
    const RefinementSupport & refinementSupport,
    stk::mesh::BulkData & mesh,
    const int numRefinementSteps,
    const bool doInitializeLS,
    const double time)
{
  std::function<void(int)> mark_elements_near_interface =
      [&mesh, &refinementSupport, numRefinementSteps, doInitializeLS, time]
       (int num_refinements)
      {
        if (doInitializeLS)
          LevelSet::initialize(mesh.mesh_meta_data(), time);
        if (num_refinements < numRefinementSteps)
        {
          const std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_interface_geometry(mesh.mesh_meta_data(), time);
          krino::mark_possible_cut_elements_for_adaptivity(mesh,
              refinementSupport.get_non_interface_conforming_refinement(),
              *interfaceGeometry,
              refinementSupport,
              num_refinements);
        }
      };

  perform_multilevel_adaptivity(refinement, mesh, mark_elements_near_interface, refinementSupport.get_do_not_refine_or_unrefine_selector(), refinementSupport.get_rebalance_interval());
}

static void refine_interface_elements(RefinementManager & refinement,
    const RefinementSupport & refinementSupport,
    stk::mesh::BulkData & mesh,
    const int numRefinementSteps,
    const bool doInitializeLS,
    const double time)
{
  std::function<void(int)> marker_function =
      [&mesh, &refinementSupport, numRefinementSteps, doInitializeLS, time]
       (int num_refinements)
      {
        if (doInitializeLS)
          LevelSet::initialize(mesh.mesh_meta_data(), time);
        if(num_refinements < numRefinementSteps)
        {
          const auto & auxMeta = krino::AuxMetaData::get(mesh.mesh_meta_data());
          const std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_interface_geometry(mesh.mesh_meta_data(), time);
          mark_interface_elements_for_adaptivity(mesh,
                refinementSupport.get_non_interface_conforming_refinement(),
                *interfaceGeometry,
                refinementSupport,
                auxMeta.get_current_coordinates(),
                num_refinements);
        }
      };

  perform_multilevel_adaptivity(refinement, mesh, marker_function, refinementSupport.get_do_not_refine_or_unrefine_selector(), refinementSupport.get_rebalance_interval());
}

static void refine_elements_that_intersect_interval(RefinementManager & refinement,
    const RefinementSupport & refinementSupport,
    stk::mesh::BulkData & mesh,
    const double time)
{
  const int numRefinementSteps = 2*refinementSupport.get_interface_maximum_refinement_level(); // Make sure refinement completes so that elements touching interval are fully refined
  std::function<void(int)> mark_elements_that_intersect_interval =
      [&mesh, &refinementSupport, numRefinementSteps, time]
       (int num_refinements)
      {
        constexpr bool isDefaultCoarsen = true;
        LevelSet::initialize(mesh.mesh_meta_data(), time);
        if (num_refinements < numRefinementSteps)
        {
          const std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_interface_geometry(mesh.mesh_meta_data(), time);
          krino::mark_elements_that_intersect_interval(mesh,
              refinementSupport.get_non_interface_conforming_refinement(),
              *interfaceGeometry,
              refinementSupport.get_refinement_interval(),
              refinementSupport.get_interface_minimum_refinement_level(),
              isDefaultCoarsen);
        }
      };

  perform_multilevel_adaptivity(refinement, mesh, mark_elements_that_intersect_interval, refinementSupport.get_do_not_refine_or_unrefine_selector(), refinementSupport.get_rebalance_interval());
}

static void refine_based_on_indicator_field(RefinementManager & refinement,
    const krino::RefinementSupport & refinementSupport,
    stk::mesh::BulkData & mesh,
    const int targetCount,
    const int numRefinementSteps,
    const double time)
{
  zero_error_indicator(mesh);
  const auto & indicatorFieldName = refinementSupport.get_nonconformal_adapt_indicator_name();

  std::function<void(int)> marker_function =
        [&refinement, &mesh, numRefinementSteps, targetCount, indicatorFieldName, time]
         (int num_refinements)
        {
          zero_error_indicator(mesh);
          LevelSet::initialize(mesh.mesh_meta_data(), time);
          if(num_refinements < numRefinementSteps)
          {
            mark_based_on_indicator_field(mesh, refinement, indicatorFieldName, numRefinementSteps,  num_refinements, targetCount);
          }
        };

  perform_multilevel_adaptivity(refinement, mesh, marker_function, refinementSupport.get_do_not_refine_or_unrefine_selector(), refinementSupport.get_rebalance_interval());
}

void do_adaptive_refinement(const krino::RefinementSupport & refinementSupport, const bool doInitializeLS, stk::mesh::BulkData & mesh, const double time)
{
  stk::diag::TimeBlock adapt_timer__(refinementSupport.get_timer());

  const auto targetCount = refinementSupport.get_nonconformal_adapt_target_count();
  auto & refinement = refinementSupport.get_non_interface_conforming_refinement();

  const int numRefinementLevels = refinementSupport.get_interface_maximum_refinement_level();

  if (targetCount > 0)
  {
    refine_based_on_indicator_field(refinement, refinementSupport, mesh, targetCount, numRefinementLevels, time);
  }
  else if (refinementSupport.has_refinement_interval())
  {
    refine_elements_that_intersect_interval(refinement, refinementSupport, mesh, time);
  }
  else
  {
    const bool doNearbyRefinementBeforeInterfaceRefinement = refinementSupport.do_nearby_refinement_before_interface_refinement();
    if (doNearbyRefinementBeforeInterfaceRefinement)
    {
      const int numNearbyRefinementSteps = numRefinementLevels;
      refine_elements_near_interface(refinement, refinementSupport, mesh, numNearbyRefinementSteps, doInitializeLS, time);
    }
    const int numInterfaceRefinementSteps = doNearbyRefinementBeforeInterfaceRefinement ? numRefinementLevels : (2*numRefinementLevels); // Make sure refinement completes so that interfacial elements are fully refined
    refine_interface_elements(refinement, refinementSupport, mesh, numInterfaceRefinementSteps, doInitializeLS, time);
  }
}

void do_post_adapt_uniform_refinement(const Simulation & simulation, const RefinementSupport & refinementSupport, const AuxMetaData  & /*auxMeta*/, stk::mesh::BulkData & mesh)
{
  if ( refinementSupport.get_post_adapt_refinement_levels() > 0 )
  {
    if ( simulation.is_transient() )
    {
      krinolog << "Can not do post-adaptivity uniform mesh refinement for transient problems...";
    }
    else
    {
      krinolog << "Performing " << refinementSupport.get_post_adapt_refinement_levels() << " levels of post-adaptivity uniform mesh refinement..." << std::endl;

      // Doing adaptive refinement with a uniform marker is better than doing uniform refinement here because of how
      // the transition elements are handled.
      auto & refinement = refinementSupport.get_non_interface_conforming_refinement();
      const int num_levels = refinementSupport.get_post_adapt_refinement_levels();
      FieldRef marker_field = refinement.get_marker_field_and_sync_to_host();

      std::function<void(int)> marker_function =
          [&mesh, marker_field, num_levels, &simulation]
           (int num_refinements)
          {
            LevelSet::initialize(mesh.mesh_meta_data(), simulation.get_current_time());
            if (num_refinements < num_levels)
            {
              stk::mesh::field_fill(1, marker_field);
            }
          };

      perform_multilevel_adaptivity(refinement, mesh, marker_function, refinementSupport.get_do_not_refine_or_unrefine_selector());
    }
  }
}

void do_post_cdfem_uniform_refinement(const Simulation & simulation, const CDFEM_Support & cdfemSupport, const RefinementSupport & refinementSupport, const AuxMetaData  & /*auxMeta*/, stk::mesh::BulkData & mesh)
{
  if ( cdfemSupport.get_post_cdfem_refinement_levels() > 0 )
  {
    const int num_levels = cdfemSupport.get_post_cdfem_refinement_levels();
    if ( simulation.is_transient() )
    {
      krinolog << "Can not do post-cdfem mesh refinement for transient problems...";
    }
    else
    {
      krinolog << "Performing " << num_levels << " levels of post-cdfem mesh refinement..." << std::endl;

      // Doing adaptive refinement with a uniform marker is better than doing uniform refinement here because of how
      // the transition elements are handled.
      auto & refinement = refinementSupport.get_non_interface_conforming_refinement();
      const stk::mesh::Selector & refinement_selector = cdfemSupport.get_post_cdfem_refinement_selector();
      std::function<void(int)> marker_function =
          [&refinement, num_levels, &refinement_selector](int num_refinements)
          {
            mark_selected_elements_for_refinement(refinement, num_refinements, num_levels, refinement_selector);
          };

      perform_multilevel_adaptivity(refinement, mesh, marker_function, stk::mesh::Selector()); // Empty selector (universal) allows CDFEM children to be refined
    }
  }
}

}

//--------------------------------------------------------------------------------
void Region::initialize()
{ /* %TRACE[ON]% */ Trace trace__("krino::Region::initialize()"); /* %TRACE% */
  stk::diag::TimeBlock timer__(my_timerInitialize);

  const bool cdfem_is_active = krino::CDFEM_Support::is_active(mesh_meta_data());
  krino::CDFEM_Support & cdfem_support = krino::CDFEM_Support::get(mesh_meta_data());
  const RefinementSupport & refinementSupport = RefinementSupport::get(mesh_meta_data());

  auto & bulk = mesh_bulk_data();
  const auto & auxMeta = AuxMetaData::get(mesh_meta_data());

  const bool doInitializeLSDuringRefinement = true;
  const bool doRefinement = refinementSupport.get_initial_refinement_levels() > 0 ||
      refinementSupport.get_interface_maximum_refinement_level() > 0 ||
      refinementSupport.get_post_adapt_refinement_levels() > 0;

  if (doRefinement)
  {
    cdfem_support.set_global_ids_are_NOT_parallel_consistent();

    auto & refinement = refinementSupport.get_non_interface_conforming_refinement();
    if (refinementSupport.get_initial_refinement_levels() > 0)
      refinement.do_uniform_refinement(refinementSupport.get_initial_refinement_levels());

    do_adaptive_refinement(refinementSupport, doInitializeLSDuringRefinement, bulk, get_current_time());

    do_post_adapt_uniform_refinement(my_simulation, refinementSupport, auxMeta, bulk);
  }

  if (cdfem_is_active)
  {
    const int num_init_decomp_cycles = cdfem_support.get_num_initial_decomposition_cycles();
    for (int icycle=0; icycle<num_init_decomp_cycles; ++icycle)
    {
      LevelSet::initialize(mesh_meta_data(), get_current_time());
      // initialize does not end with facets constructed so manually construct so they can be used for decomposition
      LevelSet::build_initial_facets(mesh_meta_data());
      const std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_interface_geometry(mesh_meta_data(), get_current_time());
      krino::CDMesh::decompose_mesh(bulk, *interfaceGeometry, my_simulation.get_time_step_count(), {});
    }

    do_post_cdfem_uniform_refinement(my_simulation, cdfem_support, refinementSupport, auxMeta, bulk);

    for (auto && part : krino::Phase_Support::get(mesh_meta_data()).get_nonconformal_parts())
    {
      if (stk::io::is_part_io_part(*part)) stk::io::remove_io_part_attribute(*part);
    }
  }

  if (myInitialMeshSmoothing.smooth)
    smooth_initial_mesh(bulk);

  LevelSet::initialize(mesh_meta_data(), get_current_time());

  if (my_simulation.is_transient())
  {
    // initialize does not end with the facets constructed so manually construct them now
    LevelSet::build_initial_facets(mesh_meta_data());
  }

  LevelSet::clear_initialization_data(mesh_meta_data()); // reclaim memory, harmless to call multiple times after we are done initializing

  turn_off_output_for_empty_io_parts(mesh_bulk_data(), auxMeta.active_part());
}

void Region::smooth_initial_mesh(stk::mesh::BulkData & mesh)
{
  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  const AuxMetaData & auxMeta = AuxMetaData::get(meta);
  const CoordinatesFieldRef coordsField(auxMeta.get_current_coordinates().field(), meta.spatial_dimension());

  // With CDFEM, the displacements are added to the snap displacements, which the first step of a
  // transient simulation undoes (unsnap_mesh): the next decomposition starts from the unsmoothed mesh,
  // whose child nodes are on their parent edges.
  FieldRef cdfemSnapField;
  if (krino::CDFEM_Support::is_active(meta))
    cdfemSnapField = CDFEM_Support::get(meta).get_cdfem_snap_displacements_field();
  if (cdfemSnapField.valid())
    stk::mesh::field_axpby(-1.0, coordsField, +1.0, cdfemSnapField);

  if (!myInitialMeshSmoothing.boundaryNodesSlide)
    smooth_mesh_keeping_boundary_nodes_fixed(mesh, coordsField, auxMeta.active_part());
  else if (myInitialMeshSmoothing.sharpFeatureAngleInDegrees)
    smooth_mesh_respecting_mesh_based_geometry(mesh, coordsField, auxMeta.active_part(),
        std::cos(*myInitialMeshSmoothing.sharpFeatureAngleInDegrees * M_PI / 180.));
  else
    smooth_mesh_respecting_mesh_based_geometry(mesh, coordsField, auxMeta.active_part());

  if (cdfemSnapField.valid())
    stk::mesh::field_axpby(+1.0, coordsField, +1.0, cdfemSnapField);
}

static void unsnap_mesh(const CDFEM_Support & cdfemSupport)
{
  FieldRef cdfemSnapField = cdfemSupport.get_cdfem_snap_displacements_field();
  if (cdfemSnapField.valid())
  {
    FieldRef coordsField = cdfemSupport.get_coords_field();
    FieldRef oldSnapDisplacements = cdfemSnapField.field_state(stk::mesh::StateOld);
    stk::mesh::field_axpby(-1.0, oldSnapDisplacements, +1.0, coordsField);
    stk::mesh::field_fill(0., cdfemSnapField);
  }
}

// Whether the mesh is decomposed again this step.  Cutting only, not when the decomposition still represents the
// interfaces within the capture tolerance (CDMesh::decomposition_needs_update), as Aria decides.  Snapping, every step:
// the mesh was unsnapped at the start of the step (unsnap_mesh).
bool Region::decomposition_needs_update(const InterfaceGeometry & interfaceGeometry) const
{
  const CDFEM_Support & cdfemSupport = CDFEM_Support::get(mesh_meta_data());
  if (cdfemSupport.get_cdfem_edge_degeneracy_handling() != SNAP_TO_NODE)
    return true;
  const bool needsUpdate = krino::CDMesh::decomposition_needs_update(mesh_bulk_data(), interfaceGeometry);
  krinolog << "Step " << my_simulation.get_time_step_count() << ": "
           << (needsUpdate ? "the interfaces have moved, decomposing the mesh again" :
                             "the decomposition still represents the interfaces, not decomposing the mesh again")
           << stk::diag::dendl;
  return needsUpdate;
}

//--------------------------------------------------------------------------------

void Region::execute()
{ /* %TRACE[ON]% */ Trace trace__("krino::Region::execute()"); /* %TRACE% */
  stk::diag::TimeBlock timer__(my_timerExecute);

  if (krino::CDFEM_Support::is_active(mesh_meta_data()))
    unsnap_mesh(CDFEM_Support::get(mesh_meta_data()));

  const RefinementSupport & refinementSupport = RefinementSupport::get(mesh_meta_data());
  const bool doRefinement = refinementSupport.get_interface_maximum_refinement_level() > 0 ||
      refinementSupport.get_post_adapt_refinement_levels() > 0;

  if (doRefinement && !krino::CDFEM_Support::is_active(mesh_meta_data()))
  {
    const bool doInitializeLSDuringRefinement = false;
    auto & bulk = mesh_bulk_data();
    const auto & auxMeta = AuxMetaData::get(mesh_meta_data());

    do_adaptive_refinement(refinementSupport, doInitializeLSDuringRefinement, bulk, get_current_time());
    do_post_adapt_uniform_refinement(my_simulation, refinementSupport, auxMeta, bulk);
    mesh_topology_has_changed();
  }

  const double timeN = get_old_time();
  const double timeNp1 = get_current_time();

  const Surface_Manager & surfaceManager = Surface_Manager::get(mesh_meta_data());
  for(auto&& ls : surfaceManager.get_levelsets())
  {
    if (!ls->get_interface_velocity().empty())
      ls->advance_semilagrangian_using_velocity_string_expression(timeN, timeNp1);
    else if (ls->get_reinitialize_every_step())
      ls->initialize(timeNp1);
  }

  if (krino::CDFEM_Support::is_active(mesh_meta_data()))
  {
    const std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_interface_geometry(mesh_meta_data(), get_current_time());
    if (decomposition_needs_update(*interfaceGeometry))
    {
      if (refinementSupport.get_interface_maximum_refinement_level() > 0)
      {
        const auto & auxMeta = AuxMetaData::get(mesh_meta_data());
        krino::CDMesh::nonconformal_adaptivity(mesh_bulk_data(), auxMeta.get_current_coordinates(), *interfaceGeometry);
      }

      krino::CDMesh::decompose_mesh(mesh_bulk_data(), *interfaceGeometry, my_simulation.get_time_step_count(), {});
      mesh_topology_has_changed();
    }
  }

  myPostProcessors.postprocess(mesh_bulk_data(), AuxMetaData::get(mesh_meta_data()).get_current_coordinates(), timeNp1);
}

unsigned Region::spatial_dimension() const { return mesh_meta_data().spatial_dimension(); }
const stk::mesh::BulkData& Region::mesh_bulk_data() const { return myMesh->bulk_data(); }
stk::mesh::BulkData& Region::mesh_bulk_data() { return myMesh->bulk_data(); }
const stk::mesh::MetaData& Region::mesh_meta_data() const { return myMesh->meta_data(); }
stk::mesh::MetaData& Region::mesh_meta_data() { return myMesh->meta_data(); }
double Region::time_step() const { return my_simulation.get_time_step(); }
double Region::get_current_time() const { return my_simulation.get_current_time(); }
double Region::get_old_time() const { return my_simulation.get_old_time(); }

stk::io::StkMeshIoBroker & Region::stkOutput()
{
  STK_ThrowRequire(myOutputBroker);
  return *myOutputBroker;
}

void Region::create_output_mesh()
{
  myIsOutputFileCreatedAndCurrent = true;

  if(!my_results_options->is_output_enabled()) return;

  my_results_options->get_scheduler().set_termination_time(my_simulation.get_stop_time());

  stkOutput().set_enable_all_face_sides_shell_topo(true);

  const std::string baseFileName = my_results_options->get_filename();
  Ioss::PropertyManager fileProperties(my_results_options->get_properties());
  fileProperties.add(Ioss::Property("base_filename", baseFileName));

  std::string filename = baseFileName;
  if (myOutputFileNumRevisions > 0)
  {
    std::shared_ptr<Ioss::Region> ioRegion = stkOutput().get_output_ioss_region(myOutputFileIndex);
    int stateCount = ioRegion->get_property("state_count").get_int();
    if (ioRegion->property_exists("state_offset"))
      stateCount += ioRegion->get_property("state_offset").get_int();
    filename = create_file_name(baseFileName, myOutputFileNumRevisions);
    fileProperties.add(Ioss::Property("state_offset", stateCount));
  }

  const auto oldOutputFileIndex = myOutputFileIndex;
  myOutputFileIndex = stkOutput().create_output_mesh(filename, stk::io::WRITE_RESULTS, fileProperties);

  if (myOutputFileNumRevisions > 0)
    stkOutput().close_output_mesh(oldOutputFileIndex);

  std::shared_ptr<stk::mesh::Selector> active_selector = std::make_shared<stk::mesh::Selector>(AuxMetaData::get(mesh_meta_data()).active_part());
  stkOutput().set_subset_selector(myOutputFileIndex, active_selector);

  declare_output_variables(myOutputFileIndex);

  myOutputFileNumRevisions++;
}

void
Region::declare_output_variables(size_t result_output_index)
{
  for (auto && outField : my_results_options->get_nodal_fields())
  {
    const std::string & varName = outField.first;
    const std::string & newName = outField.second;
    stk::mesh::FieldBase *theField = mesh_meta_data().get_field(stk::topology::NODE_RANK, varName);
    if ( nullptr == theField )
    {
      krinolog << "Sorry, no nodal field by the name " << varName << std::endl;
      krinolog << "Available fields: " << std::endl;
      for (auto && field : mesh_meta_data().get_fields(stk::topology::NODE_RANK))
      {
        krinolog << "  " << field->name() << std::endl;
      }
    }
    else
    {
      stkOutput().add_field(result_output_index, *theField, newName);
    }
  }

  for (auto && outField : my_results_options->get_element_fields())
  {
    const std::string & varName = outField.first;
    const std::string & newName = outField.second;
    stk::mesh::FieldBase *theField = mesh_meta_data().get_field(stk::topology::ELEMENT_RANK, varName);
    if ( nullptr == theField )
    {
      krinolog << "Sorry, no element field by the name " << varName << std::endl;
      krinolog << "Available fields: " << std::endl;
      for (auto && field : mesh_meta_data().get_fields(stk::topology::ELEMENT_RANK))
      {
        krinolog << "  " << field->name() << std::endl;
      }
    }
    else
    {
      stkOutput().add_field(result_output_index, *theField, newName);
    }
  }
}

static std::vector<stk::mesh::Part*> get_output_surfaces_from_names(const stk::mesh::MetaData & meta, const std::set<std::string> & interfaceSurfaceNames)
{
  std::vector<stk::mesh::Part*> surfaces;
  for (auto & surfName : interfaceSurfaceNames)
  {
    stk::mesh::Part * surf = meta.get_part(surfName);
    if (surf == nullptr)
    {
      stk::RuntimeDoomedAdHoc() << "Error: When processing surfaces for output, no surface found with name " << surfName << "\n";
    }
    else if (surf->primary_entity_rank() != meta.side_rank())
    {
      stk::RuntimeDoomedAdHoc() << "Error: When processing surfaces for output, " << surfName << " is not a side rank part.\n";
    }
    else
    {
      if (surf->subsets().size() > 1 || meta.get_blocks_touching_surface(surf).size() > 1)
      {
        if (krino::Phase_Support::get(meta).is_interface(*surf))
          stk::RuntimeDoomedAdHoc() << "Error: When processing surfaces for output, " << surfName << " is a double-sided interface surface.  Use only single sided interface surfaces.\n";
        else
          krinolog << "Warning: When processing surfaces for output, " << surfName << " touches multiple blocks. If this is a double-sided sideset, this will lead to double-sided shells in the output.\n";
      }
      surfaces.push_back(surf);
    }
  }
  return surfaces;
}

void Region::process_volume_output()
{
  stk::diag::TimeBlock mesh_output_timeblock(my_timerMeshOutput);

  stk::util::Scheduler & scheduler = my_results_options->get_scheduler();
  const double currentTime = my_simulation.get_current_time();

  if (scheduler.is_it_time(currentTime, my_simulation.get_time_step_count()))
  {
    if(!myIsOutputFileCreatedAndCurrent) create_output_mesh();

    stkOutput().process_output_request(myOutputFileIndex, currentTime);
  }
}

void Region::process_surface_output()
{
  stk::diag::TimeBlock mesh_output_timeblock(my_timerMeshOutput);

  stk::util::Scheduler & scheduler = my_results_options->get_surface_output_scheduler();
  if (my_results_options->is_surface_output_enabled() && scheduler.is_it_time(my_simulation.get_current_time(), my_simulation.get_time_step_count()))
  {
    if (krino::CDFEM_Support::is_active(mesh_meta_data()))
    {
      const krino::CDFEM_Support & cdfemSupport = krino::CDFEM_Support::get(mesh_meta_data());
      const std::vector<stk::mesh::Part*> & surfaces = get_output_surfaces_from_names(mesh_meta_data(), my_results_options->get_surface_shells_surface_names());
      const stk::mesh::Part & activePart = AuxMetaData::get(mesh_meta_data()).active_part();
      write_shells_for_surfaces(mesh_bulk_data(), cdfemSupport.get_coords_field(), surfaces, activePart, my_results_options->get_surface_shells_filename(), myInterfaceFacetsFileIndex++);
    }
    else
    {
      krinolog << "Skipping output of interface facets because CDFEM/cThruAMR are not enabled" << stk::diag::dendl;
    }
  }
}

void Region::process_output()
{
  process_volume_output();
  process_surface_output();
}

void
Region::associate_input_mesh(const std::string & model_name, bool assert_32bit_ids, bool force_64bit_ids)
{
  stk::diag::TimeBlock mesh_input_timeblock(my_timerMeshInput);

  MeshInputOptions * db_options = MeshInputOptions::get(model_name);
  STK_ThrowRequireMsg(db_options != nullptr, "No finite element model found with name " << model_name);
  my_input_model_name = model_name;

  STK_ThrowRequire(db_options->is_valid());
  if (db_options->use_generated_mesh())
  {
    stk::topology generated_mesh_element_type = db_options->get_generated_mesh_element_type();
    myMesh = std::make_unique<BoundingBoxMesh>(generated_mesh_element_type, stk::EnvData::parallel_comm());
  }
  else
  {
    myMesh = std::make_unique<MeshFromFile>(db_options->get_filename(), stk::EnvData::parallel_comm(), db_options->get_decomposition_method(), db_options->get_use_all_sides_for_shells());
  }

  {
    stk::mesh::Selector activeSelector = AuxMetaData::get(mesh_meta_data()).active_part();
    stkOutput().set_active_selector(activeSelector);
  }

  if (assert_32bit_ids)
  {
    AuxMetaData::get(mesh_meta_data()).set_assert_32bit_flag();
  }
  if (!force_64bit_ids)
  {
    AuxMetaData::get(mesh_meta_data()).clear_force_64bit_flag();
  }
}

void
Region::set_generated_mesh_domain()
{
  MeshInputOptions * db_options = MeshInputOptions::get(my_input_model_name);
  STK_ThrowRequire(db_options != nullptr);
  BoundingBoxMesh* bboxMesh = dynamic_cast<BoundingBoxMesh*>(myMesh.get());
  STK_ThrowRequire(bboxMesh != nullptr);
  bboxMesh->set_mesh_structure_type(db_options->get_generated_mesh_structure_type());
  const double mesh_size = db_options->get_generated_mesh_size();
  if (db_options->get_generated_mesh_domain_type() == MeshInputOptions::GENERATED_MESH_FOR_SPECIFIED_DOMAIN)
  {
    typename BoundingBoxMesh::BoundingBoxType bbox;
    const std::vector<double> & domain = db_options->get_generated_mesh_domain();
    if (db_options->get_generated_mesh_spatial_dimension() == 2)
    {
      STK_ThrowRequire(domain.size() == 4);
      const stk::math::Vector3d min(domain[0], domain[1], 0.);
      const stk::math::Vector3d max(domain[2], domain[3], 0.);
      STK_ThrowRequireMsg(max[0]>min[0] && max[1]>min[1], "Invalid domain specified.");
      bbox = BoundingBoxMesh::BoundingBoxType(min, max);
    }
    else
    {
      STK_ThrowRequire(domain.size() == 6);
      const stk::math::Vector3d min(domain[0], domain[1], domain[2]);
      const stk::math::Vector3d max(domain[3], domain[4], domain[5]);
      STK_ThrowRequireMsg(max[0]>min[0] && max[1]>min[1] && max[2]>min[2], "Invalid domain specified.");
      bbox = BoundingBoxMesh::BoundingBoxType(min, max);
    }
    bboxMesh->set_domain(bbox, mesh_size);
  }
  else
  {
    typename BoundingBoxMesh::BoundingBoxType domain_bbox;
    const Surface_Manager & surfaceManager = Surface_Manager::get(mesh_meta_data());
    for(auto&& ls : surfaceManager.get_levelsets())
    {
      if (ls->has_IC_surfaces())
      {
        const BoundingBox ls_IC_surf_bbox = ls->get_IC_surface_bounding_box();
        domain_bbox.accommodate(ls_IC_surf_bbox);
        STK_ThrowRequireMsg(domain_bbox.valid(), "Cannot accommodate level set initialization surfaces because at least one is unbounded (maybe a plane?).");
      }
    }

    typename Surface::BoundingBoxType surfaceBbox;
    for(auto&& boundingSurface : surfaceManager.get_bounding_surfaces())
    {
      boundingSurface->surface().insert_into(surfaceBbox);
      STK_ThrowRequireMsg(surfaceBbox.valid(), "Cannot accommodate bounding surfaces because at least one is unbounded (maybe a plane?).");
    }
    if (surfaceBbox.valid())
      domain_bbox.accommodate(surfaceBbox);

    if (db_options->get_generated_mesh_spatial_dimension() == 2)
    {
      stk::math::Vector3d min = domain_bbox.get_min();
      stk::math::Vector3d max = domain_bbox.get_max();
      min[2] = 0.;
      max[2] = 0.;
      domain_bbox = typename BoundingBoxMesh::BoundingBoxType(min, max);
    }
    bboxMesh->set_domain(domain_bbox, mesh_size, 1);
  }
}

} // namespace krino

