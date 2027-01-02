// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CDFEM_Support.hpp>
#include <Akri_DiagWriter.hpp>
#include <stk_util/diag/Timer.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_util/environment/RuntimeDoomed.hpp>
#include <Akri_Phase_Support.hpp>

namespace krino{

Edge_Interpolation_Model CDFEM_Support::the_edge_interpolation_model = PIECEWISE_LINEAR;

CDFEM_Support &
CDFEM_Support::get(stk::mesh::MetaData & meta)
{
  CDFEM_Support * support = const_cast<CDFEM_Support *>(meta.get_attribute<CDFEM_Support>());
  if (NULL == support)
  {
    support = new CDFEM_Support(meta);
    meta.declare_attribute_with_delete<CDFEM_Support>(support);
  }
  return *support;
}

CDFEM_Support &
CDFEM_Support::get(const stk::mesh::MetaData & meta)
{
  CDFEM_Support * support = const_cast<CDFEM_Support *>(meta.get_attribute<CDFEM_Support>());
  STK_ThrowRequireMsg(nullptr != support, "Could not find CDFEM_Support attribute on MetaData.");
  return *support;
}

bool CDFEM_Support::is_active(const stk::mesh::MetaData & meta)
{
  return Phase_Support::exists_and_has_phases_defined(meta);
}

CDFEM_Support::CDFEM_Support(stk::mesh::MetaData & meta)
  : my_meta(meta),
    my_aux_meta(AuxMetaData::get(meta)),
    my_simplex_generation_method(CUT_QUADS_BY_DEFAULT_METHOD),
    my_fully_coupled_cdfem(false),
    my_num_initial_decomposition_cycles(1),
    myGlobalIDsAreParallelConsistent(true),
    my_post_cdfem_refinement_levels(0),
    my_cdfem_edge_degeneracy_handling(SNAP_TO_NODE),
    my_cdfem_dof_edge_tol(0.0),
    my_internal_face_stabilization_multiplier(0.0),
    mySnappingSharpFeatureAngleInDegrees(0.),
    myLengthScaleTypeForInterfaceCFL(LOCAL_LENGTH_SCALE),
    myConstantLengthScaleForInterfaceCFL(0.),
    my_flag_use_hierarchical_dofs(false),
    my_flag_constrain_CDFEM_to_XFEM_space(false),
    my_flag_use_nonconformal_element_size(true),
    myFlagUseVelocityToEvaluateInterfaceCFL(false),
    my_timer_cdfem("CDFEM", sierra::Diag::sierraTimer())
{
  my_prolongation_model = ALE_CLOSEST_POINT;

  create_parts();
}

void CDFEM_Support::create_parts()
{
  my_parent_part = &my_meta.declare_part("CDFEM_PARENT_CONTEXT_BIT");
  my_child_part = &my_meta.declare_part("CDFEM_CHILD_CONTEXT_BIT");
  my_internal_side_part = &my_meta.declare_part("CDFEM_INTERNAL_SIDE");

  if (my_aux_meta.using_fmwk())
  {
    const bool restartOnlyIOPart = true;
    myChildNodePart = &my_aux_meta.declare_io_part_with_topology("CDFEM_CHILD_NODE", stk::topology::NODE, restartOnlyIOPart);
  }
  else
  {
    // Currently no need to output nodeset for krino usage
    myChildNodePart = &my_meta.declare_part_with_topology("CDFEM_CHILD_NODE", stk::topology::NODE);
  }
}

void CDFEM_Support::register_cdfem_mesh_displacements_field()
{
  STK_ThrowRequireMsg(my_meta.spatial_dimension() > 1, "Spatial dimension must be set and equal to 2 or 3.");

  const FieldType & vec_type = (my_meta.spatial_dimension() == 3) ? FieldType::VECTOR_3D : FieldType::VECTOR_2D;
  FieldRef cdfem_disp_field = my_aux_meta.register_field(cdfem_mesh_displacements_field_name(), vec_type, stk::topology::NODE_RANK, 2, 1, get_universal_part());
  set_cdfem_displacement_field(cdfem_disp_field);
}

void CDFEM_Support::register_cdfem_snap_displacements_field()
{
  STK_ThrowRequireMsg(my_meta.spatial_dimension() > 1, "Spatial dimension must be set and equal to 2 or 3.");

  const FieldType & vec_type = (my_meta.spatial_dimension() == 3) ? FieldType::VECTOR_3D : FieldType::VECTOR_2D;
  FieldRef cdfemSnapField = my_aux_meta.register_field(cdfem_snap_displacements_field_name(), vec_type, stk::topology::NODE_RANK, 2, 1, get_universal_part());
  set_cdfem_snap_displacement_field(cdfemSnapField);

  add_edge_interpolation_field(cdfemSnapField);
  add_do_not_snap_field(cdfemSnapField);
}

void CDFEM_Support::register_parent_node_ids_field()
{
  FieldType id_field_type = (my_aux_meta.get_assert_32bit_flag()) ? FieldType::UNSIGNED_INTEGER : FieldType::UNSIGNED_INTEGER_64;
  myParentNodeIdsField = my_aux_meta.register_field("CDFEM_UP_4_PARENT_NODE_IDS",
      id_field_type, stk::topology::NODE_RANK, 1,
      4, *myChildNodePart);
  myParentNodeWtsField = my_aux_meta.register_field("CDFEM_UP_4_PARENT_NODE_WTS",
      FieldType::REAL, stk::topology::NODE_RANK, 1,
      4, *myChildNodePart);
}

stk::mesh::Selector
CDFEM_Support::get_post_cdfem_refinement_selector() const
{
  stk::mesh::Selector selector = my_aux_meta.active_part();
  if (!my_post_cdfem_refinement_blocks.empty())
  {
    stk::mesh::PartVector blocks;
    for (auto && block_name : my_post_cdfem_refinement_blocks)
    {
      if (my_aux_meta.has_part(block_name))
      {
        stk::mesh::Part & block = my_aux_meta.get_part(block_name);
        blocks.push_back(&block);
      }
      else
      {
        stk::RuntimeDoomedAdHoc() << "post_cdfem_refinement_block " << block_name << " not found.\n";
      }
    }
    selector &= stk::mesh::selectUnion(blocks);
  }
  return selector;
}

void
CDFEM_Support::add_ale_prolongation_field(const FieldRef field)
{
  STK_ThrowAssert(field.valid());
  STK_ThrowRequireMsg(!is_interpolation_field(field), "Cannot add " << field.name() << " as ALE prolongation field because it is already an interpolation field.");
  STK_ThrowRequireMsg(!is_edge_interpolation_field(field), "Cannot add " << field.name() << " as interpolation field because it is already an edge interpolation field.");
  for ( unsigned is = 0; is < field.number_of_states(); ++is )
  {
    const stk::mesh::FieldState state = static_cast<stk::mesh::FieldState>(is);
    my_ale_prolongation_fields.insert(field.field_state(state));
  }
}

void
CDFEM_Support::add_interpolation_field(const FieldRef field)
{
  STK_ThrowAssert(field.valid());
  STK_ThrowRequireMsg(!is_ale_prolongation_field(field), "Cannot add " << field.name() << " as interpolation field because it is already an ALE prolongation field.");
  STK_ThrowRequireMsg(!is_edge_interpolation_field(field), "Cannot add " << field.name() << " as interpolation field because it is already an edge interpolation field.");
  for ( unsigned is = 0; is < field.number_of_states(); ++is )
  {
    const stk::mesh::FieldState state = static_cast<stk::mesh::FieldState>(is);
    my_interpolation_fields.insert(field.field_state(state));
  }
}

void
CDFEM_Support::add_do_not_snap_field_state(const FieldRef stateField)
{
  myDoNotSnapFields.insert(stateField);
}

void
CDFEM_Support::add_do_not_snap_field(const FieldRef field)
{
  for ( unsigned is = 0; is < field.number_of_states(); ++is )
  {
    const stk::mesh::FieldState state = static_cast<stk::mesh::FieldState>(is);
    add_do_not_snap_field_state(field.field_state(state));
  }
}

void
CDFEM_Support::add_edge_interpolation_field(const FieldRef field)
{
  STK_ThrowAssert(field.valid());
  STK_ThrowRequireMsg(!is_ale_prolongation_field(field), "Cannot add " << field.name() << " as interpolation field because it is already an ALE prolongation field.");
  STK_ThrowRequireMsg(!is_interpolation_field(field), "Cannot add " << field.name() << " as ALE prolongation field because it is already an interpolation field.");
  for ( unsigned is = 0; is < field.number_of_states(); ++is )
  {
    const stk::mesh::FieldState state = static_cast<stk::mesh::FieldState>(is);
    my_edge_interpolation_fields.insert(field.field_state(state));
  }
}

void
CDFEM_Support::set_snap_fields()
{
  mySnapFields = my_edge_interpolation_fields;

  if (get_resnap_method() == RESNAP_AFTER_USING_ALE_TO_UNSNAP ||
      get_resnap_method() == RESNAP_AFTER_USING_INTERPOLATION_TO_UNSNAP)
  {
    mySnapFields.insert(my_interpolation_fields.begin(), my_interpolation_fields.end());
  }

  for (auto && field : myDoNotSnapFields)
  {
    mySnapFields.erase(field);
  }

  FieldRef cdfemSnapField = get_cdfem_snap_displacements_field();
  if (cdfemSnapField.valid())
  {
    for ( unsigned is = 0; is < cdfemSnapField.number_of_states(); ++is )
    {
      const stk::mesh::FieldState state = static_cast<stk::mesh::FieldState>(is);
      mySnapFields.erase(cdfemSnapField.field_state(state));
    }
  }

  for (auto & field : mySnapFields)
    krinolog << "Snap field " << field.name()  << " (" << state_string(field.state()) << ")" << stk::diag::dendl;
}

void
CDFEM_Support::finalize_fields()
{
  krinolog << "Finalizing field prolongation strategies for CDFEM." << stk::diag::push << stk::diag::dendl;
  for ( auto && field_ptr : my_meta.get_fields() )
  {
    const FieldRef field(field_ptr);
    if( !field.type_is<double>() || field.field_state(stk::mesh::StateNew) == my_cdfem_displacements_field ) continue;

    if( field.entity_rank()==stk::topology::ELEMENT_RANK )
    {
      my_element_fields.insert(field);
    }

    if( field.entity_rank()!=stk::topology::NODE_RANK ) continue;

    const auto& initial_prolong_field_name_entry = my_initial_prolongation_field_name_map.find(field.name());
    if (initial_prolong_field_name_entry != my_initial_prolongation_field_name_map.end())
    {
      const std::string & src_field_name = initial_prolong_field_name_entry->second;
      STK_ThrowErrorMsgIf(!my_aux_meta.has_field(stk::topology::NODE_RANK, src_field_name),
          "Error: Could not find initial prolongation field with name " << src_field_name);

      // If the src field does not have the desired state, use StateNone (which is the same as StateNew).
      FieldRef src_field = my_aux_meta.get_field(stk::topology::NODE_RANK, src_field_name);
      stk::mesh::FieldState src_state = (field.state() < src_field.number_of_states()) ? field.state() : stk::mesh::StateNone;
      src_field = src_field.field_state(src_state);

      my_initial_prolongation_field_map[field] = src_field;
      krinolog << "Added "
          << src_field.name() << " (" << state_string(src_state) << ") as initial prolongation field for "
          << field.name()  << " (" << state_string(field.state()) << ")" << stk::diag::dendl;
    }

    if (std::find(my_force_ale_prolongation_fields.begin(),
            my_force_ale_prolongation_fields.end(),
            field.name()) != my_force_ale_prolongation_fields.end())
    {
      add_ale_prolongation_field(field);
    }

    if(is_interpolation_field(field))
    {
      krinolog << field.name() << " will use interpolation." << stk::diag::dendl;
      continue;
    }
    else if(is_edge_interpolation_field(field))
    {
      krinolog << field.name() << " will use edge interpolation." << stk::diag::dendl;
      continue;
    }
    else if(is_ale_prolongation_field(field))
    {
      krinolog << field.name() << " will use ALE prolongation." << stk::diag::dendl;
      continue;
    }
    else if (field.name() == "node_registry" || field.name() == "CDFEM_UP_4_PARENT_NODE_WTS")
    {
      krinolog << field.name() << " will not be modified." << stk::diag::dendl;
      continue;
    }

    krinolog << field.name() << " will be zeroed." << stk::diag::dendl;
    my_zeroed_fields.insert(field);
  }
  krinolog << stk::diag::pop << stk::diag::dendl;

  set_snap_fields();
}

void CDFEM_Support::set_capture_tolerance(const CaptureTolerance & tolerance)
{
  update_capture_tolerance(tolerance);
  myIsCaptureToleranceGiven = true;
}

void CDFEM_Support::use_snapping_capture_tolerance_unless_given()
{
  constexpr double snappingCaptureTolerance = 0.05;
  if (!myIsCaptureToleranceGiven) update_capture_tolerance(CaptureTolerance::relative(snappingCaptureTolerance));
}

void CDFEM_Support::update_capture_tolerance(const CaptureTolerance & tolerance)
{
  mySetCaptureTolerance = tolerance;
  if (has_nodal_capture_length_scale())
    myCaptureTolerance = tolerance.with_nodal_sizes(myNodalCaptureLengthField);
  else
    myCaptureTolerance = myCaptureLengthScale ? tolerance.with_length_scale(*myCaptureLengthScale) : tolerance;
}

void CDFEM_Support::apply_unresolved_feature_handling(const UnresolvedFeatureHandling handling)
{
  myUnresolvedFeatureHandling = handling;
  switch (handling)
  {
    case UnresolvedFeatureHandling::MAX_QUALITY:
      myMultipleCrossingEndTolerance = MultipleCrossingEndTolerance::NEAREST_END;
      break;
    case UnresolvedFeatureHandling::BALANCED:
      myMultipleCrossingEndTolerance = MultipleCrossingEndTolerance::THIRD_OF_EDGE;
      break;
    case UnresolvedFeatureHandling::MAX_CAPTURE:
      myMultipleCrossingEndTolerance = MultipleCrossingEndTolerance::CAPTURE_TOLERANCE;
      myDoSnapToMultipleCrossings = true; // only when snapping (does_snap_to_multiple_crossings)
      myDoMergeThinFeatures = true;
      break;
  }
}

std::vector<std::string> CDFEM_Support::check_options() const
{
  std::vector<std::string> errors;
  const bool isMaxCapture = myUnresolvedFeatureHandling == UnresolvedFeatureHandling::MAX_CAPTURE;
  if (myUnresolvedFeatureHandling)
  {
    if (myIsMultipleCrossingEndToleranceGiven)
      errors.push_back("unresolved_feature_handling sets multiple_crossing_end_tolerance; give one or the other.");
    if (myGivenSnapToMultipleCrossings)
      errors.push_back("unresolved_feature_handling sets snap_to_multiple_crossings; give one or the other.");
  }
  if (isMaxCapture && myGivenMergeThinFeatures == false)
    errors.push_back("unresolved_feature_handling: max_capture merges thin features; it cannot be given with merge_thin_features: off.");
  if (myDoMergeThinFeatures && !myCaptureLengthScale && !has_nodal_capture_length_scale())
    errors.push_back(isMaxCapture ?
        "unresolved_feature_handling: max_capture merges thin features, which needs a capture_length_scale." :
        "merge_thin_features needs a capture_length_scale, the length (or nodal lengths) the capture tolerance is a "
        "fraction of everywhere.");
  if (myGivenSnapToMultipleCrossings == true &&
      (!is_multiple_crossing_end_tolerance_capture_tolerance() ||
          my_cdfem_edge_degeneracy_handling != SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE))
    errors.push_back("snap_to_multiple_crossings needs cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows "
                     "and multiple_crossing_end_tolerance: capture_tolerance.");
  return errors;
}

void CDFEM_Support::set_capture_length_scale(const double lengthScale)
{
  STK_ThrowRequireMsg(!has_nodal_capture_length_scale(), "A capture length scale cannot be both a length and nodal.");
  STK_ThrowRequireMsg(lengthScale > 0., "A capture length scale must be more than 0, not " << lengthScale << ".");
  myCaptureLengthScale = lengthScale;
  myCaptureTolerance = mySetCaptureTolerance.with_length_scale(lengthScale);
}

void CDFEM_Support::set_nodal_capture_length_scale()
{
  STK_ThrowRequireMsg(!myCaptureLengthScale, "A capture length scale cannot be both a length and nodal.");
  if (!has_nodal_capture_length_scale())
    myNodalCaptureLengthField = my_aux_meta.register_field(
        "CDFEM_NODAL_CAPTURE_LENGTH", FieldType::REAL, stk::topology::NODE_RANK, 1, 1, get_universal_part());
  myCaptureTolerance = mySetCaptureTolerance.with_nodal_sizes(myNodalCaptureLengthField);
}

void CDFEM_Support::set_cdfem_edge_degeneracy_handling( const Edge_Degeneracy_Handling type )
{
  my_cdfem_edge_degeneracy_handling = type;
//  if (!Phase_Support::get(my_meta).has_one_levelset_per_phase())
//    set_resnap_method(RESNAP_USING_INTERPOLATION);
}

void CDFEM_Support::force_ale_prolongation_for_field(const std::string & field_name)
{
  my_force_ale_prolongation_fields.push_back(field_name);
}

bool
CDFEM_Support::add_initial_prolongation_field(const std::string & dest_field_name, const std::string & src_field_name)
{
  if (my_initial_prolongation_field_name_map.find(dest_field_name) != my_initial_prolongation_field_name_map.end())
  {
    return false;
  }
  my_initial_prolongation_field_name_map[dest_field_name] = src_field_name;
  return true;
}

FieldRef
CDFEM_Support::get_initial_prolongation_field(const FieldRef field) const
{
  auto iter = my_initial_prolongation_field_map.find(field);
  if (iter == my_initial_prolongation_field_map.end())
    return FieldRef();
  return iter->second;
}

void
CDFEM_Support::set_simplex_generation_method(const Simplex_Generation_Method & method)
{
  STK_ThrowAssert(method < MAX_SIMPLEX_GENERATION_METHOD);
  STK_ThrowRequireMsg(3 == my_meta.spatial_dimension() || method != CUT_QUADS_BY_NEAREST_EDGE_CUT, "Simplex generation method CUT_QUADS_BY_NEAREST_EDGE_CUT only supported in 3d.");
  my_simplex_generation_method = method;
}

} // namespace krino
