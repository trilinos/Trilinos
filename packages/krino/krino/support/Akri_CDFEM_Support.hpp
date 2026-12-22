// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_SUPPORT_AKRI_CDFEM_SUPPORT_HPP_
#define KRINO_KRINO_SUPPORT_AKRI_CDFEM_SUPPORT_HPP_

#include <Akri_FieldRef.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_CaptureTolerance.hpp>
#include <Akri_MultipleCrossingEndTolerance.hpp>
#include <string>
#include <vector>
// TEMPORARY COMPATIBILITY INCLUDE -- REMOVE ME.
// Before the krino library modularization, LS_Field was visible transitively
// wherever the CDFEM/levelset headers were included.  External callers
// (platoengine third_party_integration/krino, e.g. KrinoLevelSetPolicy.cpp)
// include this header and rely on the COMPLETE ::krino::LS_Field type being
// available (they construct LS_Field, so a forward declaration is not enough),
// without directly including Akri_LS_Field.hpp.  Both this header and
// Akri_LS_Field.hpp live in krino_interface_geometry, so pulling it in here is
// layering-safe.  The permanent fix is for those callers to include
// <Akri_LS_Field.hpp> directly, then drop this include.
#include <map>
#include <optional>

#include <Akri_LS_Field.hpp>
#include <stk_mesh/base/Field.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_util/diag/Timer.hpp>

namespace krino {

class Phase_Support;
class RefinementManager;

enum Prolongation_Model
{
  ALE_CLOSEST_POINT=0,
  ALE_CLOSEST_NODE,
  INTERPOLATION,
  MAX_PROLONGATION_MODEL
};

enum Edge_Interpolation_Model
{
  PIECEWISE_LINEAR=0,
  CONSTRAINED_LINEAR,
  MAX_EDGE_INTERPOLATION_MODEL
};

enum Edge_Degeneracy_Handling
{
  SNAP_TO_NODE=0,
  SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE,
  MAX_EDGE_DEGENERACY_HANDLING_TYPE
};

// How snapping to the interface chooses among the snaps that pass the quality filter.
// QUALITY: by snap rank (face and volume intersection points before edges), then the quality after
//   the snap.
// PREDICTABLE: by snap rank, then the snap distance, then (for edge intersection points) the rate
//   at which the snap distance grows with the level set at the node, then location.  The choice
//   for a small increase of the level set is then the one predicted at the current design, so a
//   snapped node on the interface, which does not move, moves along a predictable edge; used for
//   the shape sensitivities with snapping.
enum class Snap_Selection
{
  QUALITY,
  PREDICTABLE
};

// How the decomposition handles the features of the surfaces it cannot capture (unresolved_feature_handling), as a
// setting of the multiple-crossing dials: MAX_QUALITY moves every multiple crossing to the nearer end of its edge
// (nearest_end); BALANCED moves those within a third of an edge (third_of_edge, also without the option); MAX_CAPTURE
// cuts those farther than the capture tolerance, snaps to them, and merges thin features (capture_tolerance,
// snap_to_multiple_crossings, merge_thin_features).  Resolved (identified and cut) features are captured in each.
enum class UnresolvedFeatureHandling
{
  MAX_QUALITY,
  BALANCED,
  MAX_CAPTURE
};

enum Resnap_Method
{
  RESNAP_AFTER_USING_ALE_TO_UNSNAP=0,
  RESNAP_AFTER_USING_INTERPOLATION_TO_UNSNAP,
  RESNAP_USING_INTERPOLATION,
  RESNAP_USING_INTERFACE_ON_PREVIOUS_SNAPPED_MESH,
  MAX_RESNAP_METHOD
};

enum Simplex_Generation_Method
{
  CUT_QUADS_BY_GLOBAL_IDENTIFIER=0,
  CUT_QUADS_BY_LARGEST_ANGLE,
  CUT_QUADS_BY_NEAREST_EDGE_CUT,
  CUT_QUADS_BY_DEFAULT_METHOD,
  MAX_SIMPLEX_GENERATION_METHOD
};

enum Interface_CFL_Length_Scale
{
  CONSTANT_LENGTH_SCALE=0,
  LOCAL_LENGTH_SCALE,
  L1_NORM_LENGTH_SCALE,
  MAX_LENGTH_SCALE_TYPE
};

class CDFEM_Support {
public:

  CDFEM_Support(stk::mesh::MetaData & meta);
  ~CDFEM_Support() {}
  CDFEM_Support(CDFEM_Support const&) = delete;
  CDFEM_Support& operator=(CDFEM_Support const&) = delete;

  static CDFEM_Support & get(stk::mesh::MetaData & meta);
  static CDFEM_Support & get(const stk::mesh::MetaData & meta);
  static void use_constrained_edge_interpolation() { the_edge_interpolation_model = CONSTRAINED_LINEAR; }
  static Edge_Interpolation_Model get_edge_interpolation_model() { return the_edge_interpolation_model; }
  static std::string cdfem_mesh_displacements_field_name() { return "CDFEM_MESH_DISPLACEMENTS"; }
  static std::string cdfem_snap_displacements_field_name() { return "CDFEM_SNAP_DISPLACEMENTS"; }

  static bool is_active(const stk::mesh::MetaData & meta);

  stk::mesh::MetaData & get_mesh_meta() { return my_meta; }
  const stk::mesh::MetaData & get_mesh_meta() const { return my_meta; }
  Prolongation_Model get_prolongation_model() const { return my_prolongation_model; }
  void set_prolongation_model(const Prolongation_Model & model) { my_prolongation_model = model; }
  Simplex_Generation_Method get_simplex_generation_method() const { return my_simplex_generation_method; }
  void set_simplex_generation_method(const Simplex_Generation_Method & method);
  bool get_global_ids_are_parallel_consistent() const { return myGlobalIDsAreParallelConsistent; }
  void set_global_ids_are_NOT_parallel_consistent() { myGlobalIDsAreParallelConsistent = false; }
  Snap_Selection get_snap_selection() const { return mySnapSelection; }
  void set_snap_selection(const Snap_Selection selection) { mySnapSelection = selection; }
  void set_snapping_sharp_feature_angle_in_degrees(const double snappingSharpFeatureAngleInDegrees) { mySnappingSharpFeatureAngleInDegrees = snappingSharpFeatureAngleInDegrees; }
  double get_snapping_sharp_feature_angle_in_degrees() const { return mySnappingSharpFeatureAngleInDegrees; }
  void set_is_transient(const bool isTransient) { myFlagIsTransient = isTransient; }
  bool get_is_transient() const { return myFlagIsTransient; }

  void create_parts();

  void register_cdfem_mesh_displacements_field();
  void register_cdfem_snap_displacements_field();
  void register_parent_node_ids_field();

  void setup_fields();
  void finalize_fields();
  void set_cdfem_displacement_field(const FieldRef field) { my_cdfem_displacements_field = field; }
  void set_cdfem_snap_displacement_field(const FieldRef field) { myCDFEMSnapDisplacementsField = field; }
  void add_ale_prolongation_field(const FieldRef field);
  void add_interpolation_field(const FieldRef field);
  void add_edge_interpolation_field(const FieldRef field);
  void add_do_not_snap_field_state(const FieldRef stateField);
  void add_do_not_snap_field(const FieldRef field);

  void set_coords_field(const FieldRef coordsField) { my_coords_field = coordsField; add_edge_interpolation_field(coordsField); }
  const FieldRef get_coords_field() const { return my_coords_field; }

  const FieldRef get_cdfem_displacements_field() { return my_cdfem_displacements_field; }
  const FieldRef get_cdfem_snap_displacements_field() const { return myCDFEMSnapDisplacementsField; }
  const FieldSet & get_ale_prolongation_fields() const { return my_ale_prolongation_fields; }
  const FieldSet & get_interpolation_fields() const { return my_interpolation_fields; }
  const FieldSet & get_edge_interpolation_fields() const { return my_edge_interpolation_fields; }
  const FieldSet & get_zeroed_fields() const { return my_zeroed_fields; }
  const FieldSet & get_element_fields() const { return my_element_fields; }
  const FieldSet & get_snap_fields() const { return mySnapFields; }

  bool add_initial_prolongation_field(const std::string & dest_field_name, const std::string & src_field_name);
  FieldRef get_initial_prolongation_field(const FieldRef field) const;

  stk::mesh::Part & get_parent_part() const { return *my_parent_part; }
  stk::mesh::Part & get_child_part() const { return *my_child_part; }
  stk::mesh::Part & get_internal_side_part() const { return *my_internal_side_part; }
  stk::mesh::Part & get_active_part() const { return my_aux_meta.active_part(); }
  stk::mesh::Part & get_universal_part() const { return my_meta.universal_part(); }
  stk::mesh::Part & get_locally_owned_part() const { return my_meta.locally_owned_part(); }
  stk::mesh::Part & get_globally_shared_part() const { return my_meta.globally_shared_part(); }

  stk::mesh::Selector get_post_cdfem_refinement_selector() const;

  stk::mesh::Part & get_child_node_part() const { return *myChildNodePart; }
  FieldRef get_parent_node_ids_field() const { return myParentNodeIdsField; }
  FieldRef get_parent_node_weights_field() const { return myParentNodeWtsField; }

  void activate_fully_coupled_cdfem() { my_fully_coupled_cdfem = true; }
  bool fully_coupled_cdfem() const { return my_fully_coupled_cdfem; }

  void set_post_cdfem_refinement_levels(int levels) { my_post_cdfem_refinement_levels = levels; }
  int get_post_cdfem_refinement_levels() const { return my_post_cdfem_refinement_levels; }
  void set_post_cdfem_refinement_blocks(const std::vector<std::string> & post_cdfem_refinement_blocks) { my_post_cdfem_refinement_blocks = post_cdfem_refinement_blocks; }
  void set_num_initial_decomposition_cycles(int num_initial_decomposition_cycles) { my_num_initial_decomposition_cycles = num_initial_decomposition_cycles; }
  int get_num_initial_decomposition_cycles() const { return (my_num_initial_decomposition_cycles > 1) ? my_num_initial_decomposition_cycles : 1; }

  bool is_ale_prolongation_field(const FieldRef field) const
  {
    return (my_ale_prolongation_fields.find(field) != my_ale_prolongation_fields.end());
  }
  bool is_interpolation_field(const FieldRef field) const
  {
    return (my_interpolation_fields.find(field) != my_interpolation_fields.end());
  }
  bool is_edge_interpolation_field(const FieldRef field) const
  {
    return (my_edge_interpolation_fields.find(field) != my_edge_interpolation_fields.end());
  }

  void use_nonconformal_element_size(bool flag) { my_flag_use_nonconformal_element_size = flag; }
  bool use_nonconformal_element_size() const { return my_flag_use_nonconformal_element_size; }

  void set_use_facets_instead_of_levelset_fields(bool flag) { myFlagUseFacetsInsteadOfLsFields = flag; }
  bool use_facets_instead_of_levelset_fields() const { return myFlagUseFacetsInsteadOfLsFields; }

  Edge_Degeneracy_Handling get_cdfem_edge_degeneracy_handling() const { return my_cdfem_edge_degeneracy_handling; }
  // Whether the sharp features of the surfaces (corners, sharp edges, and the lines and points
  // where three or more phases meet) are captured at all: not with the region's
  // cdfem_options: surface_feature_capture: off.  Unless set, they are.
  void set_cut_sharp_features_before_surfaces(const bool flag)
  {
    myCutSharpFeaturesBeforeSurfaces = flag;
  }
  bool cut_sharp_features_before_surfaces() const
  {
    return myCutSharpFeaturesBeforeSurfaces.value_or(true);
  }
  // Whether the sharp features are captured only by snapping to them (surface_feature_capture:
  // only_during_snapping): the cutting before the surfaces then cuts only the multiple edge crossings,
  // not the corners, the sharp-edge crossings, or the lines and points where three or more phases
  // meet, which remain candidates for snapping.  Unless set, it is false.  It matters only when the
  // features are captured (cut_sharp_features_before_surfaces).
  void set_capture_sharp_features_only_during_snapping(const bool flag)
  {
    myCaptureSharpFeaturesOnlyDuringSnapping = flag;
  }
  bool capture_sharp_features_only_during_snapping() const { return myCaptureSharpFeaturesOnlyDuringSnapping; }
  // Whether the sharp features are cut before the surfaces (surface_feature_capture: on): captured,
  // and not only during snapping.
  bool cuts_sharp_features() const
  {
    return cut_sharp_features_before_surfaces() && !capture_sharp_features_only_during_snapping();
  }
  void set_cdfem_edge_degeneracy_handling( const Edge_Degeneracy_Handling type );

  stk::diag::Timer & get_timer_cdfem() const { return my_timer_cdfem; }

  // When a crossing is close enough to a node, edge or face to be captured by it: the tolerance set,
  // or, with a capture length scale (capture_length_scale), its fraction of that length instead of
  // the mesh entity's size, in whichever order they are set.  A length scale is more than 0.
  void set_capture_tolerance(const CaptureTolerance & tolerance);
  // Snapping's capture tolerance where none is given (cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
  // without cdfem_edge_tolerance): a twentieth instead of cutting's thousandth.  A tolerance given before or after it
  // is kept, so the order of the options does not matter.
  void use_snapping_capture_tolerance_unless_given();
  void set_capture_length_scale(const double lengthScale);
  const CaptureTolerance & get_capture_tolerance() const { return myCaptureTolerance; }
  // A nodal capture length scale (capture_length_scale: edge_rms): the capture tolerance becomes a fraction of the edge
  // RMS at the nodes (compute_nodal_edge_rms), interpolated at each decision's location, in whichever order it and the
  // tolerance are set.  Registers the nodal field of the sizes, which exists only then; call before the meta data is
  // committed.
  void set_nodal_capture_length_scale();
  bool has_nodal_capture_length_scale() const { return myNodalCaptureLengthField.valid(); }
  // The nodal field of the capture length scale; invalid unless it is nodal.
  FieldRef get_nodal_capture_length_field() const { return myNodalCaptureLengthField; }

  // Whether geometry closer together than the capture tolerance is merged instead of resolved by elements
  // (merge_thin_features): a gap or layer between surfaces thinner than the tolerance closes, keeping the side of
  // higher priority, rather than becoming slivers.  It needs a capture length scale, so that the tolerance is the same
  // length everywhere.
  void set_merge_thin_features(const bool doMergeThinFeatures)
  {
    myDoMergeThinFeatures = doMergeThinFeatures;
    myGivenMergeThinFeatures = doMergeThinFeatures;
  }
  bool does_merge_thin_features() const { return myDoMergeThinFeatures; }
  // Where the multiple crossings of a surface whose sharp features are not cut go (MultipleCrossingEndTolerance,
  // multiple_crossing_end_tolerance): within a third of the edge to an end (THIRD_OF_EDGE, unless set), within the
  // capture tolerance (CAPTURE_TOLERANCE), or always to the nearer end (NEAREST_END).
  void set_multiple_crossing_end_tolerance(const MultipleCrossingEndTolerance endTolerance)
  {
    myMultipleCrossingEndTolerance = endTolerance;
    myIsMultipleCrossingEndToleranceGiven = true;
  }
  MultipleCrossingEndTolerance get_multiple_crossing_end_tolerance() const { return myMultipleCrossingEndTolerance; }
  bool is_multiple_crossing_end_tolerance_capture_tolerance() const
  {
    return myMultipleCrossingEndTolerance == MultipleCrossingEndTolerance::CAPTURE_TOLERANCE;
  }
  // unresolved_feature_handling: records the choice and sets the dials it stands for (UnresolvedFeatureHandling),
  // given instead of them.  The choice is none unless applied, the dials then as set.
  void apply_unresolved_feature_handling(const UnresolvedFeatureHandling handling);
  std::optional<UnresolvedFeatureHandling> get_unresolved_feature_handling() const { return myUnresolvedFeatureHandling; }
  // Whether snapping also snaps nodes to the multiple crossings that cutting would cut inside the edges
  // (snap_to_multiple_crossings), when nodes snap to the interface and the multiple-crossing end tolerance is the
  // capture tolerance.  Unless set, it does not.  (With the end tolerance of a third of the edge, a node snapped to one
  // wall of a thin layer would take the other wall's crossing beside it as at the node, collapsing the layer.)
  void set_snap_to_multiple_crossings(const bool flag)
  {
    myDoSnapToMultipleCrossings = flag;
    myGivenSnapToMultipleCrossings = flag;
  }
  bool does_snap_to_multiple_crossings() const
  {
    return myDoSnapToMultipleCrossings && is_multiple_crossing_end_tolerance_capture_tolerance() &&
        SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE == my_cdfem_edge_degeneracy_handling;
  }
  // The rules between the options above, as messages for the ones the settings break (none if they are consistent):
  // unresolved_feature_handling is given instead of the multiple-crossing dials it sets, and max_capture not with
  // merge_thin_features off; merging needs a capture length scale; snap_to_multiple_crossings, set on, needs snapping
  // and the capture tolerance as the end tolerance.  Check once every option is set.
  std::vector<std::string> check_options() const;
  double get_cdfem_dof_edge_tol() const { return my_cdfem_dof_edge_tol; }
  void set_cdfem_dof_edge_tol( const double tol ) { my_cdfem_dof_edge_tol = tol; }
  double get_max_edge_snap() const { return myMaxEdgeSnap; }
  void set_max_edge_snap( const double snap ) { myMaxEdgeSnap = snap; }
  bool use_internal_face_stabilization() const { return my_internal_face_stabilization_multiplier > 0.0; }
  double get_internal_face_stabilization_multiplier() const { return my_internal_face_stabilization_multiplier; }
  void set_internal_face_stabilization_multiplier( const double mult ) { my_internal_face_stabilization_multiplier = mult; }
  bool get_use_hierarchical_dofs() const { return my_flag_use_hierarchical_dofs; }
  void set_use_hierarchical_dofs(bool flag) { my_flag_use_hierarchical_dofs = flag; }
  bool get_constrain_CDFEM_to_XFEM_space() const { return my_flag_constrain_CDFEM_to_XFEM_space; }
  void set_constrain_CDFEM_to_XFEM_space(bool flag) { my_flag_constrain_CDFEM_to_XFEM_space = flag; }
  void set_resnap_method(Resnap_Method resnapMethod) { myResnapMethod = resnapMethod; }
  Resnap_Method get_resnap_method() const { return myResnapMethod; }
  void set_perform_volume_correction_after_levelset_solve(bool flag) { myFlagPerformVolumeCorrectionAfterLsSolve = flag; }
  bool get_perform_volume_correction_after_levelset_solve() const { return myFlagPerformVolumeCorrectionAfterLsSolve; }

  void set_constant_length_scale_for_interface_CFL(double lengthScale) { myConstantLengthScaleForInterfaceCFL = lengthScale; }
  double get_constant_length_scale_for_interface_CFL() const { return myConstantLengthScaleForInterfaceCFL; }
  void set_length_scale_type_for_interface_CFL(Interface_CFL_Length_Scale lengthScaleType) { myLengthScaleTypeForInterfaceCFL = lengthScaleType; }
  Interface_CFL_Length_Scale get_length_scale_type_for_interface_CFL() const { return myLengthScaleTypeForInterfaceCFL; }
  bool get_use_velocity_to_evaluate_interface_CFL() const { return myFlagUseVelocityToEvaluateInterfaceCFL; }
  void set_use_velocity_to_evaluate_interface_CFL(bool flag) { myFlagUseVelocityToEvaluateInterfaceCFL = flag; }

  void force_ale_prolongation_for_field(const std::string & field_name);

  void add_user_prolongation_field(const std::vector<std::string> & fields)
  {
    my_user_prolongation_field_names.insert(fields.begin(), fields.end());
  }
  
  const std::set<std::string> & get_user_prolongation_field() const
  {
    return my_user_prolongation_field_names;
  }


private:
  void set_snap_fields();
  void update_capture_tolerance(const CaptureTolerance & tolerance);

private:
  stk::mesh::MetaData & my_meta;
  AuxMetaData & my_aux_meta;

  FieldRef my_coords_field;
  FieldRef my_cdfem_displacements_field;
  FieldRef myCDFEMSnapDisplacementsField;
  Prolongation_Model my_prolongation_model;
  Simplex_Generation_Method my_simplex_generation_method;
  std::vector<std::string> my_force_ale_prolongation_fields;
  FieldSet my_ale_prolongation_fields;
  FieldSet my_interpolation_fields;
  FieldSet my_edge_interpolation_fields;
  FieldSet my_zeroed_fields;
  FieldSet my_element_fields;
  FieldSet mySnapFields;
  FieldSet myDoNotSnapFields;
  std::map<std::string, std::string> my_initial_prolongation_field_name_map;
  std::map<FieldRef, FieldRef> my_initial_prolongation_field_map;
  static Edge_Interpolation_Model the_edge_interpolation_model;
  stk::mesh::Part * my_parent_part;
  stk::mesh::Part * my_child_part;
  stk::mesh::Part * my_internal_side_part;
  stk::mesh::Part * myChildNodePart;
  FieldRef myParentNodeIdsField;
  FieldRef myParentNodeWtsField;
  bool my_fully_coupled_cdfem;
  int my_num_initial_decomposition_cycles;
  bool myGlobalIDsAreParallelConsistent;
  int my_post_cdfem_refinement_levels;
  std::vector<std::string> my_post_cdfem_refinement_blocks;
  Edge_Degeneracy_Handling my_cdfem_edge_degeneracy_handling;
  CaptureTolerance mySetCaptureTolerance{CaptureTolerance::relative(1.e-3)};
  std::optional<double> myCaptureLengthScale;
  FieldRef myNodalCaptureLengthField;
  bool myDoMergeThinFeatures{false};
  MultipleCrossingEndTolerance myMultipleCrossingEndTolerance{MultipleCrossingEndTolerance::THIRD_OF_EDGE};
  bool myDoSnapToMultipleCrossings{false};
  std::optional<UnresolvedFeatureHandling> myUnresolvedFeatureHandling;
  // The dials as set (not by apply_unresolved_feature_handling), for check_options.
  bool myIsMultipleCrossingEndToleranceGiven{false};
  std::optional<bool> myGivenSnapToMultipleCrossings;
  std::optional<bool> myGivenMergeThinFeatures;
  CaptureTolerance myCaptureTolerance{mySetCaptureTolerance};
  bool myIsCaptureToleranceGiven{false};
  double my_cdfem_dof_edge_tol;
  double myMaxEdgeSnap{1.0};
  double my_internal_face_stabilization_multiplier;
  double mySnappingSharpFeatureAngleInDegrees;
  Interface_CFL_Length_Scale myLengthScaleTypeForInterfaceCFL;
  double myConstantLengthScaleForInterfaceCFL;
  bool my_flag_use_hierarchical_dofs;
  bool my_flag_constrain_CDFEM_to_XFEM_space;
  bool my_flag_use_nonconformal_element_size;
  bool myFlagUseFacetsInsteadOfLsFields{false};
  std::optional<bool> myCutSharpFeaturesBeforeSurfaces;
  bool myCaptureSharpFeaturesOnlyDuringSnapping = false;
  bool myFlagUseVelocityToEvaluateInterfaceCFL;
  Resnap_Method myResnapMethod{RESNAP_AFTER_USING_ALE_TO_UNSNAP};
  Snap_Selection mySnapSelection{Snap_Selection::QUALITY};
  bool myFlagPerformVolumeCorrectionAfterLsSolve{false};
  bool myFlagIsTransient{false};
  mutable stk::diag::Timer my_timer_cdfem;
  std::set<std::string> my_user_prolongation_field_names;
};

} // namespace krino

#endif // KRINO_KRINO_SUPPORT_AKRI_CDFEM_SUPPORT_HPP_
