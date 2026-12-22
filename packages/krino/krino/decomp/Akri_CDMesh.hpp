// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_CDMesh_h
#define Akri_CDMesh_h

#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Field.hpp>
#include <stk_mesh/base/HashEntityAndEntityKey.hpp>
#include <Akri_DomainInfo.hpp>
#include <Akri_EntityIdPool.hpp>

#include <optional>
#include <vector>
#include <map>
#include <memory>

#include <Akri_PhaseTag.hpp>
#include <Akri_PhaseTagRegistry.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_InterfaceID.hpp>
#include <Akri_NodeToCapturedDomains.hpp>
#include <Akri_SearchTree.hpp>
#include <Akri_ProlongationData.hpp>

namespace krino {

class SubElement;
class ElementObj;
class Mesh_Element;
class IntersectionPoint;
class SubElementNode;
class SubElementMeshNode;
class ProlongationNodeData;
class ProlongationPointData;
class ProlongationElementData;
class ProlongationFacet;
class InterpolationEdge;
class LevelSet;
class Phase_Support;
class RefinementSupport;
class AuxMetaData;
struct SideDescription;
class InterfaceGeometry;

typedef std::vector< const SubElementNode * > NodeVec;
typedef std::set< const SubElementNode * > NodeSet;
typedef std::vector< const ProlongationFacet * > ProlongFacetVec;
typedef std::unordered_map<stk::mesh::EntityId, ProlongationNodeData *> EntityProlongationNodeMap;
typedef std::unordered_map<stk::mesh::EntityId, ProlongationElementData *> EntityProlongationElementMap;
typedef std::map<std::vector<unsigned>,std::unique_ptr<SearchTree<const ProlongationFacet*>>> PhaseProlongTreeMap;

enum CDMeshStatus
{
  MESH_MODIFIED = 1,
  COORDINATES_MAY_BE_MODIFIED = 2
};

struct MultipleCrossingSettings;
class CDMesh {
public:

  CDMesh(stk::mesh::BulkData & mesh);

  virtual ~CDMesh();

  static CDMesh & get_decomposed_mesh(stk::mesh::BulkData & mesh);
  static const CDMesh & get_decomposed_mesh(const stk::mesh::BulkData & mesh);
  static bool has_decomposed_mesh(const stk::mesh::BulkData & mesh);
  static CDMesh & create_decomposed_mesh(stk::mesh::BulkData & mesh);
  static void clear_decomposed_mesh(stk::mesh::BulkData & mesh);

  static bool decomposition_needs_update(const stk::mesh::BulkData & mesh, const InterfaceGeometry & interfaceGeometry);
  static void handle_possible_failed_time_step( stk::mesh::BulkData & mesh, const int step_count );
  static int decompose_mesh( stk::mesh::BulkData & mesh,
      const InterfaceGeometry & interfaceGeometry,
      const int step_count = 0,
      const std::vector<std::pair<stk::mesh::Entity, stk::mesh::Entity>> & periodic_node_pairs = {} );
  static void reset_mesh_to_original_undecomposed_state(stk::mesh::BulkData & mesh);
  static void nonconformal_adaptivity(stk::mesh::BulkData & mesh, const FieldRef coordsField, const InterfaceGeometry & interfaceGeometry);
  static void rebuild_from_restart_mesh(stk::mesh::BulkData & mesh);
  static void prepare_for_resnapping(const stk::mesh::BulkData & mesh, const InterfaceGeometry & interfaceGeometry);
  void rebuild_after_rebalance_or_failed_step();

  int decompose_mesh(const InterfaceGeometry & interfaceGeometry, const int stashStepCount);

  void snap_and_update_fields_and_captured_domains(const InterfaceGeometry & interfaceGeometry,
    NodeToCapturedDomainsMap & nodesToCapturedDomains) const;

  void communicate_prolongation_facet_fields() const;
  ProlongationQuery find_prolongation_node(const SubElementNode & node) const;
  const SubElementNode * find_new_node_with_common_ancestry_as_existing_node_with_given_id(const stk::mesh::EntityId nodeId) const;
  const SubElementNode * find_new_node_with_common_ancestry_as_existing_child_node(const stk::mesh::Entity node) const;

  PhaseTag determine_entity_phase(stk::mesh::Entity obj) const;

  std::vector<stk::mesh::Entity> get_nonconformal_elements() const;
  void generate_nonconformal_elements();

  bool triangulate(const InterfaceGeometry & interfaceGeometry); //return value indicates if any changes were made
  void decompose(const InterfaceGeometry & interfaceGeometry);
  void cut_sharp_features(const MultipleCrossingSettings & settings);
  // With merge_thin_features, each node beside the geometry of two domains that don't meet, within the capture tolerance
  // (domains_capturing_node_beside_thin_geometry), is also put on them and on the nearby one of highest priority, before
  // any cut and before each interface's node signs: a node beside a gap or wall that closes is on the geometry that
  // represents it, even where the other is nearer, and on both surfaces beside it, as at mating surfaces.
  void capture_nodes_beside_thin_geometry(const InterfaceGeometry & interfaceGeometry);
  // Collective.  Cut the elements cut by rank (Mesh_Element::is_cut_by_rank) at their sharp-feature
  // points of this codimension (the spatial dimension: corners; 2 in 3D: sharp-edge crossings),
  // each reduced by the edge tolerance onto the entity it is near
  // (share_and_insert_intersection_points).  Whether any processor made a new node.
  // With merge_thin_features and the geometry to query (thinFeatureGeometry), the points found are merged with the
  // geometry near them first (Mesh_Element::merge_thin_feature_points).
  bool cut_sharp_feature_points(const int codimension, const MultipleCrossingSettings & settings);
  // Collective.  Cut the elements cut by rank (Mesh_Element::is_cut_by_rank) at the crossings of
  // their leaf edges that the signs at the ends do not show
  // (Mesh_Element::get_multiple_edge_crossing_points), in rounds, sharing them as the sharp-feature
  // points (share_and_insert_intersection_points), until no element has any.
  // With the geometry to query, a crossing at an end already on its geometry is that end; with merge_thin_features too,
  // each round's points are merged with the geometry near them first (Mesh_Element::merge_thin_feature_points), and
  // the rounds end when none is left.
  void cut_multiple_edge_crossings_in_rounds(const MultipleCrossingSettings & settings);
  // The multiple edge crossings of the elements' leaves: by rank (cut_multiple_edge_crossings_in_rounds)
  // for tets and tris, element by element for the others.
  void cut_multiple_edge_crossings_of_elements(const MultipleCrossingSettings & settings);
  // Collective.  Give each intersection point found here (in the stencil of the entity it is on:
  // a node, an edge, a face, or the inside of an element) to every element cut by rank
  // (Mesh_Element::is_cut_by_rank: tets, and tris in 2D) that has that entity, here or on another
  // processor, and insert each element's points in canonical order.  So every element with a face
  // or edge has all the points on it, and inserts them in the same order: elements sharing it split
  // it alike, and leave no hanging nodes.  An element's point is a repeat of one before it on the
  // same entity whose domains contain its own, at the same place within repeatTolerance; repeats
  // are not inserted.
  void share_and_insert_intersection_points(
      const std::vector<IntersectionPoint> & foundPoints, const CaptureTolerance & repeatTolerance);
  void snap_nearby_intersections_to_nodes(const InterfaceGeometry & interfaceGeometry, NodeToCapturedDomainsMap & domainsAtNodes);
  void set_phase_of_uncut_elements(const InterfaceGeometry & interfaceGeometry);

  int spatial_dim() const { return my_spatial_dim; }
  // Counts a leaf edge cut where an interface's plane crosses it but another phase is smallest
  // there.
  void count_fake_crossing_cut() { ++myNumFakeCrossingsCut; }
  // The number of such cuts in the last decomposition, on all processors (an edge shared by
  // processors is counted on each).
  size_t num_fake_crossings_cut() const { return myGlobalNumFakeCrossingsCut; }
  // The most rounds of cutting multiple edge crossings in one call during the last decomposition (the rounds that
  // found crossings), the same on every processor; the cap if they did not end.  For studying how the cutting ends.
  int num_multiple_crossing_rounds() const { return myNumMultipleCrossingRounds; }

  const Phase_Support & get_phase_support() const { return my_phase_support; }
  const CDFEM_Support & get_cdfem_support() const { return my_cdfem_support; }
  CDFEM_Support & get_cdfem_support() { return my_cdfem_support; }
  bool need_nodes_for_prolongation() const { return INTERPOLATION != get_prolongation_model() && was_mesh_previously_decomposed(); }
  bool need_facets_for_prolongation() const { return ALE_CLOSEST_POINT == get_prolongation_model() && was_mesh_previously_decomposed(); }
  bool need_elements_for_prolongation() const;
  Prolongation_Model get_prolongation_model() const { return my_cdfem_support.get_prolongation_model(); }
  Edge_Interpolation_Model get_edge_interpolation_model() const { return my_cdfem_support.get_edge_interpolation_model(); }
  const std::vector<InterfaceID> & all_interface_ids(const std::vector<Surface_Identifier> & surfaceIdentifiers) const;
  std::vector<InterfaceID> active_interface_ids(const std::vector<Surface_Identifier> & surfaceIdentifiers) const;
  // This should really only be used for unit test purposes.
  void add_interface_id(const InterfaceID id) { crossing_keys.push_back(id); }

  const FieldRef get_coords_field() const { return my_cdfem_support.get_coords_field(); }
  const FieldRef get_cdfem_displacements_field() const { return my_cdfem_support.get_cdfem_displacements_field(); }
  const FieldSet & get_ale_prolongation_fields() const { return my_cdfem_support.get_ale_prolongation_fields(); }
  const FieldSet & get_interpolation_fields() const { return my_cdfem_support.get_interpolation_fields(); }
  const FieldSet & get_edge_interpolation_fields() const { return my_cdfem_support.get_edge_interpolation_fields(); }
  const FieldSet & get_zeroed_fields() const { return my_cdfem_support.get_zeroed_fields(); }
  const FieldSet & get_element_fields() const { return my_cdfem_support.get_element_fields(); }
  const CaptureTolerance & get_capture_tolerance() const { return my_cdfem_support.get_capture_tolerance(); }
  // With merge_thin_features, the geometry the decomposition queries for thin features while it decomposes, else
  // nullptr.
  // The DomainInfo of the interface geometry being decomposed with, as given to the steps that take it
  // (triangulate, set_phase_of_uncut_elements, decompose, cut_sharp_features, decompose_mesh, snapping).
  const DomainInfo & get_domain_info() const;

  stk::mesh::Part & get_parent_part() const { return my_cdfem_support.get_parent_part(); }
  stk::mesh::Part & get_child_part() const { return my_cdfem_support.get_child_part(); }
  stk::mesh::Part & get_internal_side_part() const { return my_cdfem_support.get_internal_side_part(); }
  stk::mesh::Part & get_active_part() const;
  stk::mesh::Part & get_locally_owned_part() const;
  stk::mesh::Part & get_globally_shared_part() const;
  stk::mesh::Part & get_block_boundary_part() const;

  // methods for finding or creating subelement nodes
  const SubElementNode * create_mesh_node( const Mesh_Element * owner,
      const int lnn,
      stk::mesh::Entity nodeEntity );
  const SubElementNode * create_steiner_node( const Mesh_Element * owner,
    const NodeVec & parents,
    const std::vector<double> & weights );
  const SubElementNode * create_child_internal_or_face_node( const Mesh_Element * owner,
    const NodeVec & parents,
    const std::vector<double> & weights );
  const SubElementNode * create_edge_node( const Mesh_Element * owner,
    const SubElementNode * parent1,  const SubElementNode * parent2,
    const double position);
  const SubElementNode * create_midside_node( const Mesh_Element * owner,
    const SubElementNode * parent1,  const SubElementNode * parent2, stk::mesh::Entity entity = stk::mesh::Entity());
  void create_node_obj( const SubElementNode * node, NodeVec & parents );

  void determine_node_signs(const InterfaceID & interface, const MultipleCrossingSettings & settings);
  void decompose_edges(const InterfaceID & interface);
  void determine_node_scores(const InterfaceID & interface);

  const AuxMetaData& aux_meta() const { return my_aux_meta; }
  AuxMetaData& aux_meta() { return my_aux_meta; }
  const stk::mesh::MetaData& stk_meta() const { return my_meta; }
  stk::mesh::MetaData& stk_meta() { return my_meta; }
  const stk::mesh::BulkData& stk_bulk() const { return my_meta.mesh_bulk_data(); }
  stk::mesh::BulkData& stk_bulk() { return my_meta.mesh_bulk_data(); }

  void add_periodic_node_pair(stk::mesh::Entity node1, stk::mesh::Entity node2);

  // just search for existing mesh node and return NULL if not found
  const SubElementMeshNode * get_mesh_node( stk::mesh::EntityId node_id ) const;
  // just search for existing mesh node and return NULL if not found, starting with subelement node (possibly from another mesh)
  const SubElementMeshNode * get_mesh_node(const SubElementNode * new_node) const;

  bool check_element_side_parts() const;

  const SubElement * find_child_element(stk::mesh::Entity elem_mesh_obj) const;
  static const Mesh_Element * find_mesh_element(stk::mesh::EntityId elemId, const std::vector<std::unique_ptr<Mesh_Element> > & searchElements);
  const Mesh_Element * find_mesh_element(stk::mesh::EntityId elemId) const { return find_mesh_element(elemId, elements); }
  Mesh_Element * find_mesh_element(stk::mesh::EntityId elemId) { return const_cast<Mesh_Element*>(find_mesh_element(elemId, elements)); } // Scott Meyers says this is the right way
  bool get_parent_child_coord_transformation(stk::mesh::Entity elem_mesh_obj, double * dParentdChild) const;
  void get_parent_nodes_and_weights(stk::mesh::Entity child, stk::mesh::Entity & parent0, stk::mesh::Entity & parent1, double & position) const;
  stk::mesh::Entity get_parent_element(stk::mesh::Entity elem_mesh_obj) const;

  double compute_cdfem_cfl(const Interface_CFL_Length_Scale lengthScaleType, const std::function<stk::math::Vector3d(stk::mesh::Entity)> & get_side_displacement) const;
  double compute_cdfem_displacement_cfl() const;
  double compute_non_rebased_cdfem_displacement_cfl() const;
  double compute_interface_velocity_cfl(const FieldRef velocityField, const double dt) const;

  int stash_step_count() const { return my_stash_step_count; }
  bool was_mesh_previously_decomposed() const { return my_stash_step_count >= 0; }
  const ProlongationNodeData * fetch_prolong_node(stk::mesh::EntityId node_id) const { EntityProlongationNodeMap::const_iterator it = my_prolong_node_map.find(node_id); return ( (it == my_prolong_node_map.end()) ? NULL : (it->second) ); }
  const ProlongationElementData * fetch_prolong_element(stk::mesh::EntityId elem_id) const { EntityProlongationElementMap::const_iterator it = my_prolong_element_map.find(elem_id); return ( (it == my_prolong_element_map.end()) ? NULL : (it->second) ); }
  const PartAndFieldCollections & get_prolong_part_and_field_collections() const { return myProlongPartAndFieldCollections; }

  void debug_output() const;
  // For debugging: writes a Cubit journal of the listed elements that this processor owns, with their
  // leaves and the surfaces near them (Mesh_Element::add_to_journal,
  // InterfaceGeometry::add_surfaces_to_journal), to <fileBaseName>.<rank>.jou.  Processors that own
  // none of them write nothing.  Block ids start at 1000*rank+1, so the files can be played together.
  void write_elements_journal(const std::string & fileBaseName,
      const std::vector<stk::mesh::EntityId> & elementIds,
      const InterfaceGeometry & interfaceGeometry,
      const double sliverMeanRatio = 0.) const;
  void print_conformal_volumes_and_surface_areas() const;
  std::vector<std::unique_ptr<Mesh_Element>> & get_elements() { return elements; }
  const std::vector<std::unique_ptr<Mesh_Element>> & get_elements() const { return elements; }
  // The shared copy of phase, for elements and subelements to refer to.
  const PhaseTag & get_registered_phase(const PhaseTag & phase) const { return myPhaseTagRegistry.get(phase); }

  // FIXME: Make these private.
  SubElementNode * add_managed_node(std::unique_ptr<SubElementNode> node);
  // expose vector of nodes
  std::vector<std::unique_ptr<SubElementNode> > nodes;
  // expose vector of elements
  std::vector<std::unique_ptr<Mesh_Element> > elements;
  // expose vector of sorted child elements
  std::vector<const ElementObj *> child_elements;

public: // for unit testing
  void update_adaptivity_parent_entities();
  void clear();

private:
  //: Default constructor not allowed
  CDMesh();

  template <class MESH_FIXTURE, class LS_FIELD_POLICY, unsigned NUM_LS>
  friend class CompleteDecompositionFixture;

  template <class MESH_FIXTURE>
  friend class AnalyticDecompositionFixture;

  template <class MESH_FIXTURE, class LS_FIELD_POLICY, unsigned NUM_LS>
  friend class DecompositionFixture;

  void build_parallel_hanging_edge_nodes();
  void handle_hanging_children(const InterfaceID & interface);
  void parallel_sync_nodes_on_interface();

  void sync_node_signs_on_constrained_nodes();
  void parallel_sync_node_signs_on_shared_nodes();
  void sync_node_scores_on_constrained_nodes();
  void parallel_sync_node_scores_on_shared_nodes();

  bool decomposition_has_changed(const InterfaceGeometry & interfaceGeometry) const;
  bool elem_io_part_changed(const ElementObj & elem) const;
  void determine_element_side_parts(const stk::mesh::Entity side, stk::mesh::PartVector & add_parts, stk::mesh::PartVector & remove_parts) const;
  void stash_field_data(const int step_count) const;
  void stash_nodal_field_data() const;
  void stash_elemental_field_data() const;
  std::vector<std::vector<stk::mesh::Entity>> get_subelements_for_CDFEM_parents(const std::vector<stk::mesh::Entity> & sortedCdfemParentElems) const;

  void clear_prolongation_trees() const;
  void build_prolongation_trees() const;

  void clear_prolongation_data() const;

  Mesh_Element * create_mesh_element(stk::mesh::Entity mesh_obj);
  SubElementMeshNode * add_managed_mesh_node( std::unique_ptr<SubElementMeshNode> node );

  void store_child_node_parent_ids_and_weights_fields() const;
  void set_nodal_capture_lengths_at_child_nodes() const;
  void cleanup_small_clusters();
  bool modify_mesh();
  void handle_single_coincident_subelement(const Mesh_Element & elem, const SubElement * subelem, std::vector<SideDescription> & side_requests);
  void create_subelement_mesh_entities(const Mesh_Element & elem,
    const std::vector<const SubElement *> conformal_subelems);
  void attach_existing_and_identify_missing_subelement_sides(const Mesh_Element & elem,
    const std::vector<const SubElement *> conformal_subelems,
    std::vector<SideDescription> & side_requests);
  void update_uncut_element(const Mesh_Element & elem);

  std::vector<stk::mesh::Entity> get_owned_unused_old_child_elements_and_clear_child_elements();
  void set_entities_for_child_nodes_with_common_ancestry_as_existing_child_nodes();
  bool set_entities_for_existing_child_elements();
  void create_new_mesh_entities();
  void create_node_entities();
  void create_element_and_side_entities(std::vector<SideDescription> & side_requests);

  void determine_processor_prolongation_bounding_box(const bool guessAndCheckProcPadding, const double maxCFLGuess, BoundingBox & procBbox) const;
  void prolongation();
  void rebase_cdfem_displacements();
  double get_maximum_cdfem_displacement() const;

  void add_possible_interface_sides(std::vector<SideDescription> & sideRequests) const;
  bool check_element_side_parts(const stk::mesh::Entity elem, const unsigned sideId) const;
  void update_element_side_parts();

  void generate_sorted_child_elements();
  void cache_node_ids();

  stk::mesh::Part & get_child_edge_node_part() const { return my_cdfem_support.get_child_node_part(); }
  FieldRef get_parent_node_ids_field() const { return my_cdfem_support.get_parent_node_ids_field(); }
  FieldRef get_parent_node_weights_field() const { return my_cdfem_support.get_parent_node_weights_field(); }

  void rebuild_child_part();
  void rebuild_parent_and_active_parts_using_nonconformal_and_child_parts();
  void restore_subelements();
  const SubElementNode * build_subelement_child_node(const stk::mesh::Entity node, const Mesh_Element & ownerMeshElem, std::map<stk::mesh::EntityId, const SubElementNode*> & idToSubElementNode);
  const SubElementNode * find_or_build_subelement_node_with_id(const stk::mesh::EntityId nodeId, const Mesh_Element & ownerMeshElem, std::map<stk::mesh::EntityId, const SubElementNode*> & idToSubElementNode);
  const SubElementNode * find_or_build_subelement_node(const stk::mesh::Entity node, const Mesh_Element & ownerMeshElem, std::map<stk::mesh::EntityId, const SubElementNode*> & idToSubElementNode);
  void find_or_build_midside_nodes(const stk::topology & elemTopo, const Mesh_Element & ownerMeshElem, const stk::mesh::Entity * elemNodes, const NodeVec & subelemNodes);

  stk::mesh::MetaData& my_meta;
  AuxMetaData& my_aux_meta;
  EntityIdPool my_entity_id_pool;

  const int my_spatial_dim;
  std::shared_ptr<const DomainInfo> myDomainInfo;
  void set_domain_info(const InterfaceGeometry & interfaceGeometry);
  size_t myNumFakeCrossingsCut = 0;
  size_t myGlobalNumFakeCrossingsCut = 0;
  int myNumMultipleCrossingRounds = 0;
  CDFEM_Support & my_cdfem_support;
  Phase_Support & my_phase_support;
  RefinementSupport & myRefinementSupport;
  typedef std::unordered_map<stk::mesh::EntityId, const SubElementMeshNode*> NodeMap;
  NodeMap mesh_node_map;

  std::unordered_map<stk::mesh::EntityId, std::vector<stk::mesh::EntityId> > my_periodic_node_id_map;

  mutable int my_stash_step_count;
  mutable PhaseProlongTreeMap my_phase_prolong_tree_map;

  mutable bool my_missing_remote_prolong_facets;
  mutable PartAndFieldCollections myProlongPartAndFieldCollections;
  mutable EntityProlongationNodeMap my_prolong_node_map;
  mutable EntityProlongationElementMap my_prolong_element_map;
  mutable ProlongFacetVec my_prolong_facets;

  mutable std::vector<InterfaceID> crossing_keys;
  mutable PhaseTagRegistry myPhaseTagRegistry;

  mutable stk::diag::Timer my_timer_decompose;
  mutable stk::diag::Timer my_timer_decomposition_has_changed;
  mutable stk::diag::Timer my_timer_snap;
  mutable stk::diag::Timer my_timer_stash_field_data;
  mutable stk::diag::Timer my_timer_modify_mesh;
  mutable stk::diag::Timer my_timer_prolongation;
  mutable stk::diag::Timer my_timer_compute_CFL;
  stk::mesh::PartVector my_attribute_parts;

  mutable std::map<std::pair<const SubElementNode*,const SubElementNode*>,const SubElementNode*> my_midside_node_map;
};

} // namespace krino

#endif // Akri_CDMesh_h
