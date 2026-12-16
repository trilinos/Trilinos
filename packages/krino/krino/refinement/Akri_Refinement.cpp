#include <iostream>
#include <map>
#include <numeric>

#include <Akri_DiagWriter.hpp>
#include <Akri_Edge.hpp>
#include <Akri_EntityIdPool.hpp>
#include <Akri_HexRefiner.hpp>
#include <Akri_MOAB_TetRefiner.hpp>
#include <Akri_MeshConnectivity.hpp>
#include <Akri_MeshDebug.hpp>
#include <Akri_MeshModification.hpp>
#include <Akri_MeshOwnership.hpp>
#include <Akri_MeshParts.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_TopologyData.hpp>
#include <Akri_NodeRefiner.hpp>
#include <Akri_ParallelErrorMessage.hpp>
#include <Akri_QuadRefiner.hpp>
#include <Akri_QualityMetric.hpp>
#include <Akri_Refinement.hpp>
#include <Akri_RefinerUtils.hpp>
#include <Akri_TransitionElementEdgeMarker.hpp>
#include <Akri_TriRefiner.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/DestroyElements.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Relation.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <Akri_FieldRef.hpp>
#include <stk_util/parallel/CommSparse.hpp>

namespace krino {

void Refinement::declare_refinement_parts()
{
  myParentPart = &myMeta.declare_part("Refinement_Parent", stk::topology::ELEMENT_RANK, true);
  myChildPart = &myMeta.declare_part("Refinement_Child", stk::topology::ELEMENT_RANK, true);
  myRefinedEdgeNodePart = &myMeta.declare_part_with_topology("Refinement_Edge_Node", stk::topology::NODE);
  myRefinedQuadFaceNodePart  = &myMeta.declare_part_with_topology("Refinement_QuadFace_Node", stk::topology::NODE);
}

void Refinement::declare_refinement_fields()
{
  myChildElementIds2Field = &myMeta.declare_field<uint64_t>(stk::topology::ELEMENT_RANK, "REFINEMENT_CHILD_ELEMENT_IDS_2");
  myChildElementIds4Field = &myMeta.declare_field<uint64_t>(stk::topology::ELEMENT_RANK, "REFINEMENT_CHILD_ELEMENT_IDS_4");
  myChildElementIds8Field = &myMeta.declare_field<uint64_t>(stk::topology::ELEMENT_RANK, "REFINEMENT_CHILD_ELEMENT_IDS_8");
  const std::vector<stk::topology> supportedTopologies{ stk::topology::BEAM_2,
    stk::topology::TRIANGLE_3_2D, stk::topology::TRIANGLE_6_2D, stk::topology::QUADRILATERAL_4_2D,
    stk::topology::SHELL_TRIANGLE_3_ALL_FACE_SIDES,
    stk::topology::TETRAHEDRON_4, stk::topology::TETRAHEDRON_10, stk::topology::HEXAHEDRON_8 };
  for (auto topo : supportedTopologies)
  {
    if (myMeta.has_topology_root_part(topo))
    {
      const unsigned numChild = get_num_children_when_fully_refined(topo);
      stk::mesh::put_field_on_mesh(get_child_element_ids_field(numChild), parent_part() & myMeta.get_topology_root_part(topo), numChild, nullptr);
    }
  }

  myRefinementLevelField = &myMeta.declare_field<int>(stk::topology::ELEMENT_RANK, "REFINEMENT_LEVEL");
  stk::mesh::put_field_on_mesh(*myRefinementLevelField, myMeta.universal_part(), 1, nullptr); // needed everywhere for restart, otherwise could be child_part

  myParentElementIdField = &myMeta.declare_field<uint64_t>(stk::topology::ELEMENT_RANK, "REFINEMENT_PARENT_ELEMENT_ID");
  stk::mesh::put_field_on_mesh(*myParentElementIdField, myMeta.universal_part(), 1, &stk::mesh::InvalidEntityId); // needed everywhere for restart, otherwise could be child_part

  myRefinedEdgeNodeParentIdsField = &myMeta.declare_field<uint64_t>(stk::topology::NODE_RANK, "REFINEMENT_REFINED_EDGE_NODE_PARENTS_IDS");
  stk::mesh::put_field_on_mesh(*myRefinedEdgeNodeParentIdsField, refined_edge_node_part(), 2, nullptr);

  myRefinedQuadFaceNodeParentIdsField = &myMeta.declare_field<uint64_t>(stk::topology::NODE_RANK, "REFINEMENT_REFINED_QUAD_FACE_NODE_PARENTS_IDS");
  stk::mesh::put_field_on_mesh(*myRefinedQuadFaceNodeParentIdsField, refined_quad_face_node_part(), 4, nullptr);

  myOriginatingProcForParentElementField = &myMeta.declare_field<int>(stk::topology::ELEMENT_RANK, "ORIGINATING_PROC_FOR_PARENT_ELEMENT");
  stk::mesh::put_field_on_mesh(*myOriginatingProcForParentElementField, myMeta.universal_part(), 1, nullptr); // needed everywhere for restart, otherwise could be parent_part
}

Refinement::Refinement(stk::mesh::MetaData & meta,
    stk::mesh::Part * activePart,
    const bool force64Bit,
    const bool assert32Bit,
    stk::diag::Timer & parentTimer)
    : myMeta(meta),
      myForce64Bit(force64Bit),
      myAssert32Bit(assert32Bit),
      myNodeRefiner(force64Bit, assert32Bit),
      myEntityIdPool(meta),
      myActivePart(activePart),
      refineTimer(parentTimer),
      unrefineTimer(parentTimer),
      myFixPartsandOwnersTimer("Fix Parts and Owners", parentTimer)
{
  myCoordsField = static_cast<const stk::mesh::Field<double>*>(myMeta.coordinate_field());
  declare_refinement_parts();
  declare_refinement_fields();
}

Refinement::Refinement(
    stk::mesh::MetaData & meta, stk::mesh::Part * activePart, stk::diag::Timer & parentTimer)
    : Refinement(meta, activePart, false, false, parentTimer)
{
}

Refinement::Refinement(stk::mesh::MetaData & meta, stk::diag::Timer & parentTimer)
  : Refinement(meta, nullptr, false, false, parentTimer)
{
}

bool Refinement::is_parent(const stk::mesh::Bucket & bucket) const
{
  return bucket.member(parent_part());
}

bool Refinement::is_parent(const stk::mesh::Entity elem) const
{
  return myMeta.mesh_bulk_data().bucket(elem).member(parent_part());
}

bool Refinement::is_child(const stk::mesh::Bucket & bucket) const
{
  return bucket.member(child_part());
}

bool Refinement::is_child(const stk::mesh::Entity elem) const
{
  return myMeta.mesh_bulk_data().bucket(elem).member(child_part());
}

int Refinement::refinement_level(const stk::mesh::Entity elem) const
{
  if (!is_child(elem))
    return 0;
  STK_ThrowAssertMsg(myRefinementLevelField, "Refinement level field is not defined.");
  STK_ThrowAssertMsg(has_field_data(*myRefinementLevelField, elem), "Refinement level field missing on " << myMeta.mesh_bulk_data().entity_key(elem));
  return myRefinementLevelField->data<stk::mesh::ReadOnly>().entity_values(elem)();
}

void Refinement::set_refinement_level(const stk::mesh::Entity elem, const int refinementLevel) const
{
  STK_ThrowAssertMsg(myRefinementLevelField, "Refinement level field is not defined.");
  STK_ThrowAssertMsg(is_child(elem) && has_field_data(*myRefinementLevelField, elem), "Refinement level field missing on " << myMeta.mesh_bulk_data().entity_key(elem));
  myRefinementLevelField->data<stk::mesh::ReadWrite>().entity_values(elem)() = refinementLevel;
}


int Refinement::get_originating_processor_for_parent_element(const stk::mesh::Entity elem) const
{
  STK_ThrowAssertMsg(has_field_data(*myOriginatingProcForParentElementField, elem), "ORIGINATING_PROC_FOR_PARENT_ELEMENT field missing on " << myMeta.mesh_bulk_data().entity_key(elem));
  return myOriginatingProcForParentElementField->data<stk::mesh::ReadOnly>().entity_values(elem)();
}

void Refinement::set_originating_processor_for_parent_element(const stk::mesh::Entity elem, const int originatingProc) const
{
  STK_ThrowAssertMsg(is_parent(elem), "Call to set_originating_processor_for_parent_element() for non-parent element " << myMeta.mesh_bulk_data().entity_key(elem));
  STK_ThrowAssertMsg(has_field_data(*myOriginatingProcForParentElementField, elem), "ORIGINATING_PROC_FOR_PARENT_ELEMENT field missing on " << myMeta.mesh_bulk_data().entity_key(elem));
  myOriginatingProcForParentElementField->data<stk::mesh::ReadWrite>().entity_values(elem)() = originatingProc;
}

unsigned Refinement::get_num_children_when_fully_refined(const stk::topology elementTopology)
{
  switch(elementTopology)
  {
  case stk::topology::BEAM_2:
      return 2;
  case stk::topology::TRIANGLE_3_2D:
  case stk::topology::TRIANGLE_6_2D:
  case stk::topology::SHELL_TRIANGLE_3_ALL_FACE_SIDES:
  case stk::topology::QUADRILATERAL_4_2D:
      return 4;
  case stk::topology::TETRAHEDRON_4:
  case stk::topology::TETRAHEDRON_10:
  case stk::topology::HEXAHEDRON_8:
      return 8;
  default:
      STK_ThrowErrorMsg("Element topology not found in get_num_children_when_fully_refined: " << elementTopology.name());
      break;
  }
  return 0; // unreachable; STK_ThrowErrorMsg does not return
}

unsigned Refinement::get_num_children_when_fully_refined(const stk::mesh::Entity elem) const
{
  return get_num_children_when_fully_refined(myMeta.mesh_bulk_data().bucket(elem).topology());
}

std::array<stk::mesh::EntityId,2> Refinement::get_edge_parent_node_ids(const stk::mesh::Entity edgeNode) const
{
  STK_ThrowAssertMsg(myRefinedEdgeNodeParentIdsField, "Edge Node Ids field is not defined.");
  STK_ThrowAssertMsg(has_field_data(*myRefinedEdgeNodeParentIdsField, edgeNode), "Edge Node Ids field missing on node " << myMeta.mesh_bulk_data().identifier(edgeNode));
  const auto edgeNodeIds = myRefinedEdgeNodeParentIdsField->data<stk::mesh::ReadOnly>().entity_values(edgeNode);
  return {{edgeNodeIds(stk::mesh::ScalarIdx(0)), edgeNodeIds(stk::mesh::ScalarIdx(1))}};
}

std::array<stk::mesh::Entity,2> Refinement::get_edge_parent_nodes(const stk::mesh::Entity edgeNode) const
{
  const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  STK_ThrowAssertMsg(myRefinedEdgeNodeParentIdsField, "Edge Node Ids field is not defined.");
  STK_ThrowAssertMsg(has_field_data(*myRefinedEdgeNodeParentIdsField, edgeNode), "Edge Node Ids field missing on node " << mesh.identifier(edgeNode));
  const auto edgeNodeIds = myRefinedEdgeNodeParentIdsField->data<stk::mesh::ReadOnly>().entity_values(edgeNode);
  return {{mesh.get_entity(stk::topology::NODE_RANK, edgeNodeIds(stk::mesh::ScalarIdx(0))), mesh.get_entity(stk::topology::NODE_RANK, edgeNodeIds(stk::mesh::ScalarIdx(1)))}};
}

static unsigned num_children_with_valid_id(const stk::mesh::EntityValues<const uint64_t, stk::ngp::HostSpace> & childElemIdsData, const unsigned numChildWhenFullyRefined)
{
  unsigned numChild = 0;
  for (unsigned iChild=0; iChild<numChildWhenFullyRefined; ++iChild)
    if (stk::mesh::InvalidEntityId != childElemIdsData(stk::mesh::ScalarIdx(iChild)))
      ++numChild;
  return numChild;
}

static bool has_child_with_invalid_id(const stk::mesh::EntityValues<const uint64_t, stk::ngp::HostSpace> & childElemIdsData, const unsigned numChildWhenFullyRefined)
{
  return (stk::mesh::InvalidEntityId == childElemIdsData(stk::mesh::ScalarIdx(numChildWhenFullyRefined-1)));
}

bool Refinement::is_this_parent_element_partially_refined(const stk::mesh::Entity parentElem) const
{
  STK_ThrowAssert(is_parent(parentElem));
  const auto & [childElemIdsData, numChildWhenFullyRefined] = get_child_ids_and_num_children_when_fully_refined(parentElem);
  return (has_child_with_invalid_id(childElemIdsData, numChildWhenFullyRefined));
}

unsigned Refinement::get_num_children(const stk::mesh::Entity elem) const
{
  if (is_parent(elem))
  {
    const auto & [childElemIdsData, numChildWhenFullyRefined] = get_child_ids_and_num_children_when_fully_refined(elem);
    return num_children_with_valid_id(childElemIdsData, numChildWhenFullyRefined);
  }
  return 0;
}

std::tuple<stk::mesh::EntityValues<const uint64_t, stk::ngp::HostSpace>,unsigned> Refinement::get_child_ids_and_num_children_when_fully_refined(const stk::mesh::Entity elem) const
{
  const unsigned numChildWhenFullyRefined = get_num_children_when_fully_refined(elem);
  const stk::mesh::Field<uint64_t> & childElementIdsField = get_child_element_ids_field(numChildWhenFullyRefined);
  STK_ThrowAssertMsg(has_field_data(childElementIdsField, elem), "Element is parent, but does not have " << childElementIdsField.name() << " defined.");
  return std::make_tuple(childElementIdsField.data<stk::mesh::ReadOnly>().entity_values(elem), numChildWhenFullyRefined);
}

void Refinement::fill_child_element_ids(const stk::mesh::Entity elem, std::vector<stk::mesh::EntityId> & childElemIds) const
{
  childElemIds.clear();
  if (is_parent(elem))
  {
    const auto & [childElemIdsData, numChildWhenFullyRefined] = get_child_ids_and_num_children_when_fully_refined(elem);
    for (unsigned iChild=0; iChild<numChildWhenFullyRefined; ++iChild)
    {
      if ((stk::mesh::InvalidEntityId == childElemIdsData(stk::mesh::ScalarIdx(iChild))))
        return;
      childElemIds.push_back(childElemIdsData(stk::mesh::ScalarIdx(iChild)));
    }
  }
}

void Refinement::fill_children(const stk::mesh::Entity elem, std::vector<stk::mesh::Entity> & children) const
{
  children.clear();
  if (is_parent(elem))
  {
    const auto & [childElemIdsData, numChildWhenFullyRefined] = get_child_ids_and_num_children_when_fully_refined(elem);
    const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
    for (unsigned iChild=0; iChild<numChildWhenFullyRefined; ++iChild)
    {
      if ((stk::mesh::InvalidEntityId == childElemIdsData(stk::mesh::ScalarIdx(iChild))))
        return;
      children.push_back(mesh.get_entity(stk::topology::ELEMENT_RANK, childElemIdsData(stk::mesh::ScalarIdx(iChild))));
    }
  }
}

std::vector<stk::mesh::Entity> Refinement::get_children(const stk::mesh::Entity elem) const
{
   std::vector<stk::mesh::Entity> children;
   fill_children(elem, children);
   return children;
}

stk::mesh::Entity Refinement::get_parent(const stk::mesh::Entity elem) const
{
  stk::mesh::Entity parent;
  if (is_child(elem))
    parent = myMeta.mesh_bulk_data().get_entity(stk::topology::ELEMENT_RANK, get_parent_id(elem));
  return parent;
}

bool Refinement::is_refined_edge_node(const stk::mesh::Entity node) const
{
  return myMeta.mesh_bulk_data().bucket(node).member(refined_edge_node_part());
}

stk::mesh::Part & Refinement::child_part() const
{
  STK_ThrowAssert(myChildPart);
  return *myChildPart;
}

stk::mesh::Part & Refinement::parent_part() const
{
  STK_ThrowAssert(myParentPart);
  return *myParentPart;
}

stk::mesh::Part & Refinement::refined_edge_node_part() const
{
  STK_ThrowAssert(myRefinedEdgeNodePart);
  return *myRefinedEdgeNodePart;
}

stk::mesh::Part & Refinement::refined_quad_face_node_part() const
{
  STK_ThrowAssert(myRefinedQuadFaceNodePart);
  return *myRefinedQuadFaceNodePart;
}

stk::math::Vector3d Refinement::get_coordinates(const stk::mesh::Entity node, const int dim) const
{
  STK_ThrowAssertMsg(myCoordsField, "Coordinates field is not defined.");
  STK_ThrowAssertMsg(has_field_data(*myCoordsField, node), "Node does not have " << myCoordsField->name() << " defined.");
  return stk::math::Vector3d(myCoordsField->data<stk::mesh::ReadOnly>().entity_values(node), dim);
}

template<size_t NUMREFINEDPARENTNODES, size_t NUMCHILDNODES>
static stk::mesh::Entity declare_child_element(stk::mesh::BulkData & mesh,
    EntityIdPool & entityIdPool,
    const stk::mesh::PartVector & childParts,
    const stk::mesh::Entity /*elem*/,
    const std::array<stk::mesh::Entity,NUMREFINEDPARENTNODES> & parentNodes,
    const std::array<int,NUMCHILDNODES> & childNodeIndices)
{
  const stk::mesh::EntityId elemId = entityIdPool.get_EntityId(stk::topology::ELEMENT_RANK);
  stk::mesh::Entity childElem = mesh.declare_element(elemId, childParts);
  for (unsigned n=0; n<NUMCHILDNODES; ++n)
  {
    stk::mesh::Entity node = parentNodes[childNodeIndices[n]];
    mesh.declare_relation(childElem, node, n);
  }
  return childElem;
}

std::vector<std::pair<stk::mesh::Entity,stk::mesh::PartVector>> get_parent_sides_and_parts(const stk::mesh::BulkData & mesh, const stk::mesh::Entity parentElem)
{
  const stk::topology elemTopology = mesh.bucket(parentElem).topology();
  const unsigned numParentSides = elemTopology.num_sides();
  std::vector<std::pair<stk::mesh::Entity,stk::mesh::PartVector>> parentSidesAndParts;
  parentSidesAndParts.reserve(numParentSides);

  for (unsigned side=0; side<numParentSides; ++side)
  {
    const stk::mesh::Entity parentSide = stk::mesh::get_side_entity_for_elem_side_pair(mesh, parentElem, side);
    if (mesh.is_valid(parentSide))
    {
      stk::mesh::PartVector childParts = get_removable_parts(mesh, mesh.bucket(parentSide));
      parentSidesAndParts.emplace_back(parentSide, childParts);
    }
    else
    {
      static stk::mesh::PartVector emptyParts;
      parentSidesAndParts.emplace_back(stk::mesh::Entity::InvalidEntity, emptyParts);
    }
  }

  return parentSidesAndParts;
}

template<class CHILDSIDECONTAINER>
int get_parent_side_id_for_child_side(const stk::topology elemTopology, const CHILDSIDECONTAINER & childSideToParentSide, const unsigned childSideId)
{
  if(elemTopology.is_shell())
  {
    if (childSideId < 2)
      return childSideId;
    const int parentSideId = childSideToParentSide[childSideId-2];
    if (parentSideId < 0)
      return parentSideId;
    return parentSideId+2;
  }
  return childSideToParentSide[childSideId];
}

std::vector<stk::mesh::Entity> get_element_sides_by_ordinal(const stk::mesh::BulkData & mesh,
    const stk::mesh::Entity element,
    const size_t numSides)
{
  std::vector<stk::mesh::Entity> elemSidesByOrdinal;
  elemSidesByOrdinal.reserve(numSides);
  for (size_t side=0; side<numSides; ++side)
    elemSidesByOrdinal.push_back(stk::mesh::get_side_entity_for_elem_side_pair(mesh, element, side));
  return elemSidesByOrdinal;
}

template<class CHILDSIDECONTAINER>
static void append_needed_child_sides(const stk::mesh::BulkData & mesh,
    const stk::topology parentTopology,
    const std::vector<stk::mesh::Entity> & parentSides,
    const stk::mesh::Entity childElem,
    const CHILDSIDECONTAINER & childSideIndices,
    std::vector<Refinement::ChildSideDescription> & childrenAndParentSides)
{
  if (childSideIndices.size() == 0) // If we haven't added support for child sides (as in BEAM_2), then exit now
    return;

  for (unsigned s=0; s<parentSides.size(); ++s)
  {
    const int parentSideIndex = get_parent_side_id_for_child_side(parentTopology, childSideIndices, s);
    if (parentSideIndex >= 0)
    {
      const stk::mesh::Entity parentSide = parentSides[parentSideIndex];
      if (mesh.is_valid(parentSide))
        childrenAndParentSides.emplace_back(childElem, s, parentSide);
    }
  }
}

static void attach_child_to_existing_sides_and_append_missing_sides_to_sides_to_create(stk::mesh::BulkData & mesh,
    const Refinement::ChildSideDescription & childSide,
    std::vector<SideDescription> & sideRequests)
{
  const stk::mesh::Entity childElem = childSide.child;

  const bool doesElementHaveAllNodesOfParentSide = does_first_entity_have_all_nodes_of_second(mesh, childElem, childSide.parentSide);

  if (doesElementHaveAllNodesOfParentSide)
  {
    attach_entity_to_element_if_not_already_attached(mesh, childSide.parentSide, childElem);
  }
  else
  {
    const unsigned childSideOrdinal = childSide.childSideOrdinal;
    const stk::mesh::Entity parentSide = childSide.parentSide;
    stk::mesh::PartVector parentSideParts = get_removable_parts(mesh, mesh.bucket(parentSide));
    sideRequests.emplace_back(childElem, childSideOrdinal, parentSideParts);
  }
}

static void append_unique_sides_of_elements(const stk::mesh::BulkData & mesh, const std::vector<stk::mesh::Entity> & elements, std::vector<stk::mesh::Entity> & sides)
{
  const stk::mesh::EntityRank sideRank = mesh.mesh_meta_data().side_rank();
  std::vector<stk::mesh::Entity> elemSides;

  for (auto elem : elements)
    elemSides.insert(elemSides.end(), mesh.begin(elem, sideRank), mesh.end(elem, sideRank));

  stk::util::sort_and_unique(elemSides);
  sides.insert(sides.end(), elemSides.begin(), elemSides.end());
}

void Refinement::attach_children_to_existing_sides_and_find_sides_to_create(ChildSidesInfo & childSidesInfo, std::vector<SideDescription> & sideRequests)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  stk::util::sort_and_unique(childSidesInfo.existingChildSidesThatShouldBeAttachedToNewChildren);
  for (auto&& side : childSidesInfo.existingChildSidesThatShouldBeAttachedToNewChildren)
    attach_entity_to_elements(mesh, side);

  for (auto & childSide : childSidesInfo.newChildrenAndTheirParentSides)
    attach_child_to_existing_sides_and_append_missing_sides_to_sides_to_create(mesh, childSide, sideRequests);
}

template<class CHILDDESCRIPTION, size_t NUMREFINEDPARENTNODES>
static void declare_child_elements_and_append_sides_to_create(stk::mesh::BulkData & mesh,
    EntityIdPool & entityIdPool,
    const stk::topology elemTopology,
    const stk::mesh::PartVector & childParts,
    const stk::mesh::Entity parentElem,
    const std::array<stk::mesh::Entity,NUMREFINEDPARENTNODES> & parentNodes,
    const std::vector<CHILDDESCRIPTION> & childElemDescs,
    std::vector<stk::mesh::Entity> & childElements,
    std::vector<Refinement::ChildSideDescription> & childSides)
{
  childElements.clear();
  childElements.reserve(childElemDescs.size());
  for (auto && childElemDesc : childElemDescs)
  {
    stk::mesh::Entity childElement = declare_child_element(mesh, entityIdPool, childParts, parentElem, parentNodes, childElemDesc.nodeIds);
    childElements.push_back(childElement);
  }

  if (mesh.num_sides(parentElem) > 0)
  {
    const std::vector<stk::mesh::Entity> parentSides = get_element_sides_by_ordinal(mesh, parentElem, elemTopology.num_sides());
    for(size_t iChild=0; iChild<childElemDescs.size(); ++iChild)
      append_needed_child_sides(mesh, elemTopology, parentSides, childElements[iChild], childElemDescs[iChild].sideIds, childSides);
  }
}

stk::mesh::Field<uint64_t> & Refinement::get_child_element_ids_field(const unsigned numChildWhenFullyRefined) const
{
  switch(numChildWhenFullyRefined)
  {
  case 2:
      STK_ThrowAssert(myChildElementIds2Field);
      return *myChildElementIds2Field;
  case 4:
      STK_ThrowAssert(myChildElementIds4Field);
      return *myChildElementIds4Field;
  case 8:
      STK_ThrowAssert(myChildElementIds8Field);
      return *myChildElementIds8Field;
  default:
      STK_ThrowErrorMsg("Unsupported number of children when fully refined in get_child_element_ids_field: " << numChildWhenFullyRefined);
      break;
  }
  return *myChildElementIds2Field; // unreachable; STK_ThrowErrorMsg does not return
}

stk::mesh::Field<uint64_t> & Refinement::get_child_element_ids_field_with_data(const unsigned numChildWhenFullyRefined, const stk::mesh::Entity parent) const
{
  stk::mesh::Field<uint64_t> & childElementIdsField = get_child_element_ids_field(numChildWhenFullyRefined);
  STK_ThrowAssertMsg(has_field_data(childElementIdsField, parent), "Element is does not have " << childElementIdsField.name() << " defined.");
  return childElementIdsField;
}

stk::mesh::Field<uint64_t> & Refinement::get_child_element_ids_field_with_data(const unsigned numChildWhenFullyRefined, const stk::mesh::Bucket & bucket) const
{
  stk::mesh::Field<uint64_t> & childElementIdsField = get_child_element_ids_field(numChildWhenFullyRefined);
  STK_ThrowAssertMsg(has_field_data(childElementIdsField, bucket), "Bucket does not have " << childElementIdsField.name() << " defined.");
  return childElementIdsField;
}

template <size_t NUMREFINEDNODES>
std::array<stk::math::Vector3d,NUMREFINEDNODES> Refinement::calculate_refined_simplex_vertex_coordinates(const stk::topology elemTopology, const stk::topology refinedTopology, const std::array<stk::mesh::Entity,NUMREFINEDNODES> parentElemNodes) const
{
  STK_ThrowAssert(NUMREFINEDNODES == refinedTopology.num_nodes());
  const unsigned dim = elemTopology.dimension();
  const unsigned numBaseNodes = elemTopology.base().num_nodes();
  std::array<stk::math::Vector3d,NUMREFINEDNODES> refinedElemNodeCoords;
  for (unsigned i=0; i<numBaseNodes; ++i)
    refinedElemNodeCoords[i] = get_coordinates(parentElemNodes[i], dim);

  if (elemTopology == refinedTopology)
  {
    stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
    for (unsigned i=numBaseNodes; i<NUMREFINEDNODES; ++i)
      if (mesh.is_valid(parentElemNodes[i]))
        refinedElemNodeCoords[i] = get_coordinates(parentElemNodes[i], dim);
  }
  else
  {
    const unsigned numEdges = refinedTopology.num_edges();
    STK_ThrowAssert(NUMREFINEDNODES == numBaseNodes+numEdges);

    std::array<unsigned,3> edgeNodeOrdinals;
    for (unsigned iEdge=0; iEdge<numEdges; ++iEdge)
    {
      refinedTopology.edge_node_ordinals(iEdge, edgeNodeOrdinals.data());
      refinedElemNodeCoords[edgeNodeOrdinals[2]] = 0.5*(refinedElemNodeCoords[edgeNodeOrdinals[0]] + refinedElemNodeCoords[edgeNodeOrdinals[1]]);
    }
  }

  return refinedElemNodeCoords;
}

void Refinement::set_parent_parts_and_parent_child_relation_fields(const stk::mesh::Entity parentElement, const std::vector<stk::mesh::Entity> & childElements, const unsigned numChildWhenFullyRefined)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  const bool isNewParent = !mesh.bucket(parentElement).member(*myParentPart);

  if (isNewParent)
  {
    stk::mesh::ConstPartVector removeParts;
    if (myActivePart)
      removeParts.push_back(myActivePart);
    mesh.change_entity_parts(parentElement, stk::mesh::ConstPartVector{myParentPart}, removeParts);
  }

  const stk::mesh::EntityId parentElementId = mesh.identifier(parentElement);
  const int parentRefinementLevel = refinement_level(parentElement);
  stk::mesh::Field<uint64_t> & childElementIdsField = get_child_element_ids_field_with_data(numChildWhenFullyRefined, parentElement);
  auto childElementIdsFieldData = childElementIdsField.data<stk::mesh::ReadWrite>();
  auto childElemIds = childElementIdsFieldData.entity_values(parentElement);
  for (unsigned iChild=0; iChild<numChildWhenFullyRefined; ++iChild)
    childElemIds(stk::mesh::ScalarIdx(iChild)) = stk::mesh::InvalidEntityId;
  for (size_t iChild=0; iChild<childElements.size(); ++iChild)
  {
    childElemIds(stk::mesh::ScalarIdx(iChild)) = mesh.identifier(childElements[iChild]);
    set_parent_id(childElements[iChild], parentElementId);
    set_refinement_level(childElements[iChild], parentRefinementLevel+1);
  }

  if (isNewParent)
  {
    STK_ThrowAssert(mesh.bucket(parentElement).owned());
    set_originating_processor_for_parent_element(parentElement, mesh.parallel_rank());
  }
}

static void prolong_element_fields(const stk::mesh::BulkData & mesh,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & childElems)
{
  const stk::mesh::FieldVector & allFields = mesh.mesh_meta_data().get_fields();
  for ( auto && stkField : allFields )
  {
    const FieldRef field(stkField);
    if( field.entity_rank() == stk::topology::ELEM_RANK && field.type_is<double>() )
    {

      if (has_field_data(field, parentElem))
      {
        auto fieldReadData = field.data<double>();
        auto fieldWriteData = field.data<double, stk::mesh::ReadWrite>();
        const auto parentElemData = fieldReadData.entity_values(parentElem);
        for(const auto & childElem : childElems)
        {
          if(!has_field_data(field, childElem)) continue;
          auto childElemData = fieldWriteData.entity_values(childElem);

          const unsigned fieldLength = field.length();
          for (unsigned i = 0; i < fieldLength; ++i)
          {
            childElemData(stk::mesh::ScalarIdx(i)) = parentElemData(stk::mesh::ScalarIdx(i));
          }
        }
      }
    }
  }
}

static void restrict_element_fields(const stk::mesh::BulkData & mesh,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & childElems)
{
  const stk::mesh::FieldVector & allFields = mesh.mesh_meta_data().get_fields();
  for ( auto && stkField : allFields )
  {
    const FieldRef field(stkField);
    if( field.entity_rank() == stk::topology::ELEM_RANK && field.type_is<double>() )
    {

      if (has_field_data(field, parentElem))
      {
        auto fieldReadData = field.data<double>();
        const unsigned fieldLength = field.length();
        std::vector<double> averagedChildElemData(fieldLength,0.);
        double numActiveChildren = 0.0;
        for(const auto & childElem : childElems)
        {
          if(!has_field_data(field, childElem)) continue;
          const auto childElemData = fieldReadData.entity_values(childElem);
          numActiveChildren += 1.;
          for (unsigned i = 0; i < fieldLength; ++i)
          {
            averagedChildElemData[i] += childElemData(stk::mesh::ScalarIdx(i));
          }
        }
        if (numActiveChildren > 0.)
        {
          auto parentElemData = field.data<double, stk::mesh::ReadWrite>().entity_values(parentElem);
          for (unsigned i = 0; i < fieldLength; ++i)
          {
            parentElemData(stk::mesh::ScalarIdx(i)) = averagedChildElemData[i]/numActiveChildren;
          }
        }
      }
    }
  }
}

void Refinement::refine_beam_2_and_append_sides_to_create(const stk::mesh::PartVector & childParts,
    const stk::topology elemTopology,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & elemChildEdgeNodes,
    const int /*caseId*/,
    std::vector<ChildSideDescription> & childSides)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Entity * parentNodes = mesh.begin_nodes(parentElem);
  const std::array<stk::mesh::Entity,3> parentElemNodes{ parentNodes[0], parentNodes[1], elemChildEdgeNodes[0] };

  struct BeamDescription
  {
    std::array<int, 2> nodeIds;
    std::array<int, 0> sideIds;
  };

  // Do we need to handle sides of a beam?
  const std::vector<BeamDescription> newElems = { BeamDescription{ {{0,2}}, {{}} }, BeamDescription{ {{2,1}}, {{}} } };

  std::vector<stk::mesh::Entity> childElements;
  declare_child_elements_and_append_sides_to_create(mesh, myEntityIdPool, elemTopology, childParts, parentElem, parentElemNodes, newElems, childElements, childSides);

  set_parent_parts_and_parent_child_relation_fields(parentElem, childElements, 2);

  prolong_element_fields(mesh, parentElem, childElements);
}

std::vector<std::array<unsigned,3>> get_element_edge_node_ordinals(const stk::topology elemTopology)
{
  const unsigned numEdges = elemTopology.num_edges();
  std::vector<std::array<unsigned,3>> edgeNodeOrdinals(numEdges);
  for (unsigned iEdge = 0; iEdge < numEdges; ++iEdge)
    elemTopology.edge_node_ordinals(iEdge, edgeNodeOrdinals[iEdge].data());
  return edgeNodeOrdinals;
}

static void insert_element_edge_midnodes(stk::mesh::BulkData & mesh,
    const std::vector<std::array<unsigned,3>> & edgeNodeOrdinals,
    const stk::mesh::Entity elem,
    std::map<Edge,stk::mesh::Entity> & elemEdgeMidNodes)
{
  const auto * elemEdgeNodes = mesh.begin_nodes(elem);
  for (auto & edgeNodeOrds : edgeNodeOrdinals)
  {
    const Edge edge = edge_from_edge_nodes(mesh, elemEdgeNodes[edgeNodeOrds[0]], elemEdgeNodes[edgeNodeOrds[1]]);
    elemEdgeMidNodes.emplace(edge, elemEdgeNodes[edgeNodeOrds[2]]);
  }
}

static std::map<Edge,stk::mesh::Entity> get_existing_edge_midnodes(stk::mesh::BulkData & mesh,
    const std::vector<std::array<unsigned,3>> & edgeNodeOrdinals,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & existingChildElements)
{
  std::map<Edge,stk::mesh::Entity> existingEdgeMidNodes;
  insert_element_edge_midnodes(mesh, edgeNodeOrdinals, parentElem, existingEdgeMidNodes);
  for (auto & existingChild : existingChildElements)
    insert_element_edge_midnodes(mesh, edgeNodeOrdinals, existingChild, existingEdgeMidNodes);
  return existingEdgeMidNodes;
}

template<class CHILDDESCRIPTION, size_t NUMREFINEDPARENTNODES>
static void set_existing_edge_midnodes_and_append_edges_that_need_midnodes(stk::mesh::BulkData & mesh,
    const std::vector<std::array<unsigned,3>> & edgeNodeOrdinals,
    const stk::mesh::Entity parentElem,
    const std::array<stk::mesh::Entity,NUMREFINEDPARENTNODES> & parentNodes,
    const std::vector<stk::mesh::Entity> & existingChildElements,
    const std::vector<CHILDDESCRIPTION> & childElemDescs,
    std::vector<stk::mesh::Entity> & childElements,
    Refinement::EdgeMidNodeInfo & edgeMidNodeInfo)
{
  const std::map<Edge,stk::mesh::Entity> existingEdgeMidNodes = get_existing_edge_midnodes(mesh, edgeNodeOrdinals, parentElem, existingChildElements);
  const unsigned numEdges = edgeNodeOrdinals.size();
  for (size_t iChild=0; iChild<childElemDescs.size(); ++iChild)
  {
    const auto & childNodeIds = childElemDescs[iChild].nodeIds;
    const stk::mesh::Entity childElem = childElements[iChild];
    bool anyEdgeStillNeedsMidNode = false;
    for (unsigned iEdge = 0; iEdge < numEdges; ++iEdge)
    {
      const std::array<unsigned,3> & edgeNodeOrds = edgeNodeOrdinals[iEdge];
      const Edge edge = edge_from_edge_nodes(mesh, parentNodes[childNodeIds[edgeNodeOrds[0]]], parentNodes[childNodeIds[edgeNodeOrds[1]]]);
      const auto iter = existingEdgeMidNodes.find(edge);
      if (iter == existingEdgeMidNodes.end())
      {
        anyEdgeStillNeedsMidNode = true;
        edgeMidNodeInfo.edgesThatNeedMidNodes.push_back(edge);
      }
      else
      {
        mesh.declare_relation(childElem, iter->second, edgeNodeOrds[2]);
      }
    }
    if (anyEdgeStillNeedsMidNode)
      edgeMidNodeInfo.childElemsThatNeedEdgeMidNodes.push_back(childElem);
  }
}

static int case_id_for_fully_refined(const stk::topology elementTopology)
{
  return (1<<elementTopology.num_edges())-1;
}

void Refinement::refine_tri_3_or_6_and_append_sides_to_create(const stk::mesh::PartVector & childParts,
    const stk::topology elemTopology,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & elemChildEdgeNodes,
    const std::vector<stk::mesh::Entity> & existingChildren,
    const int caseId,
    std::vector<ChildSideDescription> & childSides,
    EdgeMidNodeInfo & edgeMidNodeInfo)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Entity * parentNodes = mesh.begin_nodes(parentElem);
  const std::array<stk::mesh::Entity,6> parentElemNodes{ parentNodes[0], parentNodes[1], parentNodes[2], elemChildEdgeNodes[0], elemChildEdgeNodes[1], elemChildEdgeNodes[2] };

  const std::array<stk::math::Vector3d,6> parentNodeCoords = calculate_refined_simplex_vertex_coordinates(elemTopology, stk::topology::TRIANGLE_6, parentElemNodes);

  const std::array<int,3> parentNodeRank = get_rank_of_nodes_based_on_coordinates<3>(parentNodeCoords);

  const std::vector<TriRefiner::TriDescription> newTris = TriRefiner::refinement_child_nodes_and_sides_tri3(caseId, parentNodeCoords, parentNodeRank);

  std::vector<stk::mesh::Entity> childElements;
  declare_child_elements_and_append_sides_to_create(mesh, myEntityIdPool, elemTopology, childParts, parentElem, parentElemNodes, newTris, childElements, childSides);

  const bool haveEdgeMidNodes = (elemTopology != elemTopology.base());
  if (haveEdgeMidNodes)
  {
    const auto edgeNodeOrdinals = get_element_edge_node_ordinals(elemTopology);
    set_existing_edge_midnodes_and_append_edges_that_need_midnodes(mesh, edgeNodeOrdinals, parentElem, parentElemNodes, existingChildren, newTris, childElements, edgeMidNodeInfo);
  }

  set_parent_parts_and_parent_child_relation_fields(parentElem, childElements, 4);

  prolong_element_fields(mesh, parentElem, childElements);
}

void Refinement::refine_quad_4_and_append_sides_to_create(const stk::mesh::PartVector & childParts,
    const stk::topology elemTopology,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & elemChildEdgeNodes,
    const int caseId,
    std::vector<ChildSideDescription> & childSides)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Entity * parentNodes = mesh.begin_nodes(parentElem);
  const stk::mesh::Entity elemCentroidNode = myNodeRefiner.get_element_centroid_child_node(parentElem);
  const std::array<stk::mesh::Entity,9> parentElemNodes{ parentNodes[0], parentNodes[1], parentNodes[2], parentNodes[3], elemChildEdgeNodes[0], elemChildEdgeNodes[1], elemChildEdgeNodes[2], elemChildEdgeNodes[3], elemCentroidNode };
  const std::vector<QuadRefiner::QuadDescription> newElems = QuadRefiner::refinement_child_nodes_and_sides_quad4(caseId);

  std::vector<stk::mesh::Entity> childElements;
  declare_child_elements_and_append_sides_to_create(mesh, myEntityIdPool, elemTopology, childParts, parentElem, parentElemNodes, newElems, childElements, childSides);

  set_parent_parts_and_parent_child_relation_fields(parentElem, childElements, 4);

  prolong_element_fields(mesh, parentElem, childElements);
}

void Refinement::refine_tet_4_or_10_and_append_sides_to_create(const stk::mesh::PartVector & childParts,
    const stk::topology elemTopology,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & elemChildEdgeNodes,
    const std::vector<stk::mesh::Entity> & existingChildren,
    const int caseId,
    std::vector<ChildSideDescription> & childSides,
    EdgeMidNodeInfo & edgeMidNodeInfo)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Entity * parentNodes = mesh.begin_nodes(parentElem);
  const std::array<stk::mesh::Entity,10> parentElemNodes{ parentNodes[0], parentNodes[1], parentNodes[2], parentNodes[3], elemChildEdgeNodes[0], elemChildEdgeNodes[1], elemChildEdgeNodes[2], elemChildEdgeNodes[3], elemChildEdgeNodes[4], elemChildEdgeNodes[5] };

  const std::array<stk::math::Vector3d,10> parentNodeCoords = calculate_refined_simplex_vertex_coordinates(elemTopology, stk::topology::TETRAHEDRON_10, parentElemNodes);

  const std::array<int,4> parentNodeRank= get_rank_of_nodes_based_on_coordinates<4>(parentNodeCoords);

  const double needSides = mesh.num_sides(parentElem) > 0;
  const bool haveEdgeMidNodes = (elemTopology != elemTopology.base());

  const MeanRatioMetricForTetRefinement meanRatioMetric;
  const LengthRatioMetricForTetRefinement lengthRatioMetric;
  const ElementMetricForTetRefinement & qualityMetric = haveEdgeMidNodes ? static_cast<const ElementMetricForTetRefinement&>(meanRatioMetric) : static_cast<const ElementMetricForTetRefinement&>(lengthRatioMetric);

  const std::vector<moab::SimplexTemplateRefiner::TetDescription> newTets = moab::SimplexTemplateRefiner::refinement_child_nodes_and_sides_tet4(qualityMetric, caseId, parentNodeCoords, parentNodeRank, needSides);

  std::vector<stk::mesh::Entity> childElements;
  declare_child_elements_and_append_sides_to_create(mesh, myEntityIdPool, elemTopology, childParts, parentElem, parentElemNodes, newTets, childElements, childSides);

  if (haveEdgeMidNodes)
  {
    const auto edgeNodeOrdinals = get_element_edge_node_ordinals(elemTopology);
    set_existing_edge_midnodes_and_append_edges_that_need_midnodes(mesh, edgeNodeOrdinals, parentElem, parentElemNodes, existingChildren, newTets, childElements, edgeMidNodeInfo);
  }

  set_parent_parts_and_parent_child_relation_fields(parentElem, childElements, 8);

  prolong_element_fields(mesh, parentElem, childElements);
}

void Refinement::refine_hex_8_and_append_sides_to_create(const stk::mesh::PartVector & childParts,
    const stk::topology elemTopology,
    const stk::mesh::Entity parentElem,
    const std::vector<stk::mesh::Entity> & elemChildEdgeNodes,
    const int caseId,
    std::vector<ChildSideDescription> & childSides)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Entity * parentNodes = mesh.begin_nodes(parentElem);
  const stk::mesh::Entity elemCentroidNode = myNodeRefiner.get_element_centroid_child_node(parentElem);
  const std::vector<stk::mesh::Entity> elemChildFaceNodes = myNodeRefiner.get_element_child_face_nodes(mesh, parentElem);
  // This is not exactly obvious, but comes out of topology_data.hpp
  const std::array<stk::mesh::Entity,27> parentElemNodes{
    parentNodes[0], parentNodes[1], parentNodes[2], parentNodes[3], parentNodes[4], parentNodes[5], parentNodes[6], parentNodes[7],
    elemChildEdgeNodes[0], elemChildEdgeNodes[1], elemChildEdgeNodes[2], elemChildEdgeNodes[3],
    elemChildEdgeNodes[8], elemChildEdgeNodes[9], elemChildEdgeNodes[10], elemChildEdgeNodes[11],
    elemChildEdgeNodes[4], elemChildEdgeNodes[5], elemChildEdgeNodes[6], elemChildEdgeNodes[7],
    elemCentroidNode,
    elemChildFaceNodes[4], elemChildFaceNodes[5], elemChildFaceNodes[3], elemChildFaceNodes[1], elemChildFaceNodes[0], elemChildFaceNodes[2]};

  const std::vector<HexRefiner::HexDescription> newElems = HexRefiner::refinement_child_nodes_and_sides_hex8(caseId);

  std::vector<stk::mesh::Entity> childElements;
  declare_child_elements_and_append_sides_to_create(mesh, myEntityIdPool, elemTopology, childParts, parentElem, parentElemNodes, newElems, childElements, childSides);

  set_parent_parts_and_parent_child_relation_fields(parentElem, childElements, 8);

  prolong_element_fields(mesh, parentElem, childElements);
}

static unsigned num_new_child_elements_for_case_id(const stk::topology & elemTopology, const int caseId)
{
  switch(elemTopology())
    {
        case stk::topology::BEAM_2:
        {
          STK_ThrowRequire(caseId == 1);
          return 2;
        }
    case stk::topology::TRIANGLE_3:
    case stk::topology::TRIANGLE_3_2D:
    case stk::topology::TRIANGLE_6_2D:
    case stk::topology::SHELL_TRIANGLE_3_ALL_FACE_SIDES:
        return TriRefiner::num_new_child_elements_tri3(caseId);
    case stk::topology::QUAD_4:
    case stk::topology::QUAD_4_2D:
        return QuadRefiner::num_new_child_elements_quad4(caseId);
    case stk::topology::TETRAHEDRON_4:
    case stk::topology::TETRAHEDRON_10:
        return moab::SimplexTemplateRefiner::num_new_child_elements_tet4(caseId);
    case stk::topology::HEXAHEDRON_8:
        return HexRefiner::num_new_child_elements_hex8(caseId);
    default:
        STK_ThrowErrorMsg("Element topology not found in refine_element: " << elemTopology.name());
    }
  return 0; // unreachable; STK_ThrowErrorMsg does not return
}

void Refinement::adapt_element_and_append_sides_to_create(const stk::topology & elemTopology,
    const stk::mesh::PartVector & childParts,
    const stk::mesh::Entity elem,
    const std::vector<stk::mesh::Entity> & elemChildEdgeNodes,
    const int preCaseId,
    const int postCaseId,
    ChildSidesInfo & childSidesInfo,
    EdgeMidNodeInfo & edgeMidNodeInfo,
    std::vector<stk::mesh::Entity> & elementsToDelete,
    std::vector<stk::mesh::Entity> & elementsThatAreNoLongerParents)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  std::vector<stk::mesh::Entity> existingChildrenToDelete;
  if (0 != preCaseId)
  {
    existingChildrenToDelete = get_children(elem);
    restrict_element_fields(mesh, elem, existingChildrenToDelete);
    elementsToDelete.insert(elementsToDelete.end(), existingChildrenToDelete.begin(), existingChildrenToDelete.end());
    if (0 != postCaseId)
      append_unique_sides_of_elements(mesh, existingChildrenToDelete, childSidesInfo.existingChildSidesThatShouldBeAttachedToNewChildren);
  }

  if (0 == postCaseId)
  {
    elementsThatAreNoLongerParents.push_back(elem);
    return;
  }

  std::vector<ChildSideDescription> & childSides = childSidesInfo.newChildrenAndTheirParentSides;

  switch(elemTopology())
    {
    case stk::topology::BEAM_2:
        refine_beam_2_and_append_sides_to_create(childParts, elemTopology, elem, elemChildEdgeNodes, postCaseId, childSides);
        break;
    case stk::topology::TRIANGLE_3:
    case stk::topology::TRIANGLE_3_2D:
    case stk::topology::TRIANGLE_6_2D:
    case stk::topology::SHELL_TRIANGLE_3_ALL_FACE_SIDES:
        refine_tri_3_or_6_and_append_sides_to_create(childParts, elemTopology, elem, elemChildEdgeNodes, existingChildrenToDelete, postCaseId, childSides, edgeMidNodeInfo);
        break;
    case stk::topology::QUAD_4:
    case stk::topology::QUAD_4_2D:
        refine_quad_4_and_append_sides_to_create(childParts, elemTopology, elem, elemChildEdgeNodes, postCaseId, childSides);
        break;
    case stk::topology::TETRAHEDRON_4:
    case stk::topology::TETRAHEDRON_10:
        refine_tet_4_or_10_and_append_sides_to_create(childParts, elemTopology, elem, elemChildEdgeNodes, existingChildrenToDelete, postCaseId, childSides, edgeMidNodeInfo);
        break;
    case stk::topology::HEXAHEDRON_8:
        refine_hex_8_and_append_sides_to_create(childParts, elemTopology, elem, elemChildEdgeNodes, postCaseId, childSides);
        break;
    default:
        STK_ThrowErrorMsg("Element topology not found in refine_element: " << elemTopology.name());
        break;
    }
}

size_t Refinement::count_new_child_elements(const EdgeMarkerInterface & edgeMarker, const std::vector<BucketData> & bucketsData, const bool doingRefinement) const
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Selector selector = mesh.mesh_meta_data().locally_owned_part();

  std::vector<stk::mesh::Entity> elemChildEdgeNodes;
  ElementEdgeCaseIds elementEdgeCaseIds;

  size_t numNewChildElems = 0;
  for(const auto & bucketData : bucketsData)
  {
    for(const auto & elem : std::get<2>(bucketData))
    {
      const stk::topology bucketTopology = std::get<0>(bucketData);
      edgeMarker.fill_adaptation_caseIds_and_refined_edge_nodes_if_changed(myNodeRefiner, elem, bucketTopology, doingRefinement, elementEdgeCaseIds, elemChildEdgeNodes);
      if (elementEdgeCaseIds.has_changed())
        numNewChildElems += num_new_child_elements_for_case_id(bucketTopology, elementEdgeCaseIds.post_adapt_case_id());
    }
  }

  return numNewChildElems;
}

stk::mesh::PartVector Refinement::get_parts_for_child_elements(const stk::mesh::Bucket & parentBucket) const
{
  const stk::mesh::PartVector& parentParts = parentBucket.supersets();

  stk::mesh::PartVector childParts;
  childParts.reserve(parentParts.size());

  for ( auto&& part : parentParts )
  {
    stk::mesh::EntityRank part_rank = part->primary_entity_rank();
    if ((part_rank == stk::topology::INVALID_RANK || part_rank == parentBucket.entity_rank()) &&
        part != myParentPart &&
        (!stk::mesh::is_auto_declared_part(*part) || stk::mesh::is_topology_root_part(*part)))
    {
      childParts.push_back(part);
    }
  }

  childParts.push_back(myChildPart);
  if (myActivePart)
    childParts.push_back(myActivePart);

  return childParts;
}

std::vector<Refinement::BucketData> Refinement::get_buckets_data_for_candidate_elements_to_adapt(const EdgeMarkerInterface & edgeMarker, const bool doingRefinement) const
{
  // Cache off bucket data to avoid looping over buckets while modifying elements
  const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Selector selector = mesh.mesh_meta_data().locally_owned_part();

  stk::mesh::EntityVector bucketCandidateElements;
  std::vector<std::tuple<stk::topology,stk::mesh::PartVector,stk::mesh::EntityVector>> bucketsData;

  for(const auto & bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, selector))
  {
    bucketCandidateElements.clear();

    for (auto && elem : *bucketPtr)
      if (edgeMarker.is_element_a_candidate_for_adaptation(elem, doingRefinement))
        bucketCandidateElements.push_back(elem);

    if (!bucketCandidateElements.empty())
      bucketsData.emplace_back(bucketPtr->topology(), get_parts_for_child_elements(*bucketPtr), bucketCandidateElements);
  }
  return bucketsData;
}

static bool element_going_from_partially_refined_to_fully_refined(const stk::topology elementTopology, const bool doingRefinement, const ElementEdgeCaseIds & elementEdgeCaseIds)
{
  return doingRefinement && elementEdgeCaseIds.pre_adapt_case_id() > 0 && elementEdgeCaseIds.post_adapt_case_id() == case_id_for_fully_refined(elementTopology);
}

static const stk::mesh::Entity * begin_nodes_of_entity_with_possible_invalid_nodes(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity)
{
  // The standard method, mesh.begin_nodes(), has an assert that all nodes are valid
  const stk::mesh::MeshIndex &mesh_idx = mesh.mesh_index(entity);
  return mesh_idx.bucket->begin_nodes(mesh_idx.bucket_ordinal);
}

void Refinement::create_midnodes_and_add_to_child_elements(const EdgeMidNodeInfo & edgeMidNodeInfo)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  if(stk::is_true_on_all_procs(mesh.parallel(), edgeMidNodeInfo.edgesThatNeedMidNodes.empty()))
      return;

  for (auto edgeThatNeedsMidNode : edgeMidNodeInfo.edgesThatNeedMidNodes)
  {
    myNodeRefiner.mark_edge_as_needing_midnode(edgeThatNeedsMidNode);
  }

  myNodeRefiner.create_edge_midnodes(mesh, get_parts_for_new_refined_edge_midnodes());

  for (auto childElem : edgeMidNodeInfo.childElemsThatNeedEdgeMidNodes)
  {
    const stk::topology elemTopology = mesh.bucket(childElem).topology();
    const auto edgeNodeOrdinals = get_element_edge_node_ordinals(elemTopology);
    const stk::mesh::Entity * elemNodes = begin_nodes_of_entity_with_possible_invalid_nodes(mesh, childElem);

    for (const auto & edgeNodeOrds : edgeNodeOrdinals)
    {
      const Edge edge = edge_from_edge_nodes(mesh, elemNodes[edgeNodeOrds[0]], elemNodes[edgeNodeOrds[1]]);
      stk::mesh::Entity midnode = myNodeRefiner.get_edge_midnode(edge);
      if (mesh.is_valid(midnode))
        mesh.declare_relation(childElem, midnode, edgeNodeOrds[2]);
    }
  }
}

void Refinement::adapt_elements_and_store_sides_to_create(const EdgeMarkerInterface & edgeMarker,
    const std::vector<BucketData> & bucketsData,
    const bool doingRefinement,
    std::vector<SideDescription> & sideRequests,
    std::vector<stk::mesh::Entity> & elementsToDelete,
    std::vector<stk::mesh::Entity> & elementsThatAreNoLongerParents,
    std::vector<BucketData> & bucketDataForNewChildElementsThatMightNeedToBeRefined)
{
  const size_t numNewElements = count_new_child_elements(edgeMarker, bucketsData, doingRefinement);
  myEntityIdPool.reserve(stk::topology::ELEMENT_RANK, numNewElements, myAssert32Bit, myForce64Bit);

  bucketDataForNewChildElementsThatMightNeedToBeRefined.clear();
  std::vector<stk::mesh::Entity> bucketChildElementsThatMightNeedToBeRefined;
  std::vector<stk::mesh::Entity> elemChildEdgeNodes;
  ChildSidesInfo childSidesInfo;
  EdgeMidNodeInfo edgeMidNodeInfo;
  ElementEdgeCaseIds elementEdgeCaseIds;
  for(const auto & [bucketTopology, bucketChildParts, bucketElements] : bucketsData)
  {
    bucketChildElementsThatMightNeedToBeRefined.clear();
    for(const auto & elem : bucketElements)
    {
      edgeMarker.fill_adaptation_caseIds_and_refined_edge_nodes_if_changed(myNodeRefiner, elem, bucketTopology, doingRefinement, elementEdgeCaseIds, elemChildEdgeNodes);
      if (elementEdgeCaseIds.has_changed())
      {
        adapt_element_and_append_sides_to_create(bucketTopology,
            bucketChildParts,
            elem,
            elemChildEdgeNodes,
            elementEdgeCaseIds.pre_adapt_case_id(),
            elementEdgeCaseIds.post_adapt_case_id(),
            childSidesInfo,
            edgeMidNodeInfo,
            elementsToDelete,
            elementsThatAreNoLongerParents);

        if (element_going_from_partially_refined_to_fully_refined(bucketTopology, doingRefinement, elementEdgeCaseIds)) // A second level of refinement possibly needed to remove hanging nodes
        {
          auto childElements = get_children(elem);
          bucketChildElementsThatMightNeedToBeRefined.insert(bucketChildElementsThatMightNeedToBeRefined.end(), childElements.begin(), childElements.end());
        }
      }
    }
    if (!bucketChildElementsThatMightNeedToBeRefined.empty())
      bucketDataForNewChildElementsThatMightNeedToBeRefined.emplace_back(bucketTopology, bucketChildParts, bucketChildElementsThatMightNeedToBeRefined);
  }

  create_midnodes_and_add_to_child_elements(edgeMidNodeInfo);

  attach_children_to_existing_sides_and_find_sides_to_create(childSidesInfo, sideRequests);
}

stk::mesh::PartVector Refinement::get_parts_for_new_refined_edge_nodes() const
{
  stk::mesh::PartVector refinedEdgeNodeParts = { &myMeta.get_topology_root_part(stk::topology::NODE), &refined_edge_node_part() };
  if (myActivePart)
    refinedEdgeNodeParts.push_back(myActivePart);
  return refinedEdgeNodeParts;
}

stk::mesh::PartVector Refinement::get_parts_for_new_refined_edge_midnodes() const
{
  stk::mesh::PartVector refinedEdgeMidnodeParts = { &myMeta.get_topology_root_part(stk::topology::NODE) };
  if (myActivePart)
    refinedEdgeMidnodeParts.push_back(myActivePart);
  return refinedEdgeMidnodeParts;
}

stk::mesh::PartVector Refinement::get_parts_for_new_refined_element_centroid_nodes() const
{
  stk::mesh::PartVector refinedElemCentroidNodeParts = { &myMeta.get_topology_root_part(stk::topology::NODE) };
  if (myActivePart)
    refinedElemCentroidNodeParts.push_back(myActivePart);
  return refinedElemCentroidNodeParts;
}

stk::mesh::PartVector Refinement::get_parts_for_new_refined_quad_face_nodes() const
{
  stk::mesh::PartVector refinedQuadFaceNodeParts = { &myMeta.get_topology_root_part(stk::topology::NODE), &refined_quad_face_node_part() };
  if (myActivePart)
    refinedQuadFaceNodeParts.push_back(myActivePart);
  return refinedQuadFaceNodeParts;
}

bool Refinement::locally_have_any_hanging_refined_nodes() const
{
  const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Selector selector = mesh.mesh_meta_data().locally_owned_part() & !parent_part();

  std::array<stk::mesh::Entity,3> edgeNodes;
  for(const auto & bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, selector))
  {
    const stk::topology elemTopology = bucketPtr->topology();
    const unsigned numEdges = elemTopology.num_edges();

    for (auto && elem : *bucketPtr)
    {
      const stk::mesh::Entity * elemNodes = mesh.begin_nodes(elem);

      for (unsigned iEdge = 0; iEdge < numEdges; ++iEdge)
      {
        elemTopology.edge_nodes(elemNodes, iEdge, edgeNodes.data());
        const Edge edge = edge_from_edge_nodes(mesh, edgeNodes[0], edgeNodes[1]);
        if (myNodeRefiner.is_edge_marked_for_refinement(edge))
        {
          krinolog << "Found element with hanging node on edge " << debug_edge(mesh, edge) << " of element " << debug_entity_1line(mesh, elem) << stk::diag::dendl;
          return true;
        }
      }
    }
  }
  return false;
}

bool Refinement::have_any_hanging_refined_nodes() const
{
  return stk::is_true_on_any_proc(myMeta.mesh_bulk_data().parallel(), locally_have_any_hanging_refined_nodes());
}

std::string Refinement::locally_check_leaf_children_have_parents_on_same_proc() const
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  std::ostringstream localErrorMsg;
  auto buckets = mesh.get_buckets(stk::topology::ELEMENT_RANK, mesh.mesh_meta_data().locally_owned_part());
  for(auto bucket : buckets)
  {
    for(auto && elem : *bucket)
    {
      if(is_child(elem) && !is_parent(elem))
      {
        auto parent = get_parent(elem);
        if(!mesh.is_valid(parent) || !mesh.bucket(parent).owned())
        {
          localErrorMsg << debug_entity_1line(mesh, elem) << "\n";
          return localErrorMsg.str();
        }
      }
    }
  }
  return localErrorMsg.str();
}

void Refinement::check_leaf_children_have_parents_on_same_proc() const
{
  RequireEmptyErrorMsg(myMeta.mesh_bulk_data().parallel(), locally_check_leaf_children_have_parents_on_same_proc(), "Leaf child without parent owned on same proc.");
}

unsigned Refinement::rebalance_element_count_incorporating_parallel_owner_constraints(const stk::mesh::Entity elem) const
{
  if(is_parent(elem))
  {
    std::vector<stk::mesh::Entity> elemDependents;
    fill_child_elements_that_must_stay_on_same_proc_as_parent(elem, elemDependents);
    return elemDependents.size(); // child cost
  }

  if(is_child(elem)) // if not a parent but is a child, must be leaf element -> cost included with parent
    return 0;
  return 1; // if not a parent or child, must be completed unadapted element. -> self cost
}


bool Refinement::has_parallel_owner_rebalance_constraint(const stk::mesh::Entity entity) const
{
  if(is_parent(entity))
  {
    //if a parent, check if any children are parents or invalid elements (already moved)
    //if so, constrained. If not, not constrained
    const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
    std::vector<stk::mesh::Entity> children;
    fill_children(entity, children);
    for(auto && child : children)
      if (!mesh.is_valid(child) || is_parent(child))
        return true;
    return false;
  }

  if(is_child(entity)) //if not a parent but is a child, must be leaf element, constrained
    return true;
  return false; //if not a parent or child, must be completed unadapted element. No constraint
}

void Refinement::fill_child_elements_that_must_stay_on_same_proc_as_parent(const stk::mesh::Entity parent, std::vector<stk::mesh::Entity> & dependents) const
{
  // For non-parents, this will correctly just produce an empty dependents vector
  fill_children(parent, dependents);
  if (!dependents.empty())
  {
    const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
    size_t iKeep = 0;
    for(size_t i=0; i<dependents.size(); ++i)
    {
      const stk::mesh::Entity & child = dependents[i];
      if (mesh.is_valid(child) && !is_parent(child))
        dependents[iKeep++] = child;
    }
    dependents.resize(iKeep);
  }
}

static void adjust_parent_and_child_rebalance_weights(stk::mesh::Field<double> & elemWtField, const stk::mesh::Entity parent, std::vector<stk::mesh::Entity> & children)
{
  if (children.empty())
    return;

  auto elemWtData = elemWtField.data<stk::mesh::ReadWrite>();
  double childWtSum = 0.;
  for (auto && child : children)
  {
    auto childWt = elemWtData.entity_values(child);
    childWtSum += childWt();
    childWt() = 0.;
  }
  auto parentWt = elemWtData.entity_values(parent);
  parentWt() += childWtSum;
}

void Refinement::update_element_rebalance_weights_incorporating_parallel_owner_constraints(stk::mesh::Field<double> & elemWtField) const
{
  const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  std::vector<stk::mesh::Entity> elemDependents;
  for (auto && bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, stk::mesh::selectField(elemWtField) & myMeta.locally_owned_part()))
  {
    for (auto && elem : *bucketPtr)
    {
      fill_child_elements_that_must_stay_on_same_proc_as_parent(elem, elemDependents);
      adjust_parent_and_child_rebalance_weights(elemWtField, elem, elemDependents);
    }
  }
}

// The refined edge nodes of quadratic elements are the parents' mid-edge nodes, so they survive
// unrefinement as mid-edge nodes only.
static void remove_refined_edge_node_part_from_surviving_nodes(stk::mesh::BulkData & mesh,
    stk::mesh::Part & refinedEdgeNodePart,
    const std::vector<stk::mesh::Entity> & refinedEdgeNodes)
{
  std::vector<stk::mesh::Entity> survivingOwnedNodes;
  for (auto && node : refinedEdgeNodes)
    if (mesh.is_valid(node) && mesh.bucket(node).owned() &&
        mesh.bucket(node).member(refinedEdgeNodePart))
      survivingOwnedNodes.push_back(node);
  mesh.change_entity_parts(survivingOwnedNodes,
      stk::mesh::ConstPartVector{},
      stk::mesh::ConstPartVector{&refinedEdgeNodePart});
}

void Refinement::adapt_elements_and_sides(const EdgeMarkerInterface & edgeMarker, const bool doingRefinement)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  const std::vector<BucketData> bucketsData = get_buckets_data_for_candidate_elements_to_adapt(edgeMarker, doingRefinement);
  std::vector<BucketData> bucketDataForNewChildElementsThatMightNeedToBeRefined;

  // At least for now, this is a global flag. This precludes mixing higher and lower elements.
  const bool useEdgeMidNodes = !does_mesh_have_only_vertex_elements();

  if(stk::is_true_on_any_proc(mesh.parallel(), !bucketsData.empty()))
  {
    std::vector<SideDescription> sideRequests;

    mesh.modification_begin();

    destroy_custom_ghostings();

    if (doingRefinement)
    {
      myNodeRefiner.create_refined_element_centroid_nodes(mesh, get_parts_for_new_refined_element_centroid_nodes());

      myNodeRefiner.create_refined_quad_face_nodes(mesh, get_parts_for_new_refined_quad_face_nodes());

      myNodeRefiner.create_refined_edge_nodes(mesh, get_parts_for_new_refined_edge_nodes(), useEdgeMidNodes);
    }

    std::vector<stk::mesh::Entity> elementsToDelete;
    std::vector<stk::mesh::Entity> elementsThatAreNoLongerParents;

    adapt_elements_and_store_sides_to_create(edgeMarker, bucketsData, doingRefinement, sideRequests, elementsToDelete, elementsThatAreNoLongerParents, bucketDataForNewChildElementsThatMightNeedToBeRefined);

    // Before the old children are destroyed, so that the shared edges of the sides attached to the
    // new children stay in the owned closure.
    attach_existing_edges_to_active_elements();

    stk::mesh::destroy_elements_no_mod_cycle(mesh, elementsToDelete, mesh.mesh_meta_data().universal_part());
    remove_parent_parts(elementsThatAreNoLongerParents);
    if (!doingRefinement)
      remove_refined_edge_node_part_from_surviving_nodes(mesh,
          refined_edge_node_part(),
          myNodeRefiner.get_sorted_edge_nodes_that_will_be_removed_by_unrefinement());

    mesh.modification_end();

    if (doingRefinement)
    {
      myNodeRefiner.assign_refined_quad_face_node_parent_ids(mesh, myRefinedQuadFaceNodeParentIdsField);
      myNodeRefiner.assign_refined_edge_node_parent_ids(mesh, myRefinedEdgeNodeParentIdsField);
    }

    refine_and_attach_edges(); // before the sides, which are connected to the edges of their
                               // elements

    if(stk::is_true_on_any_proc(mesh.parallel(), !sideRequests.empty()))
    {
      batch_create_sides(mesh, sideRequests);
    }
  }

  if(stk::is_true_on_any_proc(mesh.parallel(), !bucketDataForNewChildElementsThatMightNeedToBeRefined.empty()))
  {
    std::vector<SideDescription> sideRequests;

    mesh.modification_begin();

    std::vector<stk::mesh::Entity> shouldBeEmpty_ElementsToDelete;
    std::vector<stk::mesh::Entity> shouldBeEmpty_ElementsThatAreNoLongerParents;
    std::vector<BucketData> shouldBeEmpty_bucketDataForNextRound;
    adapt_elements_and_store_sides_to_create(edgeMarker, bucketDataForNewChildElementsThatMightNeedToBeRefined, doingRefinement, sideRequests, shouldBeEmpty_ElementsToDelete, shouldBeEmpty_ElementsThatAreNoLongerParents, shouldBeEmpty_bucketDataForNextRound);

    const bool logicError = !shouldBeEmpty_ElementsToDelete.empty() || !shouldBeEmpty_ElementsThatAreNoLongerParents.empty() || !shouldBeEmpty_bucketDataForNextRound.empty();

    mesh.modification_end();

    STK_ThrowRequireMsg(stk::is_true_on_all_procs(mesh.parallel(), !logicError), "Unexpected error in adapt_elements_and_sides");

    refine_and_attach_edges();

    if(stk::is_true_on_any_proc(mesh.parallel(), !sideRequests.empty()))
    {
      batch_create_sides(mesh, sideRequests);
    }
  }
}

static stk::mesh::Entity find_edge_with_nodes(
    const stk::mesh::BulkData & mesh, const stk::mesh::Entity node0, const stk::mesh::Entity node1)
{
  for (auto edge : StkMeshEntities{mesh.begin_edges(node0), mesh.end_edges(node0)})
  {
    const stk::mesh::Entity * edgeNodes = mesh.begin_nodes(edge);
    if ((edgeNodes[0] == node0 && edgeNodes[1] == node1) ||
        (edgeNodes[0] == node1 && edgeNodes[1] == node0))
      return edge;
  }
  return stk::mesh::Entity();
}

// A missing edge (node0,node1) of a child element is half of a refined parent edge if one of its
// nodes is the refined edge node of that parent edge, and the other is one of the parent edge's
// nodes.  Parent edges stay attached to their parent elements, so the parent edge exists whenever
// the mesh had an edge there.
stk::mesh::Entity Refinement::find_parent_of_missing_edge(
    const stk::mesh::Entity node0, const stk::mesh::Entity node1) const
{
  const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  for (const auto & [edgeNode, otherNode] :
      {std::make_pair(node0, node1), std::make_pair(node1, node0)})
  {
    if (!is_refined_edge_node(edgeNode)) continue;
    const std::array<stk::mesh::Entity, 2> parentNodes = get_edge_parent_nodes(edgeNode);
    if (!mesh.is_valid(parentNodes[0]) || !mesh.is_valid(parentNodes[1])) continue;
    if (otherNode == parentNodes[0] || otherNode == parentNodes[1])
    {
      const stk::mesh::Entity parentEdge =
          find_edge_with_nodes(mesh, parentNodes[0], parentNodes[1]);
      if (mesh.is_valid(parentEdge)) return parentEdge;
    }
  }
  return stk::mesh::Entity();
}

// Attaches each locally owned leaf element to the existing edges along its element edges.  Called
// in the modification cycle that creates new children, because a shared side attached to them can
// use an edge that, on this processor, only the deleted children use.
void Refinement::attach_existing_edges_to_active_elements()
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  if (myMeta.side_rank() == stk::topology::EDGE_RANK) return;
  if (mesh.get_buckets(stk::topology::EDGE_RANK, myMeta.universal_part()).empty()) return;

  const stk::mesh::Selector activeOwnedElements = myMeta.locally_owned_part() & !parent_part();
  std::vector<std::pair<stk::mesh::Entity, stk::mesh::Entity>> edgesToAttach;
  std::array<stk::mesh::Entity, 3> edgeNodes;
  for (auto * bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, activeOwnedElements))
  {
    const stk::topology elemTopology = bucketPtr->topology();
    const unsigned numEdges = elemTopology.num_edges();
    for (auto elem : *bucketPtr)
    {
      if (mesh.num_edges(elem) == numEdges) continue;
      const stk::mesh::Entity * elemNodes = mesh.begin_nodes(elem);
      for (unsigned iEdge = 0; iEdge < numEdges; ++iEdge)
      {
        if (mesh.is_valid(stk::mesh::find_by_ordinal(elem, stk::topology::EDGE_RANK, iEdge, mesh)))
          continue;
        elemTopology.edge_nodes(elemNodes, iEdge, edgeNodes.data());
        const stk::mesh::Entity existingEdge =
            find_edge_with_nodes(mesh, edgeNodes[0], edgeNodes[1]);
        if (mesh.is_valid(existingEdge)) edgesToAttach.emplace_back(existingEdge, elem);
      }
    }
  }

  for (const auto & [edge, elem] : edgesToAttach)
    attach_entity_to_element_if_not_already_attached(mesh, edge, elem);
}

// In 3D, explicit edge entities (not sides) are carried through refinement like sides: each element
// edge of an active element is attached to the existing edge with the same nodes, or, if it is half
// of a refined parent edge, to a new child edge with the parent edge's parts.  Edges are only
// created where a parent edge is split; element edges with no edge before refinement get none.
// Edges used only by deleted children are deleted with them, and parent edges stay attached to
// their parent elements.  LINE_2 edges are refined with linear elements and LINE_3 edges with
// quadratic ones; the mid-edge node of a child LINE_3 edge is the elements' node on that edge.
void Refinement::refine_and_attach_edges()
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  if (myMeta.side_rank() == stk::topology::EDGE_RANK)
    return; // edges are sides, refined with the sides
  const bool haveEdges = !mesh.get_buckets(stk::topology::EDGE_RANK,
                                  myMeta.locally_owned_part() | myMeta.globally_shared_part())
                              .empty();
  if (!stk::is_true_on_any_proc(mesh.parallel(), haveEdges)) return;

  struct EdgeToCreate
  {
    stk::mesh::Entity element;
    stk::topology topology;
    // Oriented like the parent edge, so the same on every processor; the third is the mid-edge node
    // of a LINE_3 edge, the element's node on that edge.
    std::array<stk::mesh::Entity, 3> nodes;
    stk::mesh::PartVector parts;
  };
  std::vector<EdgeToCreate> edgesToCreate;
  std::vector<std::pair<stk::mesh::Entity, stk::mesh::Entity>> edgesToAttach;

  const stk::mesh::Selector activeOwnedElements = myMeta.locally_owned_part() &
      (myActivePart ? stk::mesh::Selector(*myActivePart) :
                      stk::mesh::Selector(myMeta.universal_part())) &
      !parent_part();
  std::array<stk::mesh::Entity, 3> edgeNodes;
  for (auto * bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, activeOwnedElements))
  {
    const stk::topology elemTopology = bucketPtr->topology();
    const unsigned numEdges = elemTopology.num_edges();
    for (auto elem : *bucketPtr)
    {
      if (mesh.num_edges(elem) == numEdges) continue;
      const stk::mesh::Entity * elemNodes = mesh.begin_nodes(elem);
      for (unsigned iEdge = 0; iEdge < numEdges; ++iEdge)
      {
        if (mesh.is_valid(stk::mesh::find_by_ordinal(elem, stk::topology::EDGE_RANK, iEdge, mesh)))
          continue;
        elemTopology.edge_nodes(elemNodes, iEdge, edgeNodes.data());
        const stk::mesh::Entity existingEdge =
            find_edge_with_nodes(mesh, edgeNodes[0], edgeNodes[1]);
        if (mesh.is_valid(existingEdge))
        {
          edgesToAttach.emplace_back(existingEdge, elem);
          continue;
        }
        const stk::mesh::Entity parentEdge =
            find_parent_of_missing_edge(edgeNodes[0], edgeNodes[1]);
        const stk::topology edgeTopology = elemTopology.edge_topology(iEdge);
        if (mesh.is_valid(parentEdge) && mesh.bucket(parentEdge).topology() == edgeTopology)
        {
          // The child edge goes from one end of the parent edge to its refined node.
          const stk::mesh::Entity * parentEdgeNodes = mesh.begin_nodes(parentEdge);
          const bool hasParentStart =
              edgeNodes[0] == parentEdgeNodes[0] || edgeNodes[1] == parentEdgeNodes[0];
          const stk::mesh::Entity parentEnd =
              hasParentStart ? parentEdgeNodes[0] : parentEdgeNodes[1];
          const stk::mesh::Entity refinedNode =
              (edgeNodes[0] == parentEnd) ? edgeNodes[1] : edgeNodes[0];
          std::array<stk::mesh::Entity, 3> childEdgeNodes{};
          childEdgeNodes[0] = hasParentStart ? parentEnd : refinedNode;
          childEdgeNodes[1] = hasParentStart ? refinedNode : parentEnd;
          if (edgeTopology.num_nodes() == 3) childEdgeNodes[2] = edgeNodes[2];
          edgesToCreate.push_back(EdgeToCreate{
              elem, edgeTopology, childEdgeNodes, get_removable_parts(mesh, parentEdge)});
        }
      }
    }
  }

  if (!stk::is_true_on_any_proc(mesh.parallel(), !edgesToCreate.empty() || !edgesToAttach.empty()))
    return;

  mesh.modification_begin();
  for (const auto & [edge, elem] : edgesToAttach)
    attach_entity_to_element_if_not_already_attached(mesh, edge, elem);

  std::vector<stk::mesh::EntityId> newEdgeIds;
  mesh.generate_new_ids(stk::topology::EDGE_RANK, edgesToCreate.size(), newEdgeIds);
  std::map<std::pair<stk::mesh::Entity, stk::mesh::Entity>, stk::mesh::Entity> createdEdges;
  for (size_t i = 0; i < edgesToCreate.size(); ++i)
  {
    const auto & [elem, edgeTopology, childEdgeNodes, parts] = edgesToCreate[i];
    const auto key = std::minmax(childEdgeNodes[0], childEdgeNodes[1]);
    auto iter = createdEdges.find(key);
    if (iter == createdEdges.end())
    {
      stk::mesh::PartVector edgeParts = parts;
      edgeParts.push_back(&myMeta.get_topology_root_part(edgeTopology));
      if (myActivePart) edgeParts.push_back(myActivePart);
      const stk::mesh::Entity edge = mesh.declare_edge(newEdgeIds[i], edgeParts);
      for (unsigned n = 0; n < edgeTopology.num_nodes(); ++n)
        mesh.declare_relation(edge, childEdgeNodes[n], n);
      iter = createdEdges.emplace(key, edge).first;
    }
    attach_entity_to_element_if_not_already_attached(mesh, iter->second, elem);
  }

  const bool oldOption = mesh.use_entity_ids_for_resolving_sharing();
  mesh.set_use_entity_ids_for_resolving_sharing(false);
  mesh.modification_end(); // resolves edges created on several processors by their nodes
  mesh.set_use_entity_ids_for_resolving_sharing(oldOption);
}

void Refinement::remove_parent_parts(const std::vector<stk::mesh::Entity> & elements)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  stk::mesh::ConstPartVector removeParts{myParentPart};
  stk::mesh::ConstPartVector addParts;
  if (myActivePart)
    addParts.push_back(myActivePart);

  for (auto && element : elements)
    mesh.change_entity_parts(element, addParts, removeParts);
}

void Refinement::respect_originating_proc_for_parents_modified_by_unrefinement(const std::vector<stk::mesh::Entity> & parentsModifiedByUnrefinement, const std::vector<int> & originatingProcForParentsModifiedByUnrefinement)
{
  STK_ThrowAssert(parentsModifiedByUnrefinement.size() == originatingProcForParentsModifiedByUnrefinement.size());
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  if (1 == mesh.parallel_size())
    return;

  std::vector<stk::mesh::EntityProc> entitiesToMove;
  for (size_t i=0; i<parentsModifiedByUnrefinement.size(); ++i)
  {
    if (is_parent(parentsModifiedByUnrefinement[i]))
      set_originating_processor_for_parent_element(parentsModifiedByUnrefinement[i], originatingProcForParentsModifiedByUnrefinement[i]);
    else
      entitiesToMove.emplace_back(parentsModifiedByUnrefinement[i], originatingProcForParentsModifiedByUnrefinement[i]);
  }

  if(stk::is_true_on_any_proc(mesh.parallel(), !entitiesToMove.empty()))
  {
    mesh.change_entity_owner(entitiesToMove);
    fix_face_and_edge_ownership(mesh);  // If this becomes a performance hotspot, then we should consider merging the edge/face movement with the element movement
  }
}

std::vector<int> Refinement::get_originating_procs_for_elements(const std::vector<stk::mesh::Entity> & elements) const
{
  std::vector<int> originatingProcsForElems;
  if (1 == myMeta.mesh_bulk_data().parallel_size())
  {
    originatingProcsForElems.assign(elements.size(), 0);
  }
  else
  {
    originatingProcsForElems.reserve(elements.size());
    for (auto elem : elements)
      originatingProcsForElems.push_back(get_originating_processor_for_parent_element(elem));
  }
  return originatingProcsForElems;
}

void Refinement::destroy_custom_ghostings()
{
  // stk::mesh::destroy_elements_no_mod_cycle() currently can create parallel inconsistencies in
  // the mesh when there are custom ghostings (e.g. from contact or transfers) present. See
  // COMPSIMHD-15326 for example. Since those are going to have to be rebuilt after the adaptivity
  // anyway we clear them out here as a workaround.
  krino::destroy_custom_ghostings(myMeta.mesh_bulk_data());
}

void Refinement::finalize()
{
  stk::diag::TimeBlock timer_(myFixPartsandOwnersTimer);
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  activate_selected_entities_touching_active_elements(
      mesh, myMeta.side_rank(), myMeta.universal_part(), *myActivePart);
  if (myMeta.side_rank() != stk::topology::EDGE_RANK)
    activate_selected_entities_touching_active_elements(
        mesh, stk::topology::EDGE_RANK, myMeta.universal_part(), *myActivePart);
  fix_node_ownership_to_assure_selected_owned_element(mesh, *myActivePart);
}

bool Refinement::does_mesh_have_only_vertex_elements() const
{
  if (!mesh_has_quadratic_element_parts(myMeta)) return true;

  const stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();
  const stk::mesh::Selector selector = mesh.mesh_meta_data().locally_owned_part();

  bool haveVertexElements = false;
  bool haveHigherOrderElements = false;
  for(const auto & bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, selector))
  {
    const bool areVertexElements = bucketPtr->topology() == bucketPtr->topology().base();
    if (areVertexElements)
      haveVertexElements = true;
    else
      haveHigherOrderElements = true;
  }

  haveVertexElements = stk::is_true_on_any_proc(mesh.parallel(), haveVertexElements);
  haveHigherOrderElements = stk::is_true_on_any_proc(mesh.parallel(), haveHigherOrderElements);
  STK_ThrowRequireMsg(!(haveVertexElements && haveHigherOrderElements), "Currently do not support mix of higher order and linear elements.");
  return haveVertexElements;
}

bool Refinement::refine_elements(const EdgeMarkerInterface & edgeMarker)
{
  stk::diag::TimeBlock timer_(refineTimer.rootTimer);

  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  {
    stk::diag::TimeBlock timer_2(refineTimer.checkLeafChildren);
    check_leaf_children_have_parents_on_same_proc();
  }

  {
    stk::diag::TimeBlock timer_2(refineTimer.findEdgesToRefine);
    find_edges_to_refine(edgeMarker);
  }
  bool didMakeAnyChanges = false;

  if (stk::is_true_on_any_proc(mesh.parallel(), locally_have_edges_to_refine()))
  {
    didMakeAnyChanges = true;

    {
      stk::diag::TimeBlock timer_2(refineTimer.doRefinement);
      adapt_elements_and_sides(edgeMarker, true);
    }

    {
      stk::diag::TimeBlock timer_2(refineTimer.prolongNodes);
      myNodeRefiner.prolong_refined_nodes_and_edge_midnodes(mesh);
    }
  }

  return didMakeAnyChanges;
}

bool Refinement::unrefine_elements(const EdgeMarkerInterface & edgeMarker)
{
  stk::diag::TimeBlock timer_(unrefineTimer.rootTimer);

  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  {
    stk::diag::TimeBlock timer_2(unrefineTimer.checkLeafChildren);
    check_leaf_children_have_parents_on_same_proc();
  }

  bool didMakeAnyChanges = false;
  if(stk::is_true_on_any_proc(mesh.parallel(), edgeMarker.locally_have_elements_to_unrefine()))
  {
    std::vector<stk::mesh::Entity> ownedParentElementsModifiedByUnrefinement;
    std::vector<int> originatingProcForParentsBeingModified;
    {
      stk::diag::TimeBlock timer_2(unrefineTimer.findEdgesToUnrefine);
      edgeMarker.mark_entities_to_be_unrefined(myNodeRefiner);
      ownedParentElementsModifiedByUnrefinement = edgeMarker.get_parent_elements_that_will_be_modified_by_unrefinement(myNodeRefiner);
      originatingProcForParentsBeingModified = get_originating_procs_for_elements(ownedParentElementsModifiedByUnrefinement);
    }

    if(stk::is_true_on_any_proc(mesh.parallel(), !ownedParentElementsModifiedByUnrefinement.empty()))
    {
      didMakeAnyChanges = true;

      {
        stk::diag::TimeBlock timer_2(unrefineTimer.doUnrefinement);
        adapt_elements_and_sides(edgeMarker, false);
      }

      {
        stk::diag::TimeBlock timer_2(unrefineTimer.fixFaceEdgeOwnership);

        respect_originating_proc_for_parents_modified_by_unrefinement(
            ownedParentElementsModifiedByUnrefinement, originatingProcForParentsBeingModified);
      }
    }
  }

  {
    stk::diag::TimeBlock timer_2(unrefineTimer.checkLeafChildren);
    check_leaf_children_have_parents_on_same_proc();
  }

  return didMakeAnyChanges;
}

bool Refinement::do_refinement(const EdgeMarkerInterface & edgeMarker)
{
  bool didMakeAnyChanges = false;

  didMakeAnyChanges |= refine_elements(edgeMarker);
  didMakeAnyChanges |= unrefine_elements(edgeMarker);

  if (didMakeAnyChanges && myActivePart)
  {
    finalize();
  }

  STK_ThrowAssertMsg(!have_any_hanging_refined_nodes(), "Mesh has hanging refined node.");

  check_leaf_children_have_parents_on_same_proc();

  return didMakeAnyChanges;
}

size_t Refinement::num_newly_refined_nodes() const
{
  return myNodeRefiner.num_refined_nodes_and_edge_midnodes();
}

void Refinement::for_each_newly_refined_node(const UnaryForChildNodeAndParents & unary) const
{
  myNodeRefiner.for_each_refined_node_and_edge_midnode(myMeta.mesh_bulk_data(), unary);
}

bool Refinement::do_uniform_refinement(const int numUniformRefinementLevels)
{
  UniformRefinementEdgeMarker uniformMarker(myMeta.mesh_bulk_data(), *this);
  bool didMakeAnyChanges = false;
  for (int i=0; i<numUniformRefinementLevels; ++i)
    didMakeAnyChanges |= do_refinement(uniformMarker);
  return didMakeAnyChanges;
}

void Refinement::fully_unrefine_mesh()
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  std::vector<stk::mesh::Entity> allChildElems;
  stk::mesh::get_selected_entities( child_part(), mesh.buckets(stk::topology::ELEMENT_RANK), allChildElems );

  const stk::mesh::Selector locallyOwnedRootParents = mesh.mesh_meta_data().locally_owned_part() & parent_part() & !child_part();
  std::vector<stk::mesh::Entity> ownedParentElems;
  stk::mesh::get_selected_entities( locallyOwnedRootParents, mesh.buckets(stk::topology::ELEMENT_RANK), ownedParentElems );

  stk::mesh::ConstPartVector addParts;
  if (myActivePart)
    addParts.push_back(myActivePart);

  mesh.modification_begin();
  destroy_custom_ghostings();
  stk::mesh::destroy_elements_no_mod_cycle(mesh, allChildElems, mesh.mesh_meta_data().universal_part());
  std::vector<stk::mesh::Entity> refinedEdgeNodes;
  stk::mesh::get_selected_entities(
      refined_edge_node_part(), mesh.buckets(stk::topology::NODE_RANK), refinedEdgeNodes);
  remove_refined_edge_node_part_from_surviving_nodes(
      mesh, refined_edge_node_part(), refinedEdgeNodes);
  mesh.change_entity_parts(ownedParentElems, addParts, stk::mesh::ConstPartVector{myParentPart});
  mesh.modification_end();
}

void Refinement::delete_parent_elements()
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  std::vector<stk::mesh::Entity> allParentElems;
  stk::mesh::get_selected_entities( parent_part(), mesh.buckets(stk::topology::ELEMENT_RANK), allParentElems );

  std::vector<stk::mesh::Entity> ownedChildElems;
  stk::mesh::get_selected_entities(  mesh.mesh_meta_data().locally_owned_part() & child_part() & !parent_part(), mesh.buckets(stk::topology::ELEMENT_RANK), ownedChildElems );

  mesh.modification_begin();
  destroy_custom_ghostings();
  stk::mesh::destroy_elements_no_mod_cycle(mesh, allParentElems, mesh.mesh_meta_data().universal_part());
  stk::mesh::ConstPartVector addParts;
  mesh.change_entity_parts(ownedChildElems, addParts, stk::mesh::ConstPartVector{myChildPart});
  mesh.modification_end();
}

void Refinement::find_edges_to_refine(const EdgeMarkerInterface & edgeMarker)
{
  edgeMarker.mark_entities_to_be_refined(myNodeRefiner);
}

stk::mesh::EntityId Refinement::get_parent_id(const stk::mesh::Entity elem) const
{
  STK_ThrowAssertMsg(myParentElementIdField, "Parent ids field is not defined.");
  STK_ThrowAssertMsg(has_field_data(*myParentElementIdField, elem), "Element is does not have " << myParentElementIdField->name() << " defined.");
  return myParentElementIdField->data<stk::mesh::ReadOnly>().entity_values(elem)();
}

std::pair<stk::mesh::EntityId,int> Refinement::get_parent_id_and_parallel_owner_rank(const stk::mesh::Entity child) const
{
  const int parentParallelOwnerRank = is_parent(child) ? get_originating_processor_for_parent_element(child) : myMeta.mesh_bulk_data().parallel_owner_rank(child);
  return {get_parent_id(child), parentParallelOwnerRank};
}

void Refinement::set_parent_id(const stk::mesh::Entity elem, const stk::mesh::EntityId parentElemId) const
{
  STK_ThrowAssertMsg(myParentElementIdField, "Parent ids field is not defined.");
  STK_ThrowAssertMsg(has_field_data(*myParentElementIdField, elem), "Element is does not have " << myParentElementIdField->name() << " defined.");
  myParentElementIdField->data<stk::mesh::ReadWrite>().entity_values(elem)() = parentElemId;
}

namespace {

struct OriginatingProcParentIdChildId {
  OriginatingProcParentIdChildId(const int inOriginatingProc, const stk::mesh::EntityId inParentId, const stk::mesh::EntityId inChildId) : originatingProc(inOriginatingProc), parentId(inParentId), childId(inChildId)  {}

  int originatingProc;
  stk::mesh::EntityId parentId;
  stk::mesh::EntityId childId;
};

}

static
void pack_parent_and_child_ids_for_originating_proc(const stk::mesh::BulkData & /*mesh*/,
    const std::vector<OriginatingProcParentIdChildId> & originatingProcsParentIdChildId,
    stk::CommSparse &commSparse)
{
  std::vector<int> elemCommProcs;
  stk::pack_and_communicate(commSparse,[&]()
  {
    for (auto & originatingProcParentIdChildId : originatingProcsParentIdChildId)
    {
      commSparse.send_buffer(originatingProcParentIdChildId.originatingProc).pack(originatingProcParentIdChildId.parentId);
      commSparse.send_buffer(originatingProcParentIdChildId.originatingProc).pack(originatingProcParentIdChildId.childId);
    }
  });
}

static
void unpack_parent_and_child_id_on_originating_proc(const stk::mesh::BulkData & mesh,
    std::vector<std::pair<stk::mesh::Entity, stk::mesh::EntityId>> & parentsAndOffProcChildId,
    stk::CommSparse &commSparse)
{
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);

    while ( buffer.remaining() )
    {
      stk::mesh::EntityId parentId;
      commSparse.recv_buffer(procId).unpack(parentId);
      stk::mesh::EntityId childId;
      commSparse.recv_buffer(procId).unpack(childId);
      stk::mesh::Entity parent = mesh.get_entity(stk::topology::ELEMENT_RANK, parentId);
      STK_ThrowRequire(mesh.is_valid(parent));
      parentsAndOffProcChildId.emplace_back(parent, childId);
    }
  });
}

static void communicate_to_get_parents_with_off_proc_child(const stk::mesh::BulkData & mesh, const std::vector<OriginatingProcParentIdChildId> & originatingProcsParentIdChildId, std::vector<std::pair<stk::mesh::Entity, stk::mesh::EntityId>> & parentsAndOffProcChildId)
{
  stk::CommSparse commSparse(mesh.parallel());
  pack_parent_and_child_ids_for_originating_proc(mesh, originatingProcsParentIdChildId, commSparse);
  unpack_parent_and_child_id_on_originating_proc(mesh, parentsAndOffProcChildId, commSparse);
}

void Refinement::fill_parents_and_children_and_parents_with_off_proc_child(std::vector<stk::mesh::Entity> & parents, std::vector<stk::mesh::Entity> & children, std::vector<ParentAndChildId> & parentsAndOffProcChildId) const
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  parents.clear();
  children.clear();
  parentsAndOffProcChildId.clear();
  std::vector<OriginatingProcParentIdChildId> originatingProcsParentIdChildId;

  for (auto && bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, myMeta.locally_owned_part()))
  {
    for (auto && elem : *bucket)
    {
      const stk::mesh::EntityId parentId = get_parent_id(elem);
      if (stk::mesh::InvalidEntityId != parentId)
      {
        const stk::mesh::Entity parent = myMeta.mesh_bulk_data().get_entity(stk::topology::ELEMENT_RANK, parentId);
        if (mesh.is_valid(parent) && mesh.bucket(parent).owned())
        {
          children.push_back(elem);
          parents.push_back(parent);
        }
        else
        {
          children.push_back(elem);
          originatingProcsParentIdChildId.emplace_back(get_originating_processor_for_parent_element(elem), parentId, mesh.identifier(elem));
        }
      }
    }
  }

  communicate_to_get_parents_with_off_proc_child(mesh, originatingProcsParentIdChildId, parentsAndOffProcChildId);

  for (auto && parentAndChildId : parentsAndOffProcChildId)
    parents.push_back(parentAndChildId.first);

  stk::util::sort_and_unique(parents);
}

void Refinement::restore_parent_and_child_element_parts(const std::vector<stk::mesh::Entity> & parents, const std::vector<stk::mesh::Entity> & children)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  const stk::mesh::PartVector childAddParts{&child_part()};
  const stk::mesh::PartVector childRemoveParts;
  mesh.batch_change_entity_parts(children, childAddParts, childRemoveParts);

  const stk::mesh::PartVector parentAddParts{&parent_part()};
  stk::mesh::PartVector parentRemoveParts;
  if (myActivePart)
    parentRemoveParts.push_back(myActivePart);

  mesh.batch_change_entity_parts(parents, parentAddParts, parentRemoveParts);
}

void Refinement::add_child_to_parent(const stk::mesh::EntityId childId, const stk::mesh::Entity parent)
{
  const unsigned numChildWhenFullyRefined = get_num_children_when_fully_refined(parent);
  stk::mesh::Field<uint64_t> & childElementIdsField = get_child_element_ids_field_with_data(numChildWhenFullyRefined, parent);
  auto childElementIdsFieldData = childElementIdsField.data<stk::mesh::ReadWrite>();
  auto childElemIdsData = childElementIdsFieldData.entity_values(parent);

  unsigned iChild = 0;
  while(iChild<numChildWhenFullyRefined && childElemIdsData(stk::mesh::ScalarIdx(iChild)) != stk::mesh::InvalidEntityId)
    ++iChild;

  STK_ThrowRequireMsg(iChild < numChildWhenFullyRefined, "Logic error when assigning child id for parent element.");

  childElemIdsData(stk::mesh::ScalarIdx(iChild)) = childId;
}

void Refinement::parallel_sync_child_element_ids_fields()
{
  std::vector< const stk::mesh::FieldBase *> syncFields;
  if (myChildElementIds4Field)
    syncFields.push_back(myChildElementIds4Field);
  if (myChildElementIds8Field)
    syncFields.push_back(myChildElementIds8Field);
  stk::mesh::communicate_field_data(myMeta.mesh_bulk_data(), syncFields);
}

void Refinement::restore_child_element_ids_field(const std::vector<ParentAndChildId> & parentsAndOffProcChildId)
{
  stk::mesh::BulkData & mesh = myMeta.mesh_bulk_data();

  for (auto && bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, myMeta.locally_owned_part() & parent_part()))
  {
    const unsigned numChildWhenFullyRefined = get_num_children_when_fully_refined(bucket->topology());
    stk::mesh::Field<uint64_t> & childElementIdsField = get_child_element_ids_field_with_data(numChildWhenFullyRefined, *bucket);
    auto childElementIdsFieldData = childElementIdsField.data<stk::mesh::ReadWrite>();
    auto childElemIds = childElementIdsFieldData.bucket_values(*bucket);
    for (stk::mesh::EntityIdx i : bucket->entities())
      for (unsigned iChild=0; iChild<numChildWhenFullyRefined; ++iChild)
        childElemIds(i, stk::mesh::ScalarIdx(iChild)) = stk::mesh::InvalidEntityId;
  }

  for (auto && bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, myMeta.locally_owned_part() & child_part()))
  {
    for (auto && child : *bucket)
    {
      stk::mesh::Entity parent = get_parent(child);
      if (mesh.is_valid(parent) && mesh.bucket(parent).owned())
      {
        add_child_to_parent(mesh.identifier(child), parent);
      }
    }
  }

  for (auto & parentAndOffProcChildId : parentsAndOffProcChildId)
    add_child_to_parent(parentAndOffProcChildId.second, parentAndOffProcChildId.first);

  parallel_sync_child_element_ids_fields();
}

void Refinement::restore_after_restart()
{
  std::vector<stk::mesh::Entity> parents;
  std::vector<stk::mesh::Entity> children;
  std::vector<ParentAndChildId> parentsAndOffProcChildId;

  fill_parents_and_children_and_parents_with_off_proc_child(parents, children, parentsAndOffProcChildId);

  restore_parent_and_child_element_parts(parents, children);

  restore_child_element_ids_field(parentsAndOffProcChildId);
}

}

