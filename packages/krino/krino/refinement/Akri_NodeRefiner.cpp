#include <Akri_MeshConnectivity.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_NodeRefiner.hpp>

#include <stk_util/parallel/CommSparse.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Relation.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <Akri_ChildNodeCreator.hpp>
#include <Akri_Edge.hpp>
#include <Akri_EntityIdPool.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_TransitionElementEdgeMarker.hpp>

namespace krino {

size_t NodeRefiner::get_num_edges_to_refine() const
{
  return myRefinedEdgesToChildNodes.size();
}

void NodeRefiner::assign_refined_edge_node_parent_ids(const stk::mesh::BulkData & mesh, FieldRef refinedEdgeNodeParentIdsField) const
{
  for (auto && myRefinedEdgeToChildNodes : myRefinedEdgesToChildNodes)
  {
    const auto & edgeNodes = get_edge_nodes(myRefinedEdgeToChildNodes.first);
    const stk::mesh::Entity refinedEdgeNode = myRefinedEdgeToChildNodes.second;
    auto refinedEdgeNodeParentIds = refinedEdgeNodeParentIdsField.data<uint64_t, stk::mesh::ReadWrite>().entity_values(refinedEdgeNode);
    refinedEdgeNodeParentIds(stk::mesh::ScalarIdx(0)) = mesh.identifier(edgeNodes[0]);
    refinedEdgeNodeParentIds(stk::mesh::ScalarIdx(1)) = mesh.identifier(edgeNodes[1]);
  }
}

static void create_refined_edge_or_midedge_nodes(stk::mesh::BulkData & mesh,
    typename NodeRefiner::EdgeToNodeMap & edgesToChildNodes,
    const stk::mesh::PartVector & nodePartsToAdd,
    const bool assert32Bit,
    const bool force64Bit)
{
  const size_t numEdgesNeedingChildNode = edgesToChildNodes.size();
  std::vector<std::array<stk::mesh::Entity,2>> edgesParentNodes;
  std::vector<ChildNodeRequest> childNodeRequests;

  edgesParentNodes.reserve(numEdgesNeedingChildNode);
  childNodeRequests.reserve(numEdgesNeedingChildNode);
  for (auto && edgeToChildNodes : edgesToChildNodes)
  {
    // Edges from an earlier round of the same adaptation already have their nodes.
    if (mesh.is_valid(edgeToChildNodes.second)) continue;
    edgesParentNodes.emplace_back(get_edge_nodes(edgeToChildNodes.first));
    std::array<stk::mesh::Entity,2> & edgeParentNodes = edgesParentNodes.back();
    childNodeRequests.emplace_back(std::vector<stk::mesh::Entity*>{&(edgeParentNodes[0]), &(edgeParentNodes[1])}, &(edgeToChildNodes.second));
  }

  auto generate_new_ids = [&](stk::topology::rank_t entityRank, size_t numIdsNeeded, std::vector<stk::mesh::EntityId>& requestedIds)
  {
     EntityIdPool::generate_new_ids(mesh, entityRank, numIdsNeeded, requestedIds, assert32Bit, force64Bit);
  };

  batch_create_child_nodes(mesh, childNodeRequests, nodePartsToAdd, generate_new_ids);
}

static stk::mesh::Entity get_existing_edge_midnode(const stk::mesh::BulkData & mesh, const Edge & edge)
{
  const std::array<stk::mesh::Entity,2> edgeNodes = get_edge_nodes(edge);
  const stk::mesh::Entity elemWithEdge = find_any_element_using_edge(mesh, edgeNodes);
  STK_ThrowAssert(mesh.is_valid(elemWithEdge));
  return find_edge_midnode(mesh, edgeNodes, elemWithEdge);
}

static
void fill_refined_edge_nodes_from_existing_midedge_nodes_and_apply_parts(stk::mesh::BulkData & mesh,
    typename NodeRefiner::RefinedEdgeMap & edgesToChildNodes,
    const stk::mesh::PartVector & refinedEdgeNodeParts)
{
  std::vector<stk::mesh::Entity> midNodesBecomingRefinedNodes;
  midNodesBecomingRefinedNodes.reserve(edgesToChildNodes.size());
  for (auto && edgeToChildNodes : edgesToChildNodes)
  {
    const stk::mesh::Entity existingMidNode = get_existing_edge_midnode(mesh,edgeToChildNodes.first);
    STK_ThrowAssert(mesh.is_valid(existingMidNode));
    edgeToChildNodes.second = existingMidNode;

    if (mesh.bucket(existingMidNode).owned())
      midNodesBecomingRefinedNodes.push_back(existingMidNode);
  }

  mesh.change_entity_parts(midNodesBecomingRefinedNodes, refinedEdgeNodeParts);
}

void NodeRefiner::create_refined_edge_nodes(stk::mesh::BulkData & mesh, const stk::mesh::PartVector & refinedEdgeNodeParts, const bool useExistingEdgeMidNodes)
{
  if (useExistingEdgeMidNodes)
  {
    fill_refined_edge_nodes_from_existing_midedge_nodes_and_apply_parts(mesh, myRefinedEdgesToChildNodes, refinedEdgeNodeParts);
  }
  else
  {
    create_refined_edge_or_midedge_nodes(mesh, myRefinedEdgesToChildNodes, refinedEdgeNodeParts, myAssert32Bit, myForce64Bit);
  }
}

void NodeRefiner::create_edge_midnodes(stk::mesh::BulkData & mesh, const stk::mesh::PartVector & refinedEdgeMidNodeParts)
{
  create_refined_edge_or_midedge_nodes(mesh, myRefinedEdgesToMidNodes, refinedEdgeMidNodeParts, myAssert32Bit, myForce64Bit);
}

void NodeRefiner::create_refined_element_centroid_nodes(stk::mesh::BulkData & mesh, const stk::mesh::PartVector & refinedElemCentroidNodeParts)
{
  if(stk::is_true_on_all_procs(mesh.parallel(), myRefinedElementsToChildNodes.empty()))
    return;

  std::sort(myRefinedElementsToChildNodes.begin(), myRefinedElementsToChildNodes.end());

  const size_t numElementsToRefine = myRefinedElementsToChildNodes.size();

  std::vector<stk::mesh::EntityId> newNodeIds;
  EntityIdPool::generate_new_ids(mesh, stk::topology::NODE_RANK, numElementsToRefine, newNodeIds, myAssert32Bit, myForce64Bit);

  for (size_t i=0; i<numElementsToRefine; ++i)
  {
    myRefinedElementsToChildNodes[i].second = mesh.declare_node(newNodeIds[i], refinedElemCentroidNodeParts);
  }
}

void NodeRefiner::assign_refined_quad_face_node_parent_ids(const stk::mesh::BulkData & mesh, FieldRef refinedQuadFaceNodeParentIdsField) const
{
  for (auto && refinedQuadFaceToChildNodes : myRefinedQuadFacesToChildNodes)
  {
    const auto & quadFaceNodes = get_quad_face_nodes_sorted_by_id(refinedQuadFaceToChildNodes.first);
    const stk::mesh::Entity refinedQuadFaceNode = refinedQuadFaceToChildNodes.second;
    auto refinedQuadFaceNodeParentIds = refinedQuadFaceNodeParentIdsField.data<uint64_t, stk::mesh::ReadWrite>().entity_values(refinedQuadFaceNode);
    refinedQuadFaceNodeParentIds(stk::mesh::ScalarIdx(0)) = mesh.identifier(quadFaceNodes[0]);
    refinedQuadFaceNodeParentIds(stk::mesh::ScalarIdx(1)) = mesh.identifier(quadFaceNodes[1]);
    refinedQuadFaceNodeParentIds(stk::mesh::ScalarIdx(2)) = mesh.identifier(quadFaceNodes[2]);
    refinedQuadFaceNodeParentIds(stk::mesh::ScalarIdx(3)) = mesh.identifier(quadFaceNodes[3]);
  }
}

void NodeRefiner::create_refined_quad_face_nodes(stk::mesh::BulkData & mesh, const stk::mesh::PartVector & refinedQuadFaceNodeParts)
{
  if(stk::is_true_on_all_procs(mesh.parallel(), myRefinedQuadFacesToChildNodes.empty()))
    return;

  const size_t numQuadFacesToRefine = myRefinedQuadFacesToChildNodes.size();
  std::vector<std::array<stk::mesh::Entity,4>> quadFacesParentNodes;
  quadFacesParentNodes.reserve(numQuadFacesToRefine);
  std::vector<ChildNodeRequest> childNodeRequests;
  childNodeRequests.reserve(numQuadFacesToRefine);
  for (auto && refinedQuadFaceToChildNodes : myRefinedQuadFacesToChildNodes)
  {
    quadFacesParentNodes.emplace_back(get_quad_face_nodes_sorted_by_id(refinedQuadFaceToChildNodes.first));
    auto & quadFaceParentNodes = quadFacesParentNodes.back();
    childNodeRequests.emplace_back(std::vector<stk::mesh::Entity*>{&(quadFaceParentNodes[0]), &(quadFaceParentNodes[1]), &(quadFaceParentNodes[2]), &(quadFaceParentNodes[3])}, &(refinedQuadFaceToChildNodes.second));
  }

  auto generate_new_ids = [&](stk::topology::rank_t entityRank, size_t numIdsNeeded, std::vector<stk::mesh::EntityId>& requestedIds)
  {
     EntityIdPool::generate_new_ids(mesh, entityRank, numIdsNeeded, requestedIds, myAssert32Bit, myForce64Bit);
  };

  batch_create_child_nodes(mesh, childNodeRequests, refinedQuadFaceNodeParts, generate_new_ids);
}

stk::mesh::Entity NodeRefiner::get_edge_child_node(const Edge edge) const
{
  const auto iter = myRefinedEdgesToChildNodes.find(edge);
  if (iter != myRefinedEdgesToChildNodes.end())
    return iter->second;
  return stk::mesh::Entity();
}

stk::mesh::Entity NodeRefiner::get_edge_midnode(const Edge edge) const
{
  const auto iter = myRefinedEdgesToMidNodes.find(edge);
  if (iter != myRefinedEdgesToMidNodes.end())
    return iter->second;
  return stk::mesh::Entity();
}

stk::mesh::Entity NodeRefiner::get_element_centroid_child_node(const stk::mesh::Entity elem) const
{
  auto lb_cmp = [](const std::pair<stk::mesh::Entity,stk::mesh::Entity> & elemAndNode, stk::mesh::Entity searchElem) { return elemAndNode.first < searchElem; };
  const auto iter = std::lower_bound(myRefinedElementsToChildNodes.begin(), myRefinedElementsToChildNodes.end(), elem, lb_cmp);
  if (iter != myRefinedElementsToChildNodes.end())
    return iter->second;
  return stk::mesh::Entity();
}

stk::mesh::Entity NodeRefiner::get_element_child_face_node(const QuadFace quadFace) const
{
  const auto iter = myRefinedQuadFacesToChildNodes.find(quadFace);
  if (iter != myRefinedQuadFacesToChildNodes.end())
    return iter->second;
  return stk::mesh::Entity();
}

std::vector<stk::mesh::Entity> NodeRefiner::get_element_child_face_nodes(const stk::mesh::BulkData & mesh, const stk::mesh::Entity elem) const
{
  const stk::topology elemTopology = mesh.bucket(elem).topology();
  STK_ThrowAssert(elemTopology == stk::topology::HEXAHEDRON_8);
  const stk::mesh::Entity* elemNodes = mesh.begin_nodes(elem);

  constexpr unsigned numSides = 6;
  constexpr unsigned nodesPerSide = 4;
  std::array<stk::mesh::Entity,nodesPerSide> elemSideNodes;

  std::vector<stk::mesh::Entity> childFaceNodes;
  childFaceNodes.reserve(numSides);
  for (unsigned iSide=0; iSide<numSides; ++iSide)
  {
    elemTopology.side_nodes(elemNodes, iSide, elemSideNodes.data());
    const QuadFace quadFace = quad_face_from_unordered_nodes(mesh, elemSideNodes);
    childFaceNodes.push_back(get_element_child_face_node(quadFace));
  }

  return childFaceNodes;
}

static void prolong_child_node(const stk::mesh::BulkData & mesh, const stk::mesh::Entity childNode, const stk::mesh::Entity * parentNodeBeg, const stk::mesh::Entity * parentNodeEnd)
{
  const stk::mesh::FieldVector & allFields = mesh.mesh_meta_data().get_fields();
  for ( auto && stkField : allFields )
  {
    const FieldRef field(stkField);

    if( field.entity_rank() == stk::topology::NODE_RANK && field.type_is<double>() )
    {
      if (has_field_data(field, childNode))
      {
        auto fieldData = field.data<double, stk::mesh::ReadWrite>();
        auto childNodeVals = fieldData.entity_values(childNode);
        const int fieldLength = childNodeVals.num_scalars();
        for (stk::mesh::ScalarIdx i(0); i < fieldLength; ++i)
          childNodeVals(i) = 0.;

        const StkMeshEntities parentNodes{parentNodeBeg, parentNodeEnd};
        for (auto parentNode : parentNodes)
        {
          STK_ThrowAssertMsg(has_field_data(field, parentNode), "Child node has field " << field.name() << " but the parent node " << mesh.identifier(parentNode) << " does not.");
          auto parentNodeVals = fieldData.entity_values(parentNode);
          for (stk::mesh::ScalarIdx i(0); i < fieldLength; ++i)
            childNodeVals(i) += parentNodeVals(i)/parentNodes.size();
        }
      }
    }
  }
}

void NodeRefiner::prolong_refined_nodes_and_edge_midnodes(const stk::mesh::BulkData & mesh) const
{
  auto prolongFunction = [&mesh](const stk::mesh::Entity childNode, const stk::mesh::Entity * parentNodeBeg, const stk::mesh::Entity * parentNodeEnd)
  {
    prolong_child_node(mesh, childNode, parentNodeBeg, parentNodeEnd);
  };

  for_each_refined_node_and_edge_midnode(mesh, prolongFunction);

  const stk::mesh::FieldVector & allFields = mesh.mesh_meta_data().get_fields();
  const std::vector<const stk::mesh::FieldBase *> constFields(allFields.begin(), allFields.end());
  stk::mesh::communicate_field_data(mesh, constFields);
}

size_t NodeRefiner::num_refined_nodes_and_edge_midnodes() const
{
  return ((!myRefinedEdgesToMidNodes.empty()) ? myRefinedEdgesToMidNodes.size() : myRefinedEdgesToChildNodes.size()) +
      myRefinedElementsToChildNodes.size() +
      myRefinedQuadFacesToChildNodes.size();
}

void NodeRefiner::for_each_refined_node_and_edge_midnode(const stk::mesh::BulkData & mesh, const UnaryForChildNodeAndParents & unary) const
{
  if (!myRefinedEdgesToMidNodes.empty())
  {
    for (auto && refinedEdgeToMidNodes : myRefinedEdgesToMidNodes)
    {
      const std::array<stk::mesh::Entity, 2> edgeNodes = get_edge_nodes(refinedEdgeToMidNodes.first);
      unary(refinedEdgeToMidNodes.second, edgeNodes.data(), edgeNodes.data()+2);
    }
  }
  else
  {
    for (auto && refinedEdgeToChildNodes : myRefinedEdgesToChildNodes)
    {
      const std::array<stk::mesh::Entity, 2> edgeNodes = get_edge_nodes(refinedEdgeToChildNodes.first);
      unary(refinedEdgeToChildNodes.second, edgeNodes.data(), edgeNodes.data()+2);
    }
  }

  for (auto & refinedElementToChildNodes : myRefinedElementsToChildNodes)
  {
    const stk::mesh::Entity elem = refinedElementToChildNodes.first;
    unary(refinedElementToChildNodes.second, mesh.begin_nodes(elem), mesh.end_nodes(elem));
  }

  for (auto & refinedQuadFacesToChildNodes : myRefinedQuadFacesToChildNodes)
  {
    const std::array<stk::mesh::Entity, 4> quadFaceNodes = get_quad_face_nodes_sorted_by_id(refinedQuadFacesToChildNodes.first);
    unary(refinedQuadFacesToChildNodes.second, quadFaceNodes.data(), quadFaceNodes.data()+4);
  }
}

static
void pack_shared_edges_to_refine(const std::vector<std::pair<std::array<stk::mesh::EntityKey,2>,std::vector<int>>> & edgesNodeKeysAndSharingProcs,
    stk::CommSparse &commSparse)
{
  stk::pack_and_communicate(commSparse,[&]()
  {
    for (const auto & [edgeNodeKeys, sharingProcs] : edgesNodeKeysAndSharingProcs)
    {
      for (auto&& procId : sharingProcs)
      {
        if (procId != commSparse.parallel_rank())
        {
          commSparse.send_buffer(procId).pack(edgeNodeKeys[0]);
          commSparse.send_buffer(procId).pack(edgeNodeKeys[1]);
        }
      }
    }
  });
}

static bool have_locally_owned_element_using_edge_nodes(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node0, const stk::mesh::Entity node1, std::vector<stk::mesh::Entity> & workspaceForEdgeElems)
{
  stk::mesh::get_entities_through_relations(mesh, stk::mesh::EntityVector{node0, node1}, stk::topology::ELEMENT_RANK, workspaceForEdgeElems);
  for (auto & elem : workspaceForEdgeElems)
    if (mesh.bucket(elem).owned())
      return true;
  return false;
}

static
void unpack_shared_edges_to_refine_if_there_is_a_locally_owned_element_using_edge(const stk::mesh::BulkData & mesh,
    typename NodeRefiner::RefinedEdgeMap & edgesToRefine,
    stk::CommSparse &commSparse)
{
  std::vector<stk::mesh::Entity> workspaceForEdgeElems;
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);

    while ( buffer.remaining() )
    {
      std::array<stk::mesh::EntityKey,2> edgeNodeKeys;
      commSparse.recv_buffer(procId).unpack(edgeNodeKeys[0]);
      commSparse.recv_buffer(procId).unpack(edgeNodeKeys[1]);
      stk::mesh::Entity node0 = mesh.get_entity(edgeNodeKeys[0]);
      if (mesh.is_valid(node0))
      {
        stk::mesh::Entity node1 = mesh.get_entity(edgeNodeKeys[1]);
        if (mesh.is_valid(node1) && have_locally_owned_element_using_edge_nodes(mesh, node0, node1, workspaceForEdgeElems))
          edgesToRefine.emplace(edge_from_edge_nodes(mesh, node0, node1), stk::mesh::Entity::InvalidEntity);
      }
    }
  });
}

static void fill_procs_that_might_own_elements_using_edge(const stk::mesh::BulkData & mesh, const std::array<stk::mesh::Entity,2> & edgeNodes, std::vector<int> & procsThatMightOwnElementsUsingEdge)
{
  mesh.shared_procs_intersection({edgeNodes[0], edgeNodes[1]}, procsThatMightOwnElementsUsingEdge);
}

static
std::vector<std::pair<std::array<stk::mesh::EntityKey,2>,std::vector<int>>> get_shared_edges_and_sharing_procs(const stk::mesh::BulkData & mesh, const typename NodeRefiner::RefinedEdgeMap & edgesToRefine)
{
  std::vector<int> sharingProcs;
  std::vector<std::pair<std::array<stk::mesh::EntityKey,2>,std::vector<int>>> edgesNodeKeysAndSharingProcs;

  for (auto && edgeToRefine : edgesToRefine)
  {
    const Edge edge = edgeToRefine.first;
    const std::array<stk::mesh::Entity,2> edgeNodes = get_edge_nodes(edge);
    if (mesh.bucket(edgeNodes[0]).shared() && mesh.bucket(edgeNodes[1]).shared())
    {
      fill_procs_that_might_own_elements_using_edge(mesh, edgeNodes, sharingProcs);
      edgesNodeKeysAndSharingProcs.emplace_back(std::array<stk::mesh::EntityKey,2>{mesh.entity_key(edgeNodes[0]), mesh.entity_key(edgeNodes[1])}, sharingProcs);
    }
  }
  return edgesNodeKeysAndSharingProcs;
}

void NodeRefiner::sync_shared_edges_from_other_procs_to_refine(const stk::mesh::BulkData & mesh)
{
  if (mesh.parallel_size() < 2) return;

  const auto edgesNodeKeysAndSharingProcs = get_shared_edges_and_sharing_procs(mesh, myRefinedEdgesToChildNodes);

  stk::CommSparse commSparse(mesh.parallel());
  pack_shared_edges_to_refine(edgesNodeKeysAndSharingProcs, commSparse);
  unpack_shared_edges_to_refine_if_there_is_a_locally_owned_element_using_edge(mesh, myRefinedEdgesToChildNodes, commSparse);
}

void NodeRefiner::clear_entities_to_refine()
{
  myRefinedEdgesToChildNodes.clear();
  myRefinedElementsToChildNodes.clear();
  myRefinedQuadFacesToChildNodes.clear();
  myRefinedEdgesToMidNodes.clear();
}

bool NodeRefiner::mark_edge_for_refinement(const Edge & edge)
{
  auto result = myRefinedEdgesToChildNodes.emplace(edge, stk::mesh::Entity::InvalidEntity);
  return result.second;
}

bool NodeRefiner::mark_edge_as_needing_midnode(const Edge & edge)
{
  auto result = myRefinedEdgesToMidNodes.emplace(edge, stk::mesh::Entity::InvalidEntity);
  return result.second;
}

bool NodeRefiner::mark_quad_face_for_refinement(const QuadFace & quadFace)
{
  auto result = myRefinedQuadFacesToChildNodes.emplace(quadFace, stk::mesh::Entity::InvalidEntity);
  return result.second;
}

bool NodeRefiner::is_edge_marked_for_refinement(const Edge & edge) const
{
  return myRefinedEdgesToChildNodes.end() != myRefinedEdgesToChildNodes.find(edge);
}

void NodeRefiner::mark_element_with_child_centroid_node_for_refinement(const stk::mesh::Entity & elem)
{
  myRefinedElementsToChildNodes.emplace_back(elem, stk::mesh::Entity::InvalidEntity);
}


}
