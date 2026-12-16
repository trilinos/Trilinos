#include <Akri_DetermineNodeSign.hpp>

#include <algorithm>
#include <sstream>

#include <Akri_DiagWriter.hpp>
#include <Akri_Edge.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_MeshConnectivity.hpp>
#include <Akri_MeshDebug.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_Sign.hpp>
#include <Akri_Surface.hpp>

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Relation.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <stk_util/parallel/CommSparse.hpp>

namespace krino {

using NodeToSignMap = std::map<stk::mesh::Entity, int8_t>;

// Opposite signs met while seeding or filling the node signs of a surface, recorded where they are met rather
// than thrown there, so that every processor finishes the filling (which is collective) and then they are
// reported on every processor together.
class NodeSignConflicts
{
public:
  void add(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node, const char * what, const int givenSign, const int newSign)
  {
    if (myNumConflicts++ < maxNumToDescribe)
    {
      const FieldRef coords(mesh.mesh_meta_data().coordinate_field());
      myDescriptions << "\n  " << what << " of node " << mesh.identifier(node) << " at "
                     << get_vector_field(mesh, coords, node, mesh.mesh_meta_data().spatial_dimension()) << ": "
                     << givenSign << " then " << newSign;
    }
  }

  void throw_on_every_processor_if_any(const stk::mesh::BulkData & mesh, const unsigned surfIndex) const
  {
    const bool haveConflicts = myNumConflicts > 0;
    if (haveConflicts)
      krinolog << "Conflicting node signs of surface " << surfIndex << " at " << myNumConflicts << " nodes on this processor:"
               << myDescriptions.str() << stk::diag::dendl;
    STK_ThrowRequireMsg(!stk::is_true_on_any_proc(mesh.parallel(), haveConflicts),
        "Opposite node signs of surface " << surfIndex << " met while filling them from the edges crossing it (an edge "
        << "crossing it was not found?); see the log." << myDescriptions.str());
  }

private:
  static constexpr unsigned maxNumToDescribe = 10;
  unsigned myNumConflicts = 0;
  std::ostringstream myDescriptions;
};

static
void pack_shared_nodes_and_signs(const stk::mesh::BulkData & mesh,
    const NodeToSignMap & nodesToSign,
    stk::CommSparse &commSparse)
{
  std::vector<int> commSharedProcs;
  stk::pack_and_communicate(commSparse,[&]()
  {
    for (auto & [node, sign] : nodesToSign)
    {
      if (mesh.bucket(node).shared())
      {
        mesh.comm_shared_procs(node, commSharedProcs);
        for (int procId : commSharedProcs)
        {
          if (procId != commSparse.parallel_rank())
          {
            commSparse.send_buffer(procId).pack(mesh.identifier(node));
            commSparse.send_buffer(procId).pack(sign);
          }
        }
      }
    }
  });
}

static
void unpack_shared_nodes_and_signs(const stk::mesh::BulkData & mesh,
    std::vector<std::pair<stk::mesh::Entity,int8_t>> & receivedNodesAndSigns,
    stk::CommSparse &commSparse)
{
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);

    while ( buffer.remaining() )
    {
      stk::mesh::EntityId elemId;
      commSparse.recv_buffer(procId).unpack(elemId);
      stk::mesh::Entity node = mesh.get_entity(stk::topology::NODE_RANK, elemId);
      STK_ThrowRequire(mesh.is_valid(node));
      int8_t sign = 0;
      commSparse.recv_buffer(procId).unpack(sign);
      receivedNodesAndSigns.push_back(std::make_pair(node, sign));
    }
  });
}

static void insert_remote_node_and_sign(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node, const int8_t sign, NodeToSignMap & nodesToSign, NodeSignConflicts & conflicts)
{
  STK_ThrowAssert(sign == -1 || sign == 1);
  auto iter = nodesToSign.lower_bound(node);
  if (iter == nodesToSign.end() || iter->first != node)
    nodesToSign.emplace_hint(iter, node, sign);
  else if (sign != iter->second)
    conflicts.add(mesh, node, "sign received for shared node", iter->second, sign);
}

static void communicate_nodes_and_signs(const stk::mesh::BulkData & mesh, NodeToSignMap & nodesToSign, NodeSignConflicts & conflicts)
{
  if (mesh.parallel_size() == 1)
    return;

  stk::CommSparse commSparse(mesh.parallel());

  pack_shared_nodes_and_signs(mesh, nodesToSign, commSparse);

  std::vector<std::pair<stk::mesh::Entity,int8_t>> receivedNodesAndSigns;
  unpack_shared_nodes_and_signs(mesh, receivedNodesAndSigns, commSparse);

  for (auto & [node, sign] : receivedNodesAndSigns)
    insert_remote_node_and_sign(mesh, node, sign, nodesToSign, conflicts);
}

static bool can_surface_compute_node_sign_anywhere(const Surface & surface)
{
  return !surface.truncated_distance_may_have_wrong_sign();
}

static NodeToSignsMap initialize_node_signs(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector, const size_t numSurfaces)
{
  stk::mesh::Selector nodeSelector = elementSelector & (mesh.mesh_meta_data().locally_owned_part() | mesh.mesh_meta_data().globally_shared_part());
  const std::vector<int8_t> initVals(numSurfaces, -3);
  NodeToSignsMap nodesToSigns;
  for(const auto & bucketPtr : mesh.get_buckets(stk::topology::NODE_RANK, nodeSelector))
    for (const auto & node : *bucketPtr)
      nodesToSigns[node] = initVals;
  return nodesToSigns;
}

static void assign_initial_node_sign(const stk::mesh::BulkData & mesh, const unsigned surfIndex, const stk::mesh::Entity node, const int8_t sign, NodeToSignMap & nodesToSign, NodeToSignsMap & nodesToAllSigns, NodeSignConflicts & conflicts)
{
  STK_ThrowAssert(sign == -1 || sign == 0 || sign == 1);
  int8_t & nodeSign = nodesToAllSigns.at(node)[surfIndex];

  if (nodeSign != 0)
  {
    const int8_t initialSign = 2*sign; // 0, -2, or 2
    if (nodeSign != -3 && nodeSign != initialSign)
    {
      conflicts.add(mesh, node, "initial sign", nodeSign / 2, sign);
      return;
    }
    nodeSign = initialSign;

    if (sign != 0)
      nodesToSign[node] = sign;
  }
}

static void assign_node_sign_and_append_if_new(const stk::mesh::BulkData & mesh, const unsigned surfIndex, const stk::mesh::Entity node, const int8_t sign, NodeToSignMap & nodesToSign, NodeToSignsMap & nodesToAllSigns, NodeSignConflicts & conflicts)
{
  STK_ThrowAssert(sign == -1 || sign == 1);
  int8_t & nodeSign = nodesToAllSigns.at(node)[surfIndex];

  const bool hasInterfaceSign = nodeSign == 0 || nodeSign == -2 || nodeSign == 2;
  if (hasInterfaceSign || nodeSign == sign)
    return;
  if (nodeSign != -3)
  {
    conflicts.add(mesh, node, "filled sign", nodeSign, sign);
    return;
  }
  nodesToSign[node] = sign;
  nodeSign = sign;
}

static bool is_node_snapped_to_level_set(const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    const stk::mesh::Entity node,
    const int lsIndex)
{
  const auto iter = nodesToCapturedDomains.find(node);
  if (iter == nodesToCapturedDomains.end())
    return false;
  return is_on_surface(domainInfo, iter->second, lsIndex);
}

static stk::mesh::Entity get_noninterface_node_if_all_other_nodes_of_element_are_on_interface(const stk::mesh::BulkData & mesh,
    const stk::mesh::Entity elem,
    const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    const unsigned surfIndex)
{
  stk::mesh::Entity nonInterfaceNodeOfElem;
  for (auto && elemNode : StkMeshEntities{mesh.begin_nodes(elem), mesh.end_nodes(elem)})
  {
    if (!is_node_snapped_to_level_set(domainInfo, nodesToCapturedDomains, elemNode, surfIndex))
    {
      if (nonInterfaceNodeOfElem.is_local_offset_valid())
        return stk::mesh::Entity::InvalidEntity;
      nonInterfaceNodeOfElem = elemNode;
    }
  }
  return nonInterfaceNodeOfElem;
}

static void assign_initial_node_signs_from_snapping(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    const unsigned surfIndex,
    const Surface & surface,
    NodeToSignMap & nodesToSign,
    NodeToSignsMap & nodesToAllSigns,
    NodeSignConflicts & conflicts)
{
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();

  for (auto & [node, snappedDomains] : nodesToCapturedDomains)
  {
    if ((mesh.bucket(node).owned() || mesh.bucket(node).shared()) &&
        is_on_surface(domainInfo, snappedDomains, surfIndex))
    {
      assign_initial_node_sign(mesh, surfIndex, node, 0, nodesToSign, nodesToAllSigns, conflicts);
    }
  }

  const stk::mesh::Selector ownedElemSelector = elementSelector & mesh.mesh_meta_data().locally_owned_part();
  for(const auto & bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, ownedElemSelector))
  {
    for (const auto & elem : *bucketPtr)
    {
      const stk::mesh::Entity nonInterfaceNodeOfElem = get_noninterface_node_if_all_other_nodes_of_element_are_on_interface(mesh, elem, domainInfo, nodesToCapturedDomains, surfIndex);
      if (mesh.is_valid(nonInterfaceNodeOfElem))
      {
        const int nodeSign = sign(surface.point_signed_distance(get_vector_field(mesh, coordsField, nonInterfaceNodeOfElem, dim)));
        assign_initial_node_sign(mesh, surfIndex, nonInterfaceNodeOfElem, nodeSign, nodesToSign, nodesToAllSigns, conflicts);
      }
    }
  }
}

static void assign_initial_node_signs_from_edge_intersections(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const unsigned surfIndex,
    const Surface & surface,
    NodeToSignMap & nodesToSign,
    NodeToSignsMap & nodesToAllSigns,
    NodeSignConflicts & conflicts)
{
  const double largeEdgeTolToKeepCostLow = 0.1;
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();

  const stk::mesh::Selector ownedElemSelector = elementSelector & mesh.mesh_meta_data().locally_owned_part();
  const std::vector<Edge> edges = get_edges_of_selected_elements(mesh, ownedElemSelector);
  for (auto & edge : edges)
  {
    const std::array<stk::mesh::Entity,2> & edgeNodes = get_edge_nodes(edge);
    const auto [crossingSign, position] = surface.compute_intersection_with_segment(get_vector_field(mesh, coordsField, edgeNodes[0], dim), get_vector_field(mesh, coordsField, edgeNodes[1], dim), largeEdgeTolToKeepCostLow);
    if (crossingSign != 0)
    {
      assign_initial_node_sign(mesh, surfIndex, edgeNodes[0],-crossingSign, nodesToSign, nodesToAllSigns, conflicts);
      assign_initial_node_sign(mesh, surfIndex, edgeNodes[1], crossingSign, nodesToSign, nodesToAllSigns, conflicts);
    }
  }
}

static void assign_node_signs_from_surface_distance(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    const unsigned surfIndex,
    const Surface & surface,
    NodeToSignsMap & nodesToAllSigns)
{
  NodeToSignMap nodesToSign;
  NodeSignConflicts conflicts;

  if (!nodesToCapturedDomains.empty())
    assign_initial_node_signs_from_snapping(mesh, coordsField, elementSelector, domainInfo, nodesToCapturedDomains, surfIndex, surface, nodesToSign, nodesToAllSigns, conflicts);

  // A node snapped onto the surface is on it (sign 0): the sign of its distance is only roundoff of
  // where it was snapped to, which can differ with the order of the snap's stencil nodes, and so with
  // their ids.
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  for (auto & [node, allSigns] : nodesToAllSigns)
    if (is_entity_selected(mesh, elementSelector, node) &&
        !is_node_snapped_to_level_set(domainInfo, nodesToCapturedDomains, node, surfIndex))
      allSigns[surfIndex] = sign(surface.point_signed_distance(get_vector_field(mesh, coordsField, node, dim)));

  conflicts.throw_on_every_processor_if_any(mesh, surfIndex);
}

static void get_initial_node_signs_from_snapped_nodes_and_edge_intersections(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    const unsigned surfIndex,
    const Surface & surface,
    NodeToSignMap & nodesToSign,
    NodeToSignsMap & nodesToAllSigns,
    NodeSignConflicts & conflicts)
{
  nodesToSign.clear();

  if (!nodesToCapturedDomains.empty())
    assign_initial_node_signs_from_snapping(mesh, coordsField, elementSelector, domainInfo, nodesToCapturedDomains, surfIndex, surface, nodesToSign, nodesToAllSigns, conflicts);

  assign_initial_node_signs_from_edge_intersections(mesh, coordsField, elementSelector, surfIndex, surface, nodesToSign, nodesToAllSigns, conflicts);
}

static stk::mesh::Entity first_selected_entity(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & entitySelector, const stk::mesh::EntityRank entityRank)
{
  for(const auto & bucketPtr : mesh.get_buckets(stk::topology::NODE_RANK, entitySelector))
    for (const auto & entity : *bucketPtr)
      return entity;
  return stk::mesh::Entity::InvalidEntity;
}

static int get_sign_of_first_node(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const Surface & surface)
{
  stk::mesh::Entity firstNode = first_selected_entity(mesh, elementSelector, stk::topology::NODE_RANK);

  int nodeSign = 0;
  if (mesh.is_valid(firstNode))
  {
    const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
    nodeSign = sign(surface.point_signed_distance(get_vector_field(mesh, coordsField, firstNode, dim)));
  }

  int minNodeSign = nodeSign;
  stk::all_reduce_min(mesh.parallel(), &nodeSign, &minNodeSign, 1);
  int maxNodeSign = nodeSign;
  stk::all_reduce_max(mesh.parallel(), &nodeSign, &maxNodeSign, 1);

  STK_ThrowRequireMsg(!(minNodeSign == -1 && maxNodeSign == 1), "Disagreement on node sign in parallel.");
  if (minNodeSign == -1)
    return -1;
  STK_ThrowRequireMsg(maxNodeSign == 1, "Did not get a valid node sign in parallel.");
  return 1;
}

static void assign_all_nodes_the_sign_of_first_node(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const unsigned surfIndex,
    const Surface & surface,
    NodeToSignsMap & nodesToAllSigns)
{
  const int nodeSign = get_sign_of_first_node(mesh, coordsField, elementSelector, surface);

  for (auto & [node, allSigns] : nodesToAllSigns)
    if (is_entity_selected(mesh, elementSelector, node))
      allSigns[surfIndex] = nodeSign;
}

static void fill_neighbor_nodes_of_selected_elements(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node, const stk::mesh::Selector & elementSelector, std::vector<stk::mesh::Entity> & neighbors)
{
  //NOTE: This is for simplex elements
  const unsigned numVertexNodes = mesh.mesh_meta_data().spatial_dimension() + 1;
  neighbors.clear();
  for (auto && elem : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
    if (is_entity_selected(mesh, elementSelector, elem))
      for (auto && elemNode : StkMeshEntities{mesh.begin_nodes(elem), mesh.begin_nodes(elem)+numVertexNodes})
        if (elemNode != node && (mesh.bucket(node).owned() || mesh.bucket(node).shared()))
          neighbors.push_back(elemNode);
  stk::util::sort_and_unique(neighbors);
}

static void assign_nodes_on_either_side_of_surface(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const unsigned surfIndex,
    NodeToSignMap & nodesToSign,
    NodeToSignsMap & nodesToAllSigns,
    NodeSignConflicts & conflicts)
{
  std::vector<stk::mesh::Entity> nodeNbrs;
  const stk::mesh::Selector ownedElemSelector = elementSelector & mesh.mesh_meta_data().locally_owned_part();

  while (stk::is_true_on_any_proc(mesh.parallel(), !nodesToSign.empty()))
  {
    communicate_nodes_and_signs(mesh, nodesToSign, conflicts);
    // A sign from another processor, of a node shared with it, is this processor's too, though none of this
    // processor's selected elements may have the node to fill it from.
    for (auto & [node, sign] : nodesToSign)
    {
      const auto iter = nodesToAllSigns.find(node);
      if (iter != nodesToAllSigns.end() && -3 == iter->second[surfIndex])
        iter->second[surfIndex] = sign;
    }

    NodeToSignMap nextIterNodesToSign;

    for (auto & [node, sign] : nodesToSign)
    {
      fill_neighbor_nodes_of_selected_elements(mesh, node, ownedElemSelector, nodeNbrs);

      for (auto & nbrNode : nodeNbrs)
        assign_node_sign_and_append_if_new(mesh, surfIndex, nbrNode, sign, nextIterNodesToSign, nodesToAllSigns, conflicts);
    }

    nodesToSign.swap(nextIterNodesToSign);
  }
}

static std::vector<stk::mesh::Entity> get_nodes_of_owned_selected_elements(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector)
{
  std::vector<stk::mesh::Entity> nodes;
  const stk::mesh::Selector ownedElemSelector = elementSelector & mesh.mesh_meta_data().locally_owned_part();
  for (const auto & bucketPtr : mesh.get_buckets(stk::topology::ELEMENT_RANK, ownedElemSelector))
    for (const auto & elem : *bucketPtr)
      nodes.insert(nodes.end(), mesh.begin_nodes(elem), mesh.begin_nodes(elem) + bucketPtr->topology().base().num_nodes());
  stk::util::sort_and_unique(nodes);
  return nodes;
}

// The filling reaches only the pieces of the selected mesh with an edge crossing the surface or a node on it.
// Any other piece (as a body the surface does not cut while it cuts another) gets the sign of the distance at
// one of its nodes, computed in full so that its sign is right, which then fills the piece.
static void assign_nodes_of_pieces_not_reached(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const unsigned surfIndex,
    const Surface & surface,
    NodeToSignsMap & nodesToAllSigns,
    NodeSignConflicts & conflicts)
{
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  const std::vector<stk::mesh::Entity> nodes = get_nodes_of_owned_selected_elements(mesh, elementSelector);
  while (true)
  {
    const auto unreachedIter = std::find_if(nodes.begin(), nodes.end(),
        [&](const stk::mesh::Entity node) { return -3 == nodesToAllSigns.at(node)[surfIndex]; });
    const bool haveUnreached = unreachedIter != nodes.end();
    if (!stk::is_true_on_any_proc(mesh.parallel(), haveUnreached))
      return;

    NodeToSignMap nodesToSign;
    if (haveUnreached)
    {
      const int8_t nodeSign = sign(surface.point_signed_distance(get_vector_field(mesh, coordsField, *unreachedIter, dim)));
      assign_node_sign_and_append_if_new(mesh, surfIndex, *unreachedIter, nodeSign, nodesToSign, nodesToAllSigns, conflicts);
    }
    assign_nodes_on_either_side_of_surface(mesh, elementSelector, surfIndex, nodesToSign, nodesToAllSigns, conflicts);
  }
}

static double longest_selected_edge_length_at_node(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const stk::mesh::Entity node,
    const stk::math::Vector3d & nodeCoords)
{
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  double longest = 0.;
  for (auto && elem : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
  {
    if (!is_entity_selected(mesh, elementSelector, elem))
      continue;
    const unsigned numVertices = mesh.bucket(elem).topology().base().num_nodes();
    for (auto && elemNode : StkMeshEntities{mesh.begin_nodes(elem), mesh.begin_nodes(elem) + numVertices})
      longest = std::max(longest, (get_vector_field(mesh, coordsField, elemNode, dim) - nodeCoords).length());
  }
  return longest;
}

// The filled signs assume that every edge whose ends are on opposite sides of the surface is found to cross
// it (Surface::compute_intersection_with_segment).  Where one is not, the sign is filled across the surface,
// through the ends of that edge, which are within its length of the surface, where the distance (not
// truncated) has the right sign.  So the filled signs are checked against it there, at every node not on the
// surface within the longest of its edges of the surface; and every node must have been reached.
static void check_filled_node_signs_against_distances_near_surface(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const unsigned surfIndex,
    const Surface & surface,
    const NodeToSignsMap & nodesToAllSigns)
{
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  std::ostringstream failures;
  unsigned numFailures = 0;
  constexpr unsigned maxNumFailuresToDescribe = 10;
  for (auto && node : get_nodes_of_owned_selected_elements(mesh, elementSelector))
  {
    const int8_t nodeSign = nodesToAllSigns.at(node)[surfIndex];
    if (0 == nodeSign)
      continue;
    const stk::math::Vector3d nodeCoords = get_vector_field(mesh, coordsField, node, dim);
    if (-3 == nodeSign)
    {
      if (numFailures++ < maxNumFailuresToDescribe)
        failures << "\n  node " << mesh.identifier(node) << " at " << nodeCoords << " was not reached";
      continue;
    }
    const double band = longest_selected_edge_length_at_node(mesh, coordsField, elementSelector, node, nodeCoords);
    const double distance = surface.possibly_truncated_point_signed_distance(nodeCoords, band, band);
    if (distance != band && sign(distance) != ((nodeSign > 0) ? 1 : -1))
    {
      if (numFailures++ < maxNumFailuresToDescribe)
        failures << "\n  node " << mesh.identifier(node) << " at " << nodeCoords << " has sign " << int(nodeSign)
                 << " but distance " << distance;
    }
  }
  const bool haveFailures = numFailures > 0;
  if (haveFailures)
    krinolog << "Node signs of surface " << surfIndex << " inconsistent with its distances near it at " << numFailures
             << " nodes on this processor:" << failures.str() << stk::diag::dendl;
  STK_ThrowRequireMsg(!stk::is_true_on_any_proc(mesh.parallel(), haveFailures),
      "The node signs filled from the edges crossing surface " << surfIndex
      << " are inconsistent with its distances near it (an edge crossing it was not found?); see the log."
      << failures.str());
}

NodeToSignsMap determine_node_signs(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const std::vector<stk::mesh::Selector> & perSurfaceElementSelector,
    const std::vector<const Surface*> & surfaces,
    const DomainInfo & domainInfo,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains)
{
  STK_ThrowAssert(perSurfaceElementSelector.size() == surfaces.size());
  NodeToSignsMap nodesToAllSigns = initialize_node_signs(mesh, elementSelector, surfaces.size());

  for (unsigned surfIndex=0; surfIndex<surfaces.size(); ++surfIndex)
  {
    stk::mesh::Selector elemSurfSelector = elementSelector & perSurfaceElementSelector[surfIndex];
    const Surface & surface = *surfaces[surfIndex];
    if (can_surface_compute_node_sign_anywhere(surface))
    {
      assign_node_signs_from_surface_distance(mesh, coordsField, elemSurfSelector, domainInfo, nodesToCapturedDomains, surfIndex, surface, nodesToAllSigns);
    }
    else
    {
      NodeToSignMap initialNodesToSign;
      NodeSignConflicts conflicts;
      get_initial_node_signs_from_snapped_nodes_and_edge_intersections(mesh, coordsField, elemSurfSelector, domainInfo, nodesToCapturedDomains, surfIndex, surface, initialNodesToSign, nodesToAllSigns, conflicts);
      if (stk::is_true_on_all_procs(mesh.parallel(), initialNodesToSign.empty()))
        assign_all_nodes_the_sign_of_first_node(mesh, coordsField, elemSurfSelector, surfIndex, surface, nodesToAllSigns);
      else
        assign_nodes_on_either_side_of_surface(mesh, elemSurfSelector, surfIndex, initialNodesToSign, nodesToAllSigns, conflicts);
      assign_nodes_of_pieces_not_reached(mesh, coordsField, elemSurfSelector, surfIndex, surface, nodesToAllSigns, conflicts);
      conflicts.throw_on_every_processor_if_any(mesh, surfIndex);
      check_filled_node_signs_against_distances_near_surface(mesh, coordsField, elemSurfSelector, surfIndex, surface, nodesToAllSigns);
    }
  }

  return nodesToAllSigns;
}


}

