// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_FacetMeshDomains.hpp>

#include <algorithm>
#include <limits>
#include <numeric>
#include <tuple>
#include <utility>
#include <variant>

#include <Akri_FNV1aHash.hpp>
#include <Akri_RendezvousByKey.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>
#include <stk_util/util/ReportHandler.hpp>

namespace krino
{

namespace
{

// The key at which items join: an edge (3D) or a vertex (2D), by vertex ids.  Named apart from other
// files' keys for unity builds.
using JoinKey = FacetMeshDomains::EdgeKey;
using PriorityKey = FacetMeshDomains::PriorityKey;

// A key that orders domains for any decomposition, compared lexicographically: the lowest vertex coordinates of an
// item (a facet or an edge), then a point of that item (its centroid or midpoint), for ties between domains that share
// their lowest vertex.
using SortKey = std::array<double, 6>;
constexpr double theLargest = std::numeric_limits<double>::max();
const SortKey theLargestKey{{theLargest, theLargest, theLargest, theLargest, theLargest, theLargest}};

std::array<double, 3> as_array(const stk::math::Vector3d & x) { return {{x[0], x[1], x[2]}}; }

SortKey sort_key(const std::array<double, 3> & lowestVertex, const std::array<double, 3> & point)
{
  return {{lowestVertex[0], lowestVertex[1], lowestVertex[2], point[0], point[1], point[2]}};
}

PriorityKey priority_key(const SortKey & key) { return {{key[0], key[1], key[2]}}; }

class DisjointSets
{
public:
  explicit DisjointSets(const size_t size) : myParents(size) { std::iota(myParents.begin(), myParents.end(), 0); }
  size_t find(size_t i)
  {
    while (myParents[i] != i)
    {
      myParents[i] = myParents[myParents[i]];
      i = myParents[i];
    }
    return i;
  }
  void unite(const size_t a, const size_t b)
  {
    const size_t rootA = find(a);
    const size_t rootB = find(b);
    if (rootA != rootB) myParents[std::max(rootA, rootB)] = std::min(rootA, rootB);
  }

private:
  std::vector<size_t> myParents;
};

// The order of the keys, and each one's position in it.
std::vector<int> ranks_of_sorted_keys(const std::vector<SortKey> & keys)
{
  std::vector<int> order(keys.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](const int a, const int b) { return keys[a] < keys[b]; });
  std::vector<int> rankOf(keys.size());
  for (size_t i = 0; i < order.size(); ++i)
    rankOf[order[i]] = i;
  return rankOf;
}

struct ItemRef
{
  int proc;
  unsigned item;
  bool operator<(const ItemRef & other) const
  {
    return std::make_pair(proc, item) < std::make_pair(other.proc, other.item);
  }
};

// A connected piece of the items of one processor, by its lowest item, with its sort key.
struct LocalPiece
{
  int proc;
  unsigned root;
  SortKey key;
};

// Two local pieces, on different processors, that are joined.
struct PieceLink
{
  int proc0;
  unsigned root0;
  int proc1;
  unsigned root1;
};

// Items owned by each processor (facets, or feature edges), with the keys at which they meet others (edges or
// vertices, by vertex ids), joined into connected components.  A barrier is a value at a key, given by any
// processor: items do not join at a key with a barrier, and each learns the barrier values at its keys.  With
// joinOnlyPairs, items join at a key only where exactly two of them have it.
struct KeyedItems
{
  std::vector<std::vector<JoinKey>> keysOfItem;
  std::vector<SortKey> sortKeyOfItem;
  std::vector<std::pair<JoinKey, int>> barriers;
  bool joinOnlyPairs{false};
};

struct KeyedComponents
{
  std::vector<int> componentOfItem; // numbered by sort key
  std::vector<SortKey> componentKeys;
  std::vector<std::vector<int>> barrierValuesOfItem; // sorted, unique
};

// At a key, an item (by its index on the processor that sent it), or a barrier value.
struct ItemAtKey
{
  unsigned item;
};
struct BarrierAtKey
{
  int value;
};

// Collective.  For each owned item, the items it joins (on any processor), and the barrier values at its keys.
std::pair<std::vector<std::vector<ItemRef>>, std::vector<std::vector<int>>> find_joins_and_barriers(
    const stk::ParallelMachine comm, const KeyedItems & items)
{
  using AtKey = std::variant<ItemAtKey, BarrierAtKey>;
  const int numProcs = stk::parallel_machine_size(comm);
  std::vector<std::pair<JoinKey, AtKey>> keysAndRecords;
  for (unsigned item = 0; item < items.keysOfItem.size(); ++item)
    for (const JoinKey & key : items.keysOfItem[item])
      keysAndRecords.push_back({key, ItemAtKey{item}});
  for (auto & [key, value] : items.barriers)
    keysAndRecords.push_back({key, BarrierAtKey{value}});
  const auto atKeys = gather_at_rendezvous(
      comm, keysAndRecords, [&](const JoinKey & key) { return int(fnv1a_hash(key) % numProcs); });

  // To an item, an item it joins or a barrier value at one of its keys.  Each item at a key is joined to the next one
  // there, which joins them all.
  using ToItem = std::variant<ItemRef, BarrierAtKey>;
  const auto received = send_to_local_indices<ToItem>(comm,
      items.keysOfItem.size(),
      [&](const auto & send)
      {
        for (auto & [key, records] : atKeys)
        {
          std::vector<ItemRef> itemsAtKey;
          std::vector<int> barrierValues;
          for (auto & contribution : records)
          {
            if (std::holds_alternative<ItemAtKey>(contribution.record))
              itemsAtKey.push_back({contribution.proc, std::get<ItemAtKey>(contribution.record).item});
            else
              barrierValues.push_back(std::get<BarrierAtKey>(contribution.record).value);
          }
          if (!barrierValues.empty())
          {
            for (const ItemRef & item : itemsAtKey)
              for (const int value : barrierValues)
                send(item.proc, item.item, ToItem(BarrierAtKey{value}));
            continue;
          }
          if (items.joinOnlyPairs && itemsAtKey.size() != 2) continue;
          for (size_t i = 0; i + 1 < itemsAtKey.size(); ++i)
          {
            const ItemRef & a = itemsAtKey[i];
            const ItemRef & b = itemsAtKey[i + 1];
            send(a.proc, a.item, ToItem(b));
            send(b.proc, b.item, ToItem(a));
          }
        }
      });

  const size_t numItems = items.keysOfItem.size();
  std::vector<std::vector<ItemRef>> joined(numItems);
  std::vector<std::vector<int>> barrierValues(numItems);
  for (size_t item = 0; item < numItems; ++item)
    for (auto & value : received[item])
    {
      if (std::holds_alternative<ItemRef>(value))
        joined[item].push_back(std::get<ItemRef>(value));
      else
        barrierValues[item].push_back(std::get<BarrierAtKey>(value).value);
    }
  for (auto & values : barrierValues)
  {
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
  }
  return {joined, barrierValues};
}

// Collective.  The connected components of the items, each local piece joined locally, then the pieces joined
// through the links between processors, which are gathered once, deduplicated, with the pieces (like the groups of
// side-attached elements, only the pieces and their links are shared, not the items).
KeyedComponents find_keyed_components(const stk::ParallelMachine comm, const KeyedItems & items)
{
  const int me = stk::parallel_machine_rank(comm);
  const size_t numItems = items.keysOfItem.size();
  auto [joined, barrierValues] = find_joins_and_barriers(comm, items);

  DisjointSets localSets(numItems);
  for (unsigned item = 0; item < numItems; ++item)
    for (const ItemRef & other : joined[item])
      if (other.proc == me) localSets.unite(item, other.item);

  std::map<unsigned, SortKey> localKeys;
  for (unsigned item = 0; item < numItems; ++item)
  {
    auto iter = localKeys.emplace(localSets.find(item), theLargestKey).first;
    iter->second = std::min(iter->second, items.sortKeyOfItem[item]);
  }

  // The links between pieces on different processors: each owner sends its piece to the other item's owner, which
  // records the link to its own piece.
  const auto piecesJoinedToItem = send_to_local_indices<ItemRef>(comm,
      numItems,
      [&](const auto & send)
      {
        for (unsigned item = 0; item < numItems; ++item)
          for (const ItemRef & other : joined[item])
            if (other.proc != me) send(other.proc, other.item, ItemRef{me, unsigned(localSets.find(item))});
      });
  std::vector<PieceLink> localLinks;
  for (unsigned item = 0; item < numItems; ++item)
    for (const ItemRef & otherPiece : piecesJoinedToItem[item])
      localLinks.push_back({otherPiece.proc, otherPiece.item, me, unsigned(localSets.find(item))});
  // One link per pair of pieces, not per key between them.
  auto as_tuple = [](const PieceLink & link) { return std::make_tuple(link.proc0, link.root0, link.proc1, link.root1); };
  std::sort(localLinks.begin(), localLinks.end(),
      [&](const PieceLink & a, const PieceLink & b) { return as_tuple(a) < as_tuple(b); });
  localLinks.erase(std::unique(localLinks.begin(), localLinks.end(),
                       [&](const PieceLink & a, const PieceLink & b) { return as_tuple(a) == as_tuple(b); }),
      localLinks.end());

  std::vector<LocalPiece> localPieces;
  for (auto & [root, key] : localKeys)
    localPieces.push_back({me, root, key});
  std::vector<LocalPiece> pieces;
  std::vector<PieceLink> links;
  stk::parallel_vector_concat(comm, localPieces, pieces);
  stk::parallel_vector_concat(comm, localLinks, links);

  std::map<std::pair<int, unsigned>, size_t> indexOfPiece;
  for (size_t i = 0; i < pieces.size(); ++i)
    indexOfPiece[{pieces[i].proc, pieces[i].root}] = i;
  DisjointSets globalSets(pieces.size());
  for (auto & link : links)
    globalSets.unite(indexOfPiece.at({link.proc0, link.root0}), indexOfPiece.at({link.proc1, link.root1}));

  std::map<size_t, SortKey> keyOfSet;
  for (size_t i = 0; i < pieces.size(); ++i)
  {
    auto iter = keyOfSet.emplace(globalSets.find(i), theLargestKey).first;
    iter->second = std::min(iter->second, pieces[i].key);
  }
  std::vector<SortKey> keysInSetOrder;
  std::map<size_t, int> setIndex;
  for (auto & [set, key] : keyOfSet)
  {
    setIndex[set] = keysInSetOrder.size();
    keysInSetOrder.push_back(key);
  }
  const std::vector<int> componentOfSetIndex = ranks_of_sorted_keys(keysInSetOrder);

  KeyedComponents components;
  components.componentKeys.resize(keysInSetOrder.size());
  for (size_t i = 0; i < keysInSetOrder.size(); ++i)
    components.componentKeys[componentOfSetIndex[i]] = keysInSetOrder[i];
  components.componentOfItem.resize(numItems);
  for (unsigned item = 0; item < numItems; ++item)
  {
    const size_t piece = indexOfPiece.at({me, unsigned(localSets.find(item))});
    components.componentOfItem[item] = componentOfSetIndex[setIndex.at(globalSets.find(piece))];
  }
  components.barrierValuesOfItem = std::move(barrierValues);
  return components;
}

// The key of an edge, by its sorted vertex ids, and of a vertex (in 2D, where segments meet at vertices).
JoinKey edge_key(const FacetVertexId a, const FacetVertexId b) { return {{std::min(a, b), std::max(a, b)}}; }
JoinKey vertex_key(const FacetVertexId v) { return {{v, v}}; }

// The keys of the edges (3D) or vertices (2D) of a facet at which it can meet another facet.
std::vector<JoinKey> facet_edge_keys(const FacetMesh & mesh, const unsigned facet)
{
  const auto vertices = mesh.facet_vertices(facet);
  std::vector<JoinKey> keys;
  if (mesh.spatial_dimension() == 3)
  {
    for (int i = 0; i < 3; ++i)
    {
      keys.push_back(edge_key(mesh.vertex_id(vertices[i]), mesh.vertex_id(vertices[(i + 1) % 3])));
    }
  }
  else
  {
    for (int i = 0; i < 2; ++i)
      keys.push_back(vertex_key(mesh.vertex_id(vertices[i])));
  }
  return keys;
}

SortKey facet_sort_key(const FacetMesh & mesh, const unsigned facet)
{
  std::array<double, 3> lowest{{theLargest, theLargest, theLargest}};
  for (const unsigned vertex : mesh.facet_vertices(facet))
    lowest = std::min(lowest, as_array(mesh.vertex_coordinates(vertex)));
  return sort_key(lowest, as_array(mesh.facet_centroid(facet)));
}

SortKey edge_sort_key(const FacetMeshSharpFeatures::Edge & edge)
{
  return sort_key(std::min(as_array(edge.coords[0]), as_array(edge.coords[1])),
      as_array(0.5 * (edge.coords[0] + edge.coords[1])));
}

// The corners of the surface, gathered from every processor (there are few, and every processor needs them all for
// the domains), numbered by their coordinates.
std::map<FacetVertexId, std::pair<int, std::array<double, 3>>> gather_numbered_corners(
    const stk::ParallelMachine comm, const FacetMeshSharpFeatures & featuresFoundHere)
{
  struct GatheredCorner
  {
    FacetVertexId vertexId;
    std::array<double, 3> coords;
  };
  std::vector<GatheredCorner> local;
  for (auto & corner : featuresFoundHere.corners)
    local.push_back({corner.vertexId, as_array(corner.coords)});
  std::vector<GatheredCorner> global;
  stk::parallel_vector_concat(comm, local, global);
  std::sort(global.begin(), global.end(), [](const auto & a, const auto & b)
      { return std::make_pair(a.coords, a.vertexId) < std::make_pair(b.coords, b.vertexId); });
  std::map<FacetVertexId, std::pair<int, std::array<double, 3>>> corners;
  for (size_t i = 0; i < global.size(); ++i)
  {
    const bool isNew = corners.emplace(global[i].vertexId, std::make_pair(int(i), global[i].coords)).second;
    STK_ThrowRequireMsg(isNew, "Corner " << global[i].vertexId << " of a faceted surface was reported by more than one processor.");
  }
  return corners;
}

// Collective.  The sorted, unique pairs gathered from every processor.
std::vector<std::array<int, 2>> gather_sorted_unique(const stk::ParallelMachine comm,
    const std::vector<std::array<int, 2>> & local)
{
  std::vector<std::array<int, 2>> global;
  stk::parallel_vector_concat(comm, local, global);
  std::sort(global.begin(), global.end());
  global.erase(std::unique(global.begin(), global.end()), global.end());
  return global;
}

} // namespace

FacetMeshDomains build_facet_mesh_domains(const FacetMesh & mesh, const FacetMeshSharpFeatures & featuresFoundHere)
{
  STK_ThrowRequireMsg(mesh.has_shared_vertices(), "The domains of a faceted surface need shared vertices.");
  const stk::ParallelMachine comm = mesh.comm();
  const unsigned dim = mesh.spatial_dimension();
  FacetMeshDomains domains;

  const auto corners = gather_numbered_corners(comm, featuresFoundHere);
  for (auto & [vertex, corner] : corners)
    domains.cornerOfVertex[vertex] = corner.first;

  // Curves: the feature edges reported here, joined in pairs at vertices that are not corners.
  KeyedItems featureEdges;
  featureEdges.joinOnlyPairs = true;
  for (auto & edge : featuresFoundHere.edges)
  {
    featureEdges.keysOfItem.push_back({vertex_key(edge.vertexIds[0]), vertex_key(edge.vertexIds[1])});
    featureEdges.sortKeyOfItem.push_back(edge_sort_key(edge));
  }
  for (auto & corner : featuresFoundHere.corners)
    featureEdges.barriers.push_back({vertex_key(corner.vertexId), domains.cornerOfVertex.at(corner.vertexId)});
  const KeyedComponents curves = find_keyed_components(comm, featureEdges);
  std::vector<std::array<int, 2>> localCornerCurves;
  for (size_t e = 0; e < featuresFoundHere.edges.size(); ++e)
  {
    domains.curveOfFeatureEdge[featuresFoundHere.edges[e].vertexIds] = curves.componentOfItem[e];
    for (const int corner : curves.barrierValuesOfItem[e])
      localCornerCurves.push_back({{corner, curves.componentOfItem[e]}});
  }

  // Patches: the owned facets, joined across edges (3D) or vertices (2D) that are not feature edges or corners.
  KeyedItems facets;
  for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
  {
    facets.keysOfItem.push_back(facet_edge_keys(mesh, facet));
    facets.sortKeyOfItem.push_back(facet_sort_key(mesh, facet));
  }
  if (dim == 3)
    for (auto & [key, curve] : domains.curveOfFeatureEdge)
      facets.barriers.push_back({key, curve});
  else
    for (auto & corner : featuresFoundHere.corners)
      facets.barriers.push_back({vertex_key(corner.vertexId), domains.cornerOfVertex.at(corner.vertexId)});
  const KeyedComponents patches = find_keyed_components(comm, facets);
  domains.ownedFacetPatches = patches.componentOfItem;

  std::vector<std::array<int, 2>> localCurvePatches;
  std::vector<std::array<int, 2>> localCornerPatches;
  for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
  {
    const int patch = patches.componentOfItem[facet];
    if (dim == 3)
      for (const int curve : patches.barrierValuesOfItem[facet])
        localCurvePatches.push_back({{curve, patch}});
    for (const unsigned vertex : mesh.facet_vertices(facet))
    {
      const auto iter = domains.cornerOfVertex.find(mesh.vertex_id(vertex));
      if (iter != domains.cornerOfVertex.end()) localCornerPatches.push_back({{iter->second, patch}});
    }
  }
  const std::vector<std::array<int, 2>> curvePatches = gather_sorted_unique(comm, localCurvePatches);
  const std::vector<std::array<int, 2>> cornerPatches = gather_sorted_unique(comm, localCornerPatches);
  const std::vector<std::array<int, 2>> cornerCurves = gather_sorted_unique(comm, localCornerCurves);

  domains.numPatches = patches.componentKeys.size();
  domains.numCurves = curves.componentKeys.size();
  domains.numCorners = corners.size();
  domains.domains.resize(domains.numPatches + domains.numCurves + domains.numCorners);
  for (size_t p = 0; p < domains.numPatches; ++p)
    domains.domains[p] = {int(dim) - 1, priority_key(patches.componentKeys[p]), {}};
  for (size_t c = 0; c < domains.numCurves; ++c)
    domains.domains[domains.curve_domain(c)] = {1, priority_key(curves.componentKeys[c]), {}};
  for (auto & [vertex, corner] : corners)
    domains.domains[domains.corner_domain(corner.first)] = {0, corner.second, {}};

  for (auto & [curve, patch] : curvePatches)
    domains.domains[domains.curve_domain(curve)].boundedDomains.push_back(patch);
  for (auto & [corner, patch] : cornerPatches)
    domains.domains[domains.corner_domain(corner)].boundedDomains.push_back(patch);
  for (auto & [corner, curve] : cornerCurves)
    domains.domains[domains.corner_domain(corner)].boundedDomains.push_back(domains.curve_domain(curve));
  for (auto & domain : domains.domains)
  {
    std::sort(domain.boundedDomains.begin(), domain.boundedDomains.end());
    domain.boundedDomains.erase(
        std::unique(domain.boundedDomains.begin(), domain.boundedDomains.end()), domain.boundedDomains.end());
  }
  return domains;
}

} // namespace krino
