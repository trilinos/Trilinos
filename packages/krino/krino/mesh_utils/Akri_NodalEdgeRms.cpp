// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_NodalEdgeRms.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include <Akri_Edge.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <stk_mesh/base/FieldParallel.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/CommSparse.hpp>

namespace krino {

namespace {

using EdgeNodeKeys = std::array<stk::mesh::EntityKey, 2>;

EdgeNodeKeys sorted_node_keys(const stk::mesh::BulkData & mesh, const Edge edge)
{
  const std::array<stk::mesh::Entity, 2> nodes = get_edge_nodes(edge);
  EdgeNodeKeys keys{{mesh.entity_key(nodes[0]), mesh.entity_key(nodes[1])}};
  if (keys[1] < keys[0]) std::swap(keys[0], keys[1]);
  return keys;
}

bool is_edge_on_processor_boundary(const stk::mesh::BulkData & mesh, const Edge edge)
{
  const std::array<stk::mesh::Entity, 2> nodes = get_edge_nodes(edge);
  return mesh.bucket(nodes[0]).shared() && mesh.bucket(nodes[1]).shared();
}

// The edges of the owned selected elements that this processor counts: each edge once, by the lowest-ranked processor
// with an owned selected element using it.  An edge with both nodes shared may be used by the elements of the other
// processors sharing both nodes (as NodeRefiner::sync_shared_edges_from_other_procs_to_refine finds them); each
// processor sends those edges to the others, so each knows which others use them.
std::vector<Edge> edges_counted_here(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector)
{
  const std::vector<Edge> edges =
      get_edges_of_selected_elements(mesh, elementSelector & mesh.mesh_meta_data().locally_owned_part());
  if (mesh.parallel_size() < 2) return edges;

  const int myRank = mesh.parallel_rank();
  std::map<EdgeNodeKeys, Edge> boundaryEdges;
  for (const Edge edge : edges)
    if (is_edge_on_processor_boundary(mesh, edge))
      boundaryEdges.emplace(sorted_node_keys(mesh, edge), edge);

  stk::CommSparse commSparse(mesh.parallel());
  std::vector<int> procs;
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        for (const auto & [keys, edge] : boundaryEdges)
        {
          const std::array<stk::mesh::Entity, 2> nodes = get_edge_nodes(edge);
          mesh.shared_procs_intersection({nodes[0], nodes[1]}, procs);
          for (const int proc : procs)
            if (proc != myRank)
            {
              commSparse.send_buffer(proc).pack(keys[0]);
              commSparse.send_buffer(proc).pack(keys[1]);
            }
        }
      });
  std::set<EdgeNodeKeys> usedByLowerRank;
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          EdgeNodeKeys keys;
          buffer.unpack(keys[0]);
          buffer.unpack(keys[1]);
          if (proc < myRank) usedByLowerRank.insert(keys);
        }
      });

  std::vector<Edge> counted;
  counted.reserve(edges.size());
  for (const Edge edge : edges)
    if (!is_edge_on_processor_boundary(mesh, edge) || !usedByLowerRank.count(sorted_node_keys(mesh, edge)))
      counted.push_back(edge);
  return counted;
}

struct SumAndCount
{
  double sum{0.};
  double count{0.};
};

// Adds the sums and counts of the shared nodes from the other processors sharing them.
void sum_over_sharing_processors(const stk::mesh::BulkData & mesh, std::map<stk::mesh::Entity, SumAndCount> & atNodes)
{
  if (mesh.parallel_size() < 2) return;
  stk::CommSparse commSparse(mesh.parallel());
  std::vector<int> procs;
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        for (const auto & [node, sumAndCount] : atNodes)
        {
          if (!mesh.bucket(node).shared()) continue;
          mesh.comm_shared_procs(node, procs);
          for (const int proc : procs)
          {
            commSparse.send_buffer(proc).pack(mesh.entity_key(node));
            commSparse.send_buffer(proc).pack(sumAndCount.sum);
            commSparse.send_buffer(proc).pack(sumAndCount.count);
          }
        }
      });
  std::vector<std::pair<stk::mesh::Entity, SumAndCount>> received;
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          stk::mesh::EntityKey key;
          SumAndCount sumAndCount;
          buffer.unpack(key);
          buffer.unpack(sumAndCount.sum);
          buffer.unpack(sumAndCount.count);
          received.emplace_back(mesh.get_entity(key), sumAndCount);
        }
      });
  for (const auto & [node, sumAndCount] : received)
  {
    SumAndCount & here = atNodes[node];
    here.sum += sumAndCount.sum;
    here.count += sumAndCount.count;
  }
}

}

void compute_nodal_edge_rms(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const FieldRef coordsField,
    const FieldRef nodalSizeField)
{
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();

  // Each squared length rounded to float, so that the sums at a node are exact whatever processors add them in
  // whatever order (as in MeshObjectiveBase): the same for every decomposition.
  std::map<stk::mesh::Entity, SumAndCount> atNodes;
  for (const Edge edge : edges_counted_here(mesh, elementSelector))
  {
    const std::array<stk::mesh::Entity, 2> nodes = get_edge_nodes(edge);
    const double lengthSquared = static_cast<float>(
        (get_vector_field(mesh, coordsField, nodes[1], dim) - get_vector_field(mesh, coordsField, nodes[0], dim))
            .length_squared());
    for (const stk::mesh::Entity node : nodes)
    {
      SumAndCount & sumAndCount = atNodes[node];
      sumAndCount.sum += lengthSquared;
      sumAndCount.count += 1.;
    }
  }
  sum_over_sharing_processors(mesh, atNodes);

  for (const auto & [node, sumAndCount] : atNodes)
    if (mesh.bucket(node).owned() || mesh.bucket(node).shared())
      *field_data<double>(nodalSizeField, node) = std::sqrt(sumAndCount.sum / sumAndCount.count);
  stk::mesh::communicate_field_data(mesh, {&nodalSizeField.field()});
}

}
