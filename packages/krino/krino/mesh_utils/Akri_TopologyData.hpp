#ifndef KRINO_KRINO_KRINO_LIB_AKRI_TOPOLOGYDATA_HPP_
#define KRINO_KRINO_KRINO_LIB_AKRI_TOPOLOGYDATA_HPP_
#include <stk_topology/topology.hpp>
#include <stk_topology/topology_detail/topology_data.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Types.hpp>
#include <cstdint>
#include <vector>

namespace krino {

template <stk::topology::topology_t TOPO>
struct TopologyData {
  static constexpr unsigned num_nodes() { return stk::topology_detail::topology_data<TOPO>::num_nodes; }
  static constexpr unsigned num_edges() { return stk::topology_detail::topology_data<TOPO>::num_edges; }
  static constexpr unsigned num_sides() { return (stk::topology_detail::topology_data<TOPO>::side_rank == stk::topology::FACE_RANK) ? stk::topology_detail::topology_data<TOPO>::num_faces : stk::topology_detail::topology_data<TOPO>::num_edges; }
  static constexpr unsigned spatial_dimension() { return stk::topology_detail::topology_data<TOPO>::spatial_dimension_vector[3] ? 3 : 2; }
};

// Topology of the interface (side) that separates the phases of a decomposed element of the
// given topology. For non-shell topologies this is the element's side topology; shells are a
// special case whose interface is a beam. Throws for an unrecognized shell topology.
stk::topology interface_topology(const stk::topology elementTopology);

// Whether the node at ordinal nodeElemOrd of an element of topology elemTopo is one of its vertices
// (not a mid-edge or other higher-order node).
bool is_vertex_node_of_element(
    const stk::topology & elemTopo, const stk::mesh::ConnectivityOrdinal nodeElemOrd);

std::vector<unsigned> get_side_permutation(stk::topology topology, stk::mesh::Permutation node_permutation);

// The node ordinals of a side or edge of a topology, viewed in stk's constant topology tables, so it
// has no storage of its own and needs no initialization.
class NodeOrdinals
{
public:
  NodeOrdinals(const uint8_t * begin, const uint8_t * end) : myBegin(begin), myEnd(end) {}
  unsigned operator[](const unsigned i) const { return myBegin[i]; }
  unsigned size() const { return myEnd - myBegin; }
  const uint8_t * begin() const { return myBegin; }
  const uint8_t * end() const { return myEnd; }
private:
  const uint8_t * myBegin;
  const uint8_t * myEnd;
};

NodeOrdinals get_side_node_ordinals(stk::topology topology, unsigned side_ordinal);
NodeOrdinals get_edge_node_ordinals(stk::topology topology, unsigned edge_ordinal);

// Whether any element part (not counting the root parts that stk declares for every topology) is
// quadratic.  The parts are the same on every processor, so that this needs no communication: a
// mesh without such parts has no quadratic elements.
bool mesh_has_quadratic_element_parts(const stk::mesh::MetaData & meta);

}

#endif /* KRINO_KRINO_KRINO_LIB_AKRI_TOPOLOGYDATA_HPP_ */
