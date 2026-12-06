// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_DistributedWindingNumber.hpp>

#include <array>
#include <limits>
#include <vector>

#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <Akri_FacetMesh.hpp>
#include <Akri_FacetMeshWindingNumberOps.hpp>
#include <Akri_WindingNumberBottomUpTree.hpp>

namespace krino {

namespace {

// A cluster (node) of a processor's tree as other processors see it: its expansion (about its center), its radius,
// and where to ask for its children or facets.
template <class APPROXIMATION>
struct RemoteCluster
{
  APPROXIMATION approximation;
  double radius;
  int ownerProc;
  unsigned nodeIndex;
  bool isLeaf;
};

// A cluster as values to send between processors: its approximation's values, then its radius, owner, node and
// whether it is a leaf (exact as doubles).
template <class APPROXIMATION>
constexpr size_t num_cluster_values() { return num_approximation_values<APPROXIMATION>() + 4; }

template <class APPROXIMATION>
void append_cluster_values(const RemoteCluster<APPROXIMATION> & cluster, std::vector<double> & values)
{
  append_approximation_values(cluster.approximation, values);
  values.insert(values.end(), {cluster.radius, double(cluster.ownerProc), double(cluster.nodeIndex), cluster.isLeaf ? 1. : 0.});
}

template <class APPROXIMATION>
RemoteCluster<APPROXIMATION> cluster_from_values(const double * values)
{
  RemoteCluster<APPROXIMATION> cluster;
  values = read_approximation_values(values, cluster.approximation);
  cluster.radius = values[0];
  cluster.ownerProc = int(values[1]);
  cluster.nodeIndex = unsigned(values[2]);
  cluster.isLeaf = (1. == values[3]);
  return cluster;
}

template <class APPROXIMATION>
std::vector<RemoteCluster<APPROXIMATION>> clusters_from_values(const std::vector<double> & values)
{
  constexpr size_t numValues = num_cluster_values<APPROXIMATION>();
  STK_ThrowRequire(0 == values.size() % numValues);
  std::vector<RemoteCluster<APPROXIMATION>> clusters;
  for (size_t i = 0; i < values.size(); i += numValues)
    clusters.push_back(cluster_from_values<APPROXIMATION>(values.data() + i));
  return clusters;
}

// The square of the distance from the query box to point x (0 inside it).
double squared_distance_from_box(const BoundingBox & box, const stk::math::Vector3d & x)
{
  double sqrDist = 0.;
  for (int d = 0; d < 3; ++d)
  {
    const double below = box.get_min()[d] - x[d];
    const double above = x[d] - box.get_max()[d];
    const double gap = std::max(0., std::max(below, above));
    sqrDist += gap * gap;
  }
  return sqrDist;
}

// Whether a cluster's expansion is accurate enough for every point of the query box, by the trees' acceptance test
// (radius < theta * distance) at the box's nearest point to the cluster's center.  An empty box needs no cluster.
template <class APPROXIMATION>
bool is_cluster_far_from_box(const RemoteCluster<APPROXIMATION> & cluster, const BoundingBox & queryBbox, const double theta)
{
  if (!queryBbox.valid()) return true;
  const double sqrDist = squared_distance_from_box(queryBbox, cluster.approximation.center);
  return cluster.radius * cluster.radius < theta * theta * sqrDist;
}

enum class ClusterRequest : int { CHILDREN = 0, FACETS = 1 };

template <class OWNED_OPS, class ARRAY_OPS>
class DistributedWindingNumberImpl : public DistributedWindingNumber
{
public:
  using Approximation = typename OWNED_OPS::ApproximationType;
  using LocalTree = WindingNumberBottomUpTree<OWNED_OPS>;
  using RemoteFacet = typename ARRAY_OPS::FacetType;
  using Cluster = RemoteCluster<Approximation>;
  static constexpr unsigned numFacetVertices = std::tuple_size<RemoteFacet>::value;
  static constexpr size_t numClusterValues = num_cluster_values<Approximation>();
  static constexpr unsigned none = std::numeric_limits<unsigned>::max();

  DistributedWindingNumberImpl(const FacetMesh & mesh, const BoundingBox & queryBbox, const double theta)
      : myComm(mesh.comm()), myTheta(theta), myOwnedOps(mesh)
  {
    myOwnedFacets.resize(mesh.num_owned_facets());
    for (unsigned i = 0; i < myOwnedFacets.size(); ++i)
      myOwnedFacets[i] = i;
    myLocalTree.build(myOwnedFacets, leafSize, myOwnedOps);

    gather_remote_clusters(queryBbox);
    myFacetOrientation = compute_facet_orientation();
  }

  // The processors' contributions are added in processor order, this processor's own in its place, so that the value at
  // a point is the same, to the bit, on every processor: processors that share a node, or a point where the winding
  // number is 0.5 to roundoff, must agree on its side.  The remote roots are in processor order.
  double winding_number(const stk::math::Vector3d & x) const override
  {
    const int myProc = stk::parallel_machine_rank(myComm);
    double windingNumber = 0.;
    bool isLocalAdded = false;
    for (const unsigned root : myRemoteRoots)
    {
      if (!isLocalAdded && myRemoteClusters[root].cluster.ownerProc > myProc)
      {
        windingNumber += myLocalTree.compute_winding_number(x, myTheta);
        isLocalAdded = true;
      }
      windingNumber += remote_winding_number(root, x);
    }
    if (!isLocalAdded) windingNumber += myLocalTree.compute_winding_number(x, myTheta);
    return windingNumber;
  }

  int facet_orientation() const override { return myFacetOrientation; }

  size_t num_remote_clusters() const override { return myRemoteClusters.size(); }
  size_t num_remote_facets() const override { return myRemoteFacets.size(); }

private:
  // A cluster of another processor's tree as this processor has resolved it: its children (consecutive, from
  // firstChild) or, for a leaf, its facets (facetBegin to facetEnd), where it is too close to the query box to use
  // its expansion for every point in it.
  struct ResolvedCluster
  {
    Cluster cluster;
    unsigned firstChild{none};
    unsigned facetBegin{none};
    unsigned facetEnd{none};
  };

  struct Request
  {
    int proc;
    unsigned nodeIndex;
    ClusterRequest kind;
    unsigned resolvedIndex;
  };

  // Barnes-Hut down the resolved clusters: a cluster's expansion where it is accurate enough at x (radius / distance
  // below theta, as in the trees), else its children or facets.  A cluster resolved no further was accurate enough
  // for the whole query box.
  double remote_winding_number(const unsigned index, const stk::math::Vector3d & x) const
  {
    const ResolvedCluster & resolved = myRemoteClusters[index];
    const Cluster & cluster = resolved.cluster;
    const double sqrRadius = cluster.radius * cluster.radius;
    if (sqrRadius < myTheta * myTheta * (x - cluster.approximation.center).length_squared())
      return compute_approximate_winding_number(cluster.approximation, x);
    if (none != resolved.firstChild)
      return remote_winding_number(resolved.firstChild, x) + remote_winding_number(resolved.firstChild + 1, x);
    if (none != resolved.facetBegin)
    {
      double windingNumber = 0.;
      for (unsigned facet = resolved.facetBegin; facet < resolved.facetEnd; ++facet)
        windingNumber += myRemoteFacetOps.compute_exact_winding_number(myRemoteFacets[facet], x);
      return windingNumber;
    }
    return compute_approximate_winding_number(cluster.approximation, x);
  }

  // Collective.  The sign of the signed volume (area in 2D) enclosed by all of the facets, +1 if it is 0.
  int compute_facet_orientation() const
  {
    double localSignedMeasure = 0.;
    for (const unsigned facet : myOwnedFacets)
    {
      const auto v = myOwnedOps.get_vertices(facet);
      if constexpr (3 == numFacetVertices)
        localSignedMeasure += Dot(v[0], Cross(v[1], v[2])) / 6.;
      else
        localSignedMeasure += 0.5 * (v[0][0] * v[1][1] - v[0][1] * v[1][0]);
    }
    double signedMeasure = 0.;
    stk::all_reduce_sum(myComm, &localSignedMeasure, &signedMeasure, 1);
    return (signedMeasure < 0.) ? -1 : 1;
  }

  Cluster local_cluster(const unsigned nodeIndex) const
  {
    return Cluster{myLocalTree.node_approximation(nodeIndex),
        myLocalTree.nodes()[nodeIndex].radius,
        stk::parallel_machine_rank(myComm),
        nodeIndex,
        myLocalTree.nodes()[nodeIndex].is_leaf()};
  }

  void pack_local_facets(stk::CommBuffer & buffer, const unsigned nodeIndex) const
  {
    const auto facetPositions = myLocalTree.node_facet_positions(nodeIndex);
    buffer.pack<unsigned>(facetPositions.size());
    for (const size_t position : facetPositions)
      for (const stk::math::Vector3d & vertex : myOwnedOps.get_vertices(myOwnedFacets[position]))
        buffer.pack<stk::math::Vector3d>(vertex);
  }

  void unpack_remote_facets(stk::CommBuffer & buffer, ResolvedCluster & resolved)
  {
    unsigned numFacets = 0;
    buffer.unpack<unsigned>(numFacets);
    resolved.facetBegin = myRemoteFacets.size();
    for (unsigned i = 0; i < numFacets; ++i)
    {
      RemoteFacet & facet = myRemoteFacets.emplace_back();
      for (unsigned v = 0; v < numFacetVertices; ++v)
        buffer.unpack<stk::math::Vector3d>(facet[v]);
    }
    resolved.facetEnd = myRemoteFacets.size();
  }

  // Each processor starts from the roots of the other processors' trees, all-gathered: O(number of processors) on
  // each, like the processor boxes of the facet ghosting.  Should that limit scaling, the roots could be merged up a
  // hierarchy over the processors (accumulate_cluster_approximation), so far groups arrive as one expansion.
  // A cluster too close to the query box to use its expansion for every point in it is resolved: its children are
  // asked for, or, for a leaf, its facets, a level at a time until every cluster is resolved or far enough.
  void gather_remote_clusters(const BoundingBox & queryBbox)
  {
    const int myProc = stk::parallel_machine_rank(myComm);

    std::vector<double> localRootValues;
    if (!myLocalTree.empty()) append_cluster_values(local_cluster(0), localRootValues);
    std::vector<double> rootValues;
    stk::parallel_vector_concat(myComm, localRootValues, rootValues);
    std::vector<unsigned> pending;
    for (const Cluster & root : clusters_from_values<Approximation>(rootValues))
    {
      if (root.ownerProc == myProc) continue;
      myRemoteRoots.push_back(myRemoteClusters.size());
      pending.push_back(myRemoteClusters.size());
      myRemoteClusters.push_back(ResolvedCluster{root});
    }

    while (true)
    {
      std::vector<Request> requests;
      for (const unsigned index : pending)
      {
        const Cluster & cluster = myRemoteClusters[index].cluster;
        if (!is_cluster_far_from_box(cluster, queryBbox, myTheta))
          requests.push_back(Request{cluster.ownerProc, cluster.nodeIndex, cluster.isLeaf ? ClusterRequest::FACETS : ClusterRequest::CHILDREN, index});
      }
      pending.clear();
      if (!stk::is_true_on_any_proc(myComm, !requests.empty())) break;
      pending = resolve_clusters(requests);
    }
  }

  // Sends the requests to the clusters' owners, which reply with the children (as clusters) or the facets, and
  // records them with the clusters they resolve; returns the new children.
  std::vector<unsigned> resolve_clusters(const std::vector<Request> & requests)
  {
    stk::CommSparse requestComm(myComm);
    stk::pack_and_communicate(requestComm,
        [&]()
        {
          for (const Request & request : requests)
          {
            stk::CommBuffer & buffer = requestComm.send_buffer(request.proc);
            buffer.pack<unsigned>(request.nodeIndex);
            buffer.pack<int>(static_cast<int>(request.kind));
            buffer.pack<unsigned>(request.resolvedIndex);
          }
        });

    std::vector<Request> received;
    stk::unpack_communications(requestComm,
        [&](int proc)
        {
          stk::CommBuffer & buffer = requestComm.recv_buffer(proc);
          Request & request = received.emplace_back();
          int kind = 0;
          request.proc = proc;
          buffer.unpack<unsigned>(request.nodeIndex);
          buffer.unpack<int>(kind);
          buffer.unpack<unsigned>(request.resolvedIndex);
          request.kind = static_cast<ClusterRequest>(kind);
        });

    stk::CommSparse replyComm(myComm);
    stk::pack_and_communicate(replyComm,
        [&]()
        {
          for (const Request & request : received)
          {
            stk::CommBuffer & buffer = replyComm.send_buffer(request.proc);
            buffer.pack<int>(static_cast<int>(request.kind));
            buffer.pack<unsigned>(request.resolvedIndex);
            if (ClusterRequest::FACETS == request.kind)
              pack_local_facets(buffer, request.nodeIndex);
            else
            {
              std::vector<double> childValues;
              append_cluster_values(local_cluster(request.nodeIndex + 1), childValues);
              append_cluster_values(local_cluster(myLocalTree.nodes()[request.nodeIndex].rightIndex), childValues);
              buffer.pack<double>(childValues.data(), childValues.size());
            }
          }
        });

    std::vector<unsigned> children;
    stk::unpack_communications(replyComm,
        [&](int proc)
        {
          stk::CommBuffer & buffer = replyComm.recv_buffer(proc);
          int kind = 0;
          unsigned resolvedIndex = 0;
          buffer.unpack<int>(kind);
          buffer.unpack<unsigned>(resolvedIndex);
          if (ClusterRequest::FACETS == static_cast<ClusterRequest>(kind))
            unpack_remote_facets(buffer, myRemoteClusters[resolvedIndex]);
          else
          {
            std::vector<double> childValues(2 * numClusterValues);
            buffer.unpack<double>(childValues.data(), childValues.size());
            const unsigned firstChild = myRemoteClusters.size();
            for (const Cluster & child : clusters_from_values<Approximation>(childValues))
            {
              children.push_back(myRemoteClusters.size());
              myRemoteClusters.push_back(ResolvedCluster{child});
            }
            myRemoteClusters[resolvedIndex].firstChild = firstChild;
          }
        });
    return children;
  }

  static constexpr size_t leafSize = 16;

  stk::ParallelMachine myComm;
  double myTheta;
  OWNED_OPS myOwnedOps;
  ARRAY_OPS myRemoteFacetOps;
  std::vector<unsigned> myOwnedFacets;
  LocalTree myLocalTree;
  int myFacetOrientation{1};
  std::vector<ResolvedCluster> myRemoteClusters;
  std::vector<unsigned> myRemoteRoots;
  std::vector<RemoteFacet> myRemoteFacets;
};

}

std::unique_ptr<DistributedWindingNumber> DistributedWindingNumber::build(const FacetMesh & mesh, const BoundingBox & queryBbox, const double theta)
{
  if (3 == mesh.spatial_dimension())
    return std::make_unique<DistributedWindingNumberImpl<FacetMeshTriangleWindingNumberOps, WindingNumberArrayFacetOps>>(mesh, queryBbox, theta);
  return std::make_unique<DistributedWindingNumberImpl<FacetMeshSegmentWindingNumberOps, WindingNumberArraySegmentOps>>(mesh, queryBbox, theta);
}

}
