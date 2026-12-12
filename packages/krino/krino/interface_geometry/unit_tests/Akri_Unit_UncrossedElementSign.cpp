// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_AnalyticSurf.hpp>
#include <Akri_BoundingBox.hpp>
#include <Akri_CSG_Surface.hpp>
#include <Akri_CSG_Tree.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_UncrossedElementSign.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/Parallel.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// The side of an element none of whose edges a surface crosses, when every node (or all but some) is on the
// surface: elements inscribed in circles, cylinders and spheres (analytic and faceted), outside or inside them, and
// spanning the shells between concentric ones, with nodes on the surface or captured within the edge tolerance off
// it.  The expected side is that of an interior lattice of the element; an element the surface cuts (neither side
// has 90% of the lattice) has no right answer and is only reported.

namespace krino {

namespace {

constexpr double uncrossedSignEdgeTol = 0.1;  // the edge tolerance a node can be captured within, times the edge length

// A deterministic generator of doubles in [0, 1), the same on every platform (splitmix64).
class UncrossedSignRandom
{
public:
  explicit UncrossedSignRandom(const uint64_t seed) : myState(seed) {}
  double uniform()
  {
    uint64_t z = (myState += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    return double(z >> 11) * (1. / 9007199254740992.);
  }
  double uniform(const double lo, const double hi) { return lo + (hi - lo) * uniform(); }
private:
  uint64_t myState;
};

stk::math::Vector3d uncrossed_sign_unit_vector(UncrossedSignRandom & random, const unsigned dim)
{
  while (true)
  {
    const stk::math::Vector3d v(random.uniform(-1., 1.), random.uniform(-1., 1.), (dim == 3) ? random.uniform(-1., 1.) : 0.);
    const double length = v.length();
    if (length > 0.1 && length < 1.) return v / length;
  }
}

// Two unit vectors perpendicular to the unit vector u and to each other.
std::pair<stk::math::Vector3d, stk::math::Vector3d> uncrossed_sign_tangents(const stk::math::Vector3d & u)
{
  const stk::math::Vector3d other = (std::abs(u[0]) < 0.9) ? stk::math::Vector3d(1, 0, 0) : stk::math::Vector3d(0, 1, 0);
  stk::math::Vector3d t1 = Cross(u, other);
  t1 /= t1.length();
  return {t1, Cross(u, t1)};
}

// A direction within angle maxAngle of the unit vector axis (in the xy plane in 2D).
stk::math::Vector3d uncrossed_sign_direction_near(UncrossedSignRandom & random, const stk::math::Vector3d & axis, const double maxAngle, const unsigned dim)
{
  if (dim == 2)
  {
    const double angle = std::atan2(axis[1], axis[0]) + random.uniform(-maxAngle, maxAngle);
    return stk::math::Vector3d(std::cos(angle), std::sin(angle), 0.);
  }
  const auto [t1, t2] = uncrossed_sign_tangents(axis);
  const double polar = maxAngle * std::sqrt(random.uniform());
  const double azimuth = random.uniform(0., 2. * M_PI);
  return std::cos(polar) * axis + std::sin(polar) * (std::cos(azimuth) * t1 + std::sin(azimuth) * t2);
}

double uncrossed_sign_max_edge_length(const std::vector<stk::math::Vector3d> & nodes)
{
  double h = 0.;
  for (size_t a = 0; a < nodes.size(); ++a)
    for (size_t b = a + 1; b < nodes.size(); ++b)
      h = std::max(h, (nodes[a] - nodes[b]).length());
  return h;
}

// The area of a triangle or the volume of a tet.
double uncrossed_sign_measure(const std::vector<stk::math::Vector3d> & nodes)
{
  if (nodes.size() == 3)
    return 0.5 * Cross(nodes[1] - nodes[0], nodes[2] - nodes[0]).length();
  return std::abs(Dot(nodes[1] - nodes[0], Cross(nodes[2] - nodes[0], nodes[3] - nodes[0]))) / 6.;
}

// The fraction of an interior lattice of the element (barycentric i/L, all positive) on the negative side.
double uncrossed_sign_negative_fraction_on_lattice(const Surface & surface, const std::vector<stk::math::Vector3d> & nodes, const int L)
{
  int count = 0;
  int numNegative = 0;
  for (int i = 1; i < L; ++i)
    for (int j = 1; i + j < L; ++j)
    {
      if (nodes.size() == 3)
      {
        const int k = L - i - j;
        const stk::math::Vector3d pt = (i * nodes[0] + j * nodes[1] + k * nodes[2]) / double(L);
        numNegative += (surface.point_signed_distance(pt) < 0.) ? 1 : 0;
        ++count;
        continue;
      }
      for (int k = 1; i + j + k < L; ++k)
      {
        const int l = L - i - j - k;
        const stk::math::Vector3d pt = (i * nodes[0] + j * nodes[1] + k * nodes[2] + l * nodes[3]) / double(L);
        numNegative += (surface.point_signed_distance(pt) < 0.) ? 1 : 0;
        ++count;
      }
    }
  return double(numNegative) / count;
}

// The negative fraction of the element, on a lattice of 12 a side, or 24 near the fractions (10% and 90%) that
// separate clear elements from cut ones.
double uncrossed_sign_negative_fraction(const Surface & surface, const std::vector<stk::math::Vector3d> & nodes)
{
  const double coarse = uncrossed_sign_negative_fraction_on_lattice(surface, nodes, 12);
  const bool isNearThreshold = std::abs(coarse - 0.1) < 0.05 || std::abs(coarse - 0.9) < 0.05;
  return isNearThreshold ? uncrossed_sign_negative_fraction_on_lattice(surface, nodes, 24) : coarse;
}

// The sides given for the elements of a family, against those of their lattices.
class UncrossedSignTally
{
public:
  explicit UncrossedSignTally(const std::string & name) : myName(name) {}

  void add(const Surface & surface, const std::vector<stk::math::Vector3d> & nodes, const std::vector<bool> & isNodeOnInterface)
  {
    const double h = uncrossed_sign_max_edge_length(nodes);
    if (uncrossed_sign_measure(nodes) <= 1.e-9 * std::pow(h, nodes.size() - 1))
    {
      ++myNumDegenerate;
      return;
    }
    const double negativeFraction = uncrossed_sign_negative_fraction(surface, nodes);
    const int sign = uncrossed_element_sign(surface, nodes, isNodeOnInterface);
    if (negativeFraction > 0.1 && negativeFraction < 0.9)
    {
      ++myNumCut;
      if (sign != ((negativeFraction > 0.5) ? -1 : 1)) ++myNumCutNotMajority;
      return;
    }
    ++myNumClear;
    const int expectedSign = (negativeFraction >= 0.9) ? -1 : 1;
    if (sign != expectedSign && myNumWrong++ < 3)
    {
      std::ostringstream os;
      os << (myNumWrong > 1 ? "\n    " : "");
      os << std::setprecision(17) << myName << ": sign " << sign << " for an element " << 100. * negativeFraction
         << "% negative, nodes";
      for (size_t n = 0; n < nodes.size(); ++n)
        os << " (" << nodes[n][0] << ", " << nodes[n][1] << ", " << nodes[n][2] << (isNodeOnInterface[n] ? ", on" : ", off")
           << ", d=" << surface.point_signed_distance(nodes[n]) << ")";
      myFirstWrong += os.str();
    }
  }

  // By the specification, for an element with every node on a face of the shell between concentric circles or spheres
  // (isInner gives each node's face): one spanning both faces is in the shell, one on a single face on the side of
  // the clear (90%) majority of it, and neither is scored where it is ambiguous -- a node nearer the other face than
  // its own (a capture that crossed the shell), or an edge crossing a face other than at its nodes (within
  // captureTol of an end, and only the end node's own face) -- nor for a single face without a clear majority.
  void add_on_shell_faces(const Surface & surface, const std::vector<stk::math::Vector3d> & nodes, const double innerRadius,
      const double outerRadius, const std::vector<bool> & isInner, const double captureTol)
  {
    const double h = uncrossed_sign_max_edge_length(nodes);
    if (uncrossed_sign_measure(nodes) <= 1.e-9 * std::pow(h, nodes.size() - 1))
    {
      ++myNumDegenerate;
      return;
    }
    auto is_nearer_inner = [&](const stk::math::Vector3d & x)
    {
      const double r = x.length();
      return std::abs(r - innerRadius) < std::abs(r - outerRadius);
    };
    for (size_t n = 0; n < nodes.size(); ++n)
      if (is_nearer_inner(nodes[n]) != isInner[n])
      {
        ++myNumAmbiguous;
        return;
      }
    for (size_t a = 0; a < nodes.size(); ++a)
      for (size_t b = a + 1; b < nodes.size(); ++b)
        if (edge_crosses_other_than_at_its_nodes(surface, nodes[a], nodes[b], isInner[a], isInner[b], is_nearer_inner, captureTol))
        {
          ++myNumHiddenCrossing;
          return;
        }
    const bool isSpanning = std::any_of(isInner.begin(), isInner.end(), [](bool inner) { return inner; }) &&
        std::any_of(isInner.begin(), isInner.end(), [](bool inner) { return !inner; });
    const std::vector<bool> allOn(nodes.size(), true);
    const int sign = uncrossed_element_sign(surface, nodes, allOn);
    int expectedSign = -1;
    double negativeFraction = 1.;
    if (!isSpanning)
    {
      negativeFraction = uncrossed_sign_negative_fraction(surface, nodes);
      if (negativeFraction > 0.1 && negativeFraction < 0.9)
      {
        ++myNumCut;
        if (sign != ((negativeFraction > 0.5) ? -1 : 1)) ++myNumCutNotMajority;
        return;
      }
      expectedSign = (negativeFraction >= 0.9) ? -1 : 1;
    }
    ++myNumClear;
    if (sign != expectedSign && myNumWrong++ < 3)
    {
      std::ostringstream os;
      os << (myNumWrong > 1 ? "\n    " : "");
      os << std::setprecision(17) << myName << ": sign " << sign << " for an element " << (isSpanning ? "spanning the shell" : "on one face")
         << ", " << 100. * negativeFraction << "% negative, nodes";
      for (size_t n = 0; n < nodes.size(); ++n)
        os << " (" << nodes[n][0] << ", " << nodes[n][1] << ", " << nodes[n][2] << (isInner[n] ? ", inner" : ", outer")
           << ", d=" << surface.point_signed_distance(nodes[n]) << ")";
      myFirstWrong += os.str();
    }
  }

  // Every element whose side is clear has it, and there are enough of them to mean something.
  void expect_clear_elements_right(const size_t minNumClear) const
  {
    if (0 == stk::parallel_machine_rank(MPI_COMM_WORLD))
      std::cout << "  " << myName << ": " << myNumClear << " clear (" << myNumWrong << " wrong), " << myNumCut
                << " cut by the surface (" << myNumCutNotMajority << " not on the majority side), " << myNumDegenerate
                << " degenerate, " << myNumAmbiguous << " ambiguous captures, " << myNumHiddenCrossing
                << " with an edge crossing other than at its nodes" << std::endl;
    EXPECT_EQ(0u, myNumWrong) << myNumWrong << " of " << myNumClear << " wrong; the first: " << myFirstWrong;
    EXPECT_LE(minNumClear, myNumClear) << myName;
  }

private:
  template <class IS_NEARER_INNER>
  static bool edge_crosses_other_than_at_its_nodes(const Surface & surface, const stk::math::Vector3d & x0,
      const stk::math::Vector3d & x1, const bool isInner0, const bool isInner1, const IS_NEARER_INNER & is_nearer_inner, const double captureTol)
  {
    constexpr int numIntervals = 400;
    stk::math::Vector3d prevPt = x0;
    int prevSign = (surface.point_signed_distance(x0) < 0.) ? -1 : 1;
    for (int i = 1; i <= numIntervals; ++i)
    {
      const double t = double(i) / numIntervals;
      const stk::math::Vector3d pt = (1. - t) * x0 + t * x1;
      const int sign = (surface.point_signed_distance(pt) < 0.) ? -1 : 1;
      if (sign != prevSign)
      {
        const double tCrossing = t - 0.5 / numIntervals;
        const bool isInnerCrossing = is_nearer_inner(0.5 * (prevPt + pt));
        const bool isCapturedBy0 = tCrossing <= captureTol && isInnerCrossing == isInner0;
        const bool isCapturedBy1 = tCrossing >= 1. - captureTol && isInnerCrossing == isInner1;
        if (!isCapturedBy0 && !isCapturedBy1) return true;
      }
      prevSign = sign;
      prevPt = pt;
    }
    return false;
  }

  std::string myName;
  size_t myNumAmbiguous = 0;
  size_t myNumHiddenCrossing = 0;
  size_t myNumClear = 0;
  size_t myNumWrong = 0;
  size_t myNumCut = 0;
  size_t myNumCutNotMajority = 0;
  size_t myNumDegenerate = 0;
  std::string myFirstWrong;
};

const BoundingBox uncrossedSignQueryBox(stk::math::Vector3d(-3, -3, -3), stk::math::Vector3d(3, 3, 3));

void uncrossed_sign_prepare(Surface & surface)
{
  surface.prepare_to_compute(0., uncrossedSignQueryBox, 0.);
}

// The circle of the radius in the xy plane, as a cylinder along z (2D, or a 3D cylinder), and the sphere.
std::shared_ptr<Surface> uncrossed_sign_cylinder(const double radius, const int sign)
{
  auto cylinder = std::make_shared<Cylinder>(stk::math::Vector3d(0, 0, -10), stk::math::Vector3d(0, 0, 10), radius, sign);
  uncrossed_sign_prepare(*cylinder);
  return cylinder;
}

std::shared_ptr<Surface> uncrossed_sign_sphere(const double radius, const int sign)
{
  auto sphere = std::make_shared<Sphere>(stk::math::Vector3d(0, 0, 0), radius, sign);
  uncrossed_sign_prepare(*sphere);
  return sphere;
}

// The shell between the concentric circles (2D) or spheres of the radii as one surface, negative in the shell.
std::shared_ptr<Surface> uncrossed_sign_shell(const unsigned dim, const double innerRadius, const double outerRadius)
{
  auto outer = (dim == 2) ? uncrossed_sign_cylinder(outerRadius, 1) : uncrossed_sign_sphere(outerRadius, 1);
  auto inner = (dim == 2) ? uncrossed_sign_cylinder(innerRadius, 1) : uncrossed_sign_sphere(innerRadius, 1);
  auto shell = std::make_shared<CSG_Surface>(CSGTree::subtract(outer, inner));
  uncrossed_sign_prepare(*shell);
  return shell;
}

// The vertices and facets of a polygon of numSides inscribed in the circle (2D, segments), or of an icosahedron
// subdivided numSubdivisions times and projected onto the sphere (3D), each facet given counterclockwise or
// reversed.
void uncrossed_sign_append_faceted_circle_or_sphere(const unsigned dim,
    const double radius,
    const int numSidesOrSubdivisions,
    const bool reversed,
    std::vector<stk::math::Vector3d> & vertices,
    std::vector<std::array<unsigned, 3>> & facets)
{
  const unsigned first = vertices.size();
  if (dim == 2)
  {
    for (int i = 0; i < numSidesOrSubdivisions; ++i)
    {
      const double angle = 2. * M_PI * i / numSidesOrSubdivisions;
      vertices.emplace_back(radius * std::cos(angle), radius * std::sin(angle), 0.);
    }
    for (int i = 0; i < numSidesOrSubdivisions; ++i)
    {
      const unsigned a = first + i;
      const unsigned b = first + (i + 1) % numSidesOrSubdivisions;
      facets.push_back(reversed ? std::array<unsigned, 3>{b, a, 0} : std::array<unsigned, 3>{a, b, 0});
    }
    return;
  }
  const double p = (1. + std::sqrt(5.)) / 2.;
  std::vector<stk::math::Vector3d> v{{-1, p, 0}, {1, p, 0}, {-1, -p, 0}, {1, -p, 0}, {0, -1, p}, {0, 1, p},
      {0, -1, -p}, {0, 1, -p}, {p, 0, -1}, {p, 0, 1}, {-p, 0, -1}, {-p, 0, 1}};
  std::vector<std::array<unsigned, 3>> f{{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9},
      {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9},
      {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
  for (int s = 0; s < numSidesOrSubdivisions; ++s)
  {
    std::map<std::pair<unsigned, unsigned>, unsigned> midpoints;
    auto midpoint = [&](const unsigned a, const unsigned b)
    {
      const std::pair<unsigned, unsigned> key(std::min(a, b), std::max(a, b));
      auto it = midpoints.find(key);
      if (it != midpoints.end()) return it->second;
      v.push_back(0.5 * (v[a] + v[b]));
      return midpoints[key] = v.size() - 1;
    };
    std::vector<std::array<unsigned, 3>> refined;
    for (const auto & t : f)
    {
      const unsigned ab = midpoint(t[0], t[1]), bc = midpoint(t[1], t[2]), ca = midpoint(t[2], t[0]);
      refined.push_back({t[0], ab, ca});
      refined.push_back({t[1], bc, ab});
      refined.push_back({t[2], ca, bc});
      refined.push_back({ab, bc, ca});
    }
    f.swap(refined);
  }
  for (const auto & x : v)
    vertices.push_back(radius * x / x.length());
  for (const auto & t : f)
    facets.push_back(reversed ? std::array<unsigned, 3>{first + t[0], first + t[2], first + t[1]}
                              : std::array<unsigned, 3>{first + t[0], first + t[1], first + t[2]});
}

// The faceted circle or sphere (radius outerRadius), or the shell between it and a concentric one inside it, negative
// inside the circle or sphere or in the shell.  Processor 0 owns the facets.  The orientation that is negative inside
// is found by trying it.
std::shared_ptr<MeshFacetedSurface> uncrossed_sign_faceted(const unsigned dim, const int numSidesOrSubdivisions, const double outerRadius, const double innerRadius = 0.)
{
  const bool ownsFacets = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  for (const bool reversed : {false, true})
  {
    std::vector<stk::math::Vector3d> vertices;
    std::vector<std::array<unsigned, 3>> facets;
    uncrossed_sign_append_faceted_circle_or_sphere(dim, outerRadius, numSidesOrSubdivisions, reversed, vertices, facets);
    if (innerRadius > 0.)
      uncrossed_sign_append_faceted_circle_or_sphere(dim, innerRadius, numSidesOrSubdivisions, !reversed, vertices, facets);
    auto surface = std::make_shared<MeshFacetedSurface>(MPI_COMM_WORLD, dim, vertices, ownsFacets ? facets : std::vector<std::array<unsigned, 3>>{});
    uncrossed_sign_prepare(*surface);
    const stk::math::Vector3d insidePoint(0.5 * (outerRadius + innerRadius), 0., 0.);
    if (surface->point_signed_distance(insidePoint) < 0.)
      return surface;
  }
  ADD_FAILURE() << "no orientation of the faceted surface is negative inside";
  return nullptr;
}

// A point on the circle or sphere of the radius (on the faceted surface if given, at its closest point).
stk::math::Vector3d uncrossed_sign_point_on(const double radius, const stk::math::Vector3d & direction, const MeshFacetedSurface * faceted)
{
  const stk::math::Vector3d pt = radius * direction;
  return faceted ? faceted->closest_point(pt) : pt;
}

// The element of dim+1 nodes, numInner of them on the inner circle or sphere (radius innerRadius) and the rest on the
// outer one, in directions within maxAngle of a random axis, each node on the interface moved by up to
// captureFraction times the element's longest edge along its radius, either way.
std::vector<stk::math::Vector3d> uncrossed_sign_element(UncrossedSignRandom & random,
    const unsigned dim,
    const double outerRadius,
    const double innerRadius,
    const unsigned numInner,
    const double maxAngle,
    const double captureFraction,
    const MeshFacetedSurface * faceted)
{
  const stk::math::Vector3d axis = uncrossed_sign_unit_vector(random, dim);
  std::vector<stk::math::Vector3d> nodes;
  for (unsigned n = 0; n < dim + 1; ++n)
  {
    const stk::math::Vector3d direction = uncrossed_sign_direction_near(random, axis, maxAngle, dim);
    nodes.push_back(uncrossed_sign_point_on((n < numInner) ? innerRadius : outerRadius, direction, faceted));
  }
  if (captureFraction > 0.)
  {
    const double h = uncrossed_sign_max_edge_length(nodes);
    for (auto & node : nodes)
      node += random.uniform(-captureFraction, captureFraction) * h * (node / node.length());
  }
  return nodes;
}

// The element of 4 nodes on the cylinder of the radius along z, at angles within maxAngle of a random one and heights
// within maxAngle times the radius.
std::vector<stk::math::Vector3d> uncrossed_sign_element_on_cylinder(UncrossedSignRandom & random, const double radius, const double maxAngle)
{
  const double angle0 = random.uniform(0., 2. * M_PI);
  const double z0 = random.uniform(-1., 1.);
  std::vector<stk::math::Vector3d> nodes;
  for (unsigned n = 0; n < 4; ++n)
  {
    const double angle = angle0 + random.uniform(-maxAngle, maxAngle);
    nodes.emplace_back(radius * std::cos(angle), radius * std::sin(angle), z0 + radius * random.uniform(-maxAngle, maxAngle));
  }
  return nodes;
}

// A point on the sphere of the radius, in the direction of the unit vector axis moved by (a, b) times the tangents.
stk::math::Vector3d uncrossed_sign_point_at_offset(const double radius, const stk::math::Vector3d & axis, const double a, const double b)
{
  const auto [t1, t2] = uncrossed_sign_tangents(axis);
  const stk::math::Vector3d v = axis + a * t1 + b * t2;
  return radius * v / v.length();
}

// A tet with a base of 3 nodes on the sphere of radius baseRadius, within spread of a random axis, and its apex on the
// sphere of radius apexRadius, lateral times spread off the axis.
std::vector<stk::math::Vector3d> uncrossed_sign_base_and_apex(UncrossedSignRandom & random, const double baseRadius, const double apexRadius, const double spread, const double lateral)
{
  const stk::math::Vector3d axis = uncrossed_sign_unit_vector(random, 3);
  std::vector<stk::math::Vector3d> nodes;
  for (int n = 0; n < 3; ++n)
  {
    const double angle = random.uniform(0., 2. * M_PI);
    nodes.push_back(uncrossed_sign_point_at_offset(baseRadius, axis, spread * std::cos(angle), spread * std::sin(angle)));
  }
  const double angle = random.uniform(0., 2. * M_PI);
  nodes.push_back(uncrossed_sign_point_at_offset(apexRadius, axis, lateral * spread * std::cos(angle), lateral * spread * std::sin(angle)));
  return nodes;
}

// A tet with an edge of the length on the outer sphere and one on the inner sphere, across it and offset along the
// shell by offset times the length, as a sliver crossing a thin wall diagonally.
std::vector<stk::math::Vector3d> uncrossed_sign_diagonal_sliver(UncrossedSignRandom & random, const double innerRadius, const double outerRadius, const double length, const double offset)
{
  const stk::math::Vector3d axis = uncrossed_sign_unit_vector(random, 3);
  const double a = random.uniform(0., 2. * M_PI);
  const double b = a + random.uniform(0.3, M_PI - 0.3);
  const double ox = offset * length * std::cos(a + 1.), oy = offset * length * std::sin(a + 1.);
  const double ax = 0.5 * length * std::cos(a), ay = 0.5 * length * std::sin(a);
  const double bx = 0.5 * length * std::cos(b), by = 0.5 * length * std::sin(b);
  return {uncrossed_sign_point_at_offset(outerRadius, axis, ax, ay), uncrossed_sign_point_at_offset(outerRadius, axis, -ax, -ay),
      uncrossed_sign_point_at_offset(innerRadius, axis, ox + bx, oy + by), uncrossed_sign_point_at_offset(innerRadius, axis, ox - bx, oy - by)};
}

// Each node moved by up to captureFraction times the element's longest edge along its radius, either way.
void uncrossed_sign_capture(UncrossedSignRandom & random, const double captureFraction, std::vector<stk::math::Vector3d> & nodes)
{
  if (captureFraction == 0.) return;
  const double h = uncrossed_sign_max_edge_length(nodes);
  for (auto & node : nodes)
    node += random.uniform(-captureFraction, captureFraction) * h * (node / node.length());
}

constexpr unsigned uncrossedSignNumPerFamily = 200;

// How near an end a crossing of the end node's own face counts as captured by it: next to it for a node on its face,
// or within the capture distance for one captured off it.
double uncrossed_sign_capture_tol(const double captureFraction)
{
  return (captureFraction > 0.) ? captureFraction : 0.005;
}

std::vector<bool> uncrossed_sign_first_inner(const unsigned numNodes, const unsigned numInner)
{
  std::vector<bool> isInner(numNodes, false);
  for (unsigned n = 0; n < numInner; ++n) isInner[n] = true;
  return isInner;
}
constexpr unsigned uncrossedSignNumPerFacetedFamily = 50;
const std::vector<double> uncrossedSignMaxAngles{1.e-3, 1.e-2, 0.1, 0.4, 1.};

void expect_inscribed_elements_right(const unsigned dim, const MeshFacetedSurface * faceted, const Surface & surface, const double radius, const double captureFraction, const std::string & name, const std::vector<double> & maxAngles, const size_t minNumClear)
{
  const std::vector<bool> allOn(dim + 1, true);
  const unsigned numPerFamily = faceted ? uncrossedSignNumPerFacetedFamily : uncrossedSignNumPerFamily;
  for (const double maxAngle : maxAngles)
  {
    UncrossedSignRandom random(17);
    UncrossedSignTally tally(name + ", max angle " + std::to_string(maxAngle));
    for (unsigned i = 0; i < numPerFamily; ++i)
      tally.add(surface, uncrossed_sign_element(random, dim, radius, radius, 0, maxAngle, captureFraction, faceted), allOn);
    tally.expect_clear_elements_right(minNumClear);
  }
}

}

// Inscribed in a circle or sphere: every node on it, the element inside, negative for the sign 1 and positive for -1.
TEST(UncrossedElementSign, inscribedInCircleOrSphere_inside)
{
  for (const unsigned dim : {2u, 3u})
    for (const int sign : {1, -1})
    {
      const auto surface = (dim == 2) ? uncrossed_sign_cylinder(1., sign) : uncrossed_sign_sphere(1., sign);
      expect_inscribed_elements_right(dim, nullptr, *surface, 1., 0., std::to_string(dim) + "D sign " + std::to_string(sign), uncrossedSignMaxAngles, uncrossedSignNumPerFamily / 2);
    }
}

// Every node on a 3D cylinder, which is straight along its axis.
TEST(UncrossedElementSign, onCylinder_inside)
{
  for (const int sign : {1, -1})
  {
    const auto cylinder = uncrossed_sign_cylinder(1., sign);
    for (const double maxAngle : uncrossedSignMaxAngles)
    {
      UncrossedSignRandom random(23);
      UncrossedSignTally tally("cylinder sign " + std::to_string(sign) + ", max angle " + std::to_string(maxAngle));
      for (unsigned i = 0; i < uncrossedSignNumPerFamily; ++i)
        tally.add(*cylinder, uncrossed_sign_element_on_cylinder(random, 1., maxAngle), {true, true, true, true});
      tally.expect_clear_elements_right(uncrossedSignNumPerFamily / 2);
    }
  }
}

// Nodes captured within the edge tolerance off the circle or sphere, inside or outside it.
TEST(UncrossedElementSign, capturedNearCircleOrSphere_inside)
{
  for (const unsigned dim : {2u, 3u})
  {
    const auto surface = (dim == 2) ? uncrossed_sign_cylinder(1., 1) : uncrossed_sign_sphere(1., 1);
    expect_inscribed_elements_right(dim, nullptr, *surface, 1., uncrossedSignEdgeTol, std::to_string(dim) + "D captured", uncrossedSignMaxAngles, uncrossedSignNumPerFamily / 4);
  }
}

// In the shell between concentric circles or spheres, as one surface: the nodes on its two faces in every split, from
// all on the inner face (the element inside the inner circle or sphere, outside the shell) to all on the outer one, with
// shells as thick as the element down to much thinner, the nodes on the faces or captured off them.
TEST(UncrossedElementSign, concentricShell_insideOrOutside)
{
  for (const unsigned dim : {2u, 3u})
    for (const double captureFraction : {0., uncrossedSignEdgeTol})
      for (const double maxAngle : {0.01, 0.1, 0.2, 0.4, 0.7})
        for (const double thicknessOverSize : {1., 0.3, 0.1, 0.03, 0.01})
        {
          const double outerRadius = 1.;
          const double elementSize = 2. * std::sin(maxAngle) * outerRadius;
          const double innerRadius = outerRadius - thicknessOverSize * elementSize;
          if (innerRadius < 0.1 * outerRadius) continue;
          const auto shell = uncrossed_sign_shell(dim, innerRadius, outerRadius);
          for (unsigned numInner = 0; numInner <= dim + 1; ++numInner)
          {
            std::ostringstream name;
            name << dim << "D shell " << thicknessOverSize << " of the element thick, max angle " << maxAngle << ", "
                 << numInner << " nodes inner" << (captureFraction > 0. ? ", captured" : "");
            UncrossedSignRandom random(31 + numInner);
            UncrossedSignTally tally(name.str());
            for (unsigned i = 0; i < uncrossedSignNumPerFamily; ++i)
              tally.add_on_shell_faces(*shell, uncrossed_sign_element(random, dim, outerRadius, innerRadius, numInner, maxAngle, captureFraction, nullptr),
                  innerRadius, outerRadius, uncrossed_sign_first_inner(dim + 1, numInner), uncrossed_sign_capture_tol(captureFraction));
            tally.expect_clear_elements_right(0);
          }
        }
}

// Inscribed in a faceted circle or sphere, the nodes at the closest points on its facets (as nodes snapped to it): the
// elements spanning a few facets, as large as a facet, and within one (flat, so only those with a node at a vertex
// have volume), the nodes on the facets or captured off them.
TEST(UncrossedElementSign, inscribedInFacetedCircleOrSphere_inside)
{
  for (const unsigned dim : {2u, 3u})
  {
    const int resolution = (dim == 2) ? 64 : 3;  // 64 sides, or 1280 facets about 0.12 apart
    const double facetAngle = (dim == 2) ? 2. * M_PI / 64 : 0.12;
    const auto faceted = uncrossed_sign_faceted(dim, resolution, 1.);
    ASSERT_TRUE(faceted);
    for (const double captureFraction : {0., uncrossedSignEdgeTol})
      expect_inscribed_elements_right(dim, faceted.get(), *faceted, 1., captureFraction,
          std::to_string(dim) + "D faceted" + (captureFraction > 0. ? ", captured" : ""),
          {0.5 * facetAngle, facetAngle, 3. * facetAngle}, 1);
  }
}

// In the shell between concentric faceted circles or spheres, as one faceted surface.
TEST(UncrossedElementSign, concentricFacetedShell_insideOrOutside)
{
  for (const unsigned dim : {2u, 3u})
  {
    const int resolution = (dim == 2) ? 64 : 3;
    const double facetAngle = (dim == 2) ? 2. * M_PI / 64 : 0.12;
    for (const double thicknessOverSize : {1., 0.3, 0.1})
      for (const double captureFraction : {0., uncrossedSignEdgeTol})
      {
        const double maxAngle = facetAngle;
        const double outerRadius = 1.;
        const double innerRadius = outerRadius - thicknessOverSize * 2. * std::sin(maxAngle) * outerRadius;
        const auto shell = uncrossed_sign_faceted(dim, resolution, outerRadius, innerRadius);
        ASSERT_TRUE(shell);
        for (unsigned numInner = 0; numInner <= dim + 1; ++numInner)
        {
          std::ostringstream name;
          name << dim << "D faceted shell " << thicknessOverSize << " of the element thick, " << numInner << " nodes inner"
               << (captureFraction > 0. ? ", captured" : "");
          UncrossedSignRandom random(41 + numInner);
          UncrossedSignTally tally(name.str());
          for (unsigned i = 0; i < uncrossedSignNumPerFacetedFamily; ++i)
          {
            // the nodes on the faceted faces: the closest points on the shell's facets to points on the circles or spheres
            std::vector<stk::math::Vector3d> nodes = uncrossed_sign_element(random, dim, outerRadius, innerRadius, numInner, maxAngle, 0., nullptr);
            for (auto & node : nodes)
              node = shell->closest_point(node);
            if (captureFraction > 0.)
            {
              const double h = uncrossed_sign_max_edge_length(nodes);
              for (auto & node : nodes)
                node += random.uniform(-captureFraction, captureFraction) * h * (node / node.length());
            }
            tally.add_on_shell_faces(*shell, nodes, innerRadius, outerRadius, uncrossed_sign_first_inner(dim + 1, numInner), uncrossed_sign_capture_tol(captureFraction));
          }
          tally.expect_clear_elements_right(0);
        }
      }
  }
}

// A wide base of 3 nodes on one face of a 3D shell and the apex on the other: as the base spreads (the element larger
// than the curvature allows), its middle leaves the shell on one side while its edges to the apex cross it, the
// nodes on the faces or captured off them.
TEST(UncrossedElementSign, wideBaseOnOneFaceOfShellApexOnTheOther_insideOrOutside)
{
  for (const bool isBaseInner : {true, false})
    for (const double spread : {0.05, 0.2, 0.4})
      for (const double thicknessOverBase : {0.3, 0.1, 0.03})
        for (const double lateral : {0., 1., 1.5})
          for (const double captureFraction : {0., uncrossedSignEdgeTol})
          {
            const double outerRadius = 1.;
            const double innerRadius = outerRadius - thicknessOverBase * 2. * spread;
            const auto shell = uncrossed_sign_shell(3, innerRadius, outerRadius);
            std::ostringstream name;
            name << "base " << (isBaseInner ? "inner" : "outer") << " spread " << spread << ", shell " << thicknessOverBase
                 << " of the base thick, apex " << lateral << " off" << (captureFraction > 0. ? ", captured" : "");
            UncrossedSignRandom random(53);
            UncrossedSignTally tally(name.str());
            for (unsigned i = 0; i < uncrossedSignNumPerFamily / 4; ++i)
            {
              std::vector<stk::math::Vector3d> nodes = isBaseInner ? uncrossed_sign_base_and_apex(random, innerRadius, outerRadius, spread, lateral)
                                                                   : uncrossed_sign_base_and_apex(random, outerRadius, innerRadius, spread, lateral);
              uncrossed_sign_capture(random, captureFraction, nodes);
              tally.add_on_shell_faces(*shell, nodes, innerRadius, outerRadius, {isBaseInner, isBaseInner, isBaseInner, !isBaseInner},
                  uncrossed_sign_capture_tol(captureFraction));
            }
            tally.expect_clear_elements_right(0);
          }
}

// A sliver crossing a 3D shell diagonally, an edge on each face, the edges offset along the shell, as in thin walls.
TEST(UncrossedElementSign, diagonalSliverAcrossShell_insideOrOutside)
{
  for (const double length : {0.05, 0.2, 0.4})
    for (const double offset : {0., 0.5, 1., 2.})
      for (const double thicknessOverLength : {1., 0.3, 0.1, 0.03})
        for (const double captureFraction : {0., uncrossedSignEdgeTol})
        {
          const double outerRadius = 1.;
          const double innerRadius = outerRadius - thicknessOverLength * length;
          const auto shell = uncrossed_sign_shell(3, innerRadius, outerRadius);
          std::ostringstream name;
          name << "sliver " << length << " long, offset " << offset << ", shell " << thicknessOverLength << " of it thick"
               << (captureFraction > 0. ? ", captured" : "");
          UncrossedSignRandom random(59);
          UncrossedSignTally tally(name.str());
          for (unsigned i = 0; i < uncrossedSignNumPerFamily / 4; ++i)
          {
            std::vector<stk::math::Vector3d> nodes = uncrossed_sign_diagonal_sliver(random, innerRadius, outerRadius, length, offset);
            uncrossed_sign_capture(random, captureFraction, nodes);
            tally.add_on_shell_faces(*shell, nodes, innerRadius, outerRadius, {false, false, true, true}, uncrossed_sign_capture_tol(captureFraction));
          }
          tally.expect_clear_elements_right(0);
        }
}

// An element on 3 nodes of the inner face of a shell thinner than it and 1 on the outer face, mostly inside the
// inner sphere (outside the shell): in the shell, as an element spanning a layer keeps it rather than opening a hole
// in it, though most of its volume is outside it.
TEST(UncrossedElementSign, elementSpanningShellMostlyInsideInnerSphere_inTheShell)
{
  const double outerRadius = 1.;
  const double innerRadius = outerRadius - 0.1 * 2. * std::sin(0.4);
  const auto shell = uncrossed_sign_shell(3, innerRadius, outerRadius);
  const stk::math::Vector3d outer(0.74740709015561924, 0.57357399457742653, 0.33525440240152654);
  std::vector<stk::math::Vector3d> nodes{{0.8264831276768605, -0.031608098258725036, 0.40770712120287739},
      {0.73875990127924862, -0.0025460762986964421, 0.55183861286335589},
      {0.8283528029685695, 0.22961744194078534, 0.33377536317152129}};
  for (auto & node : nodes)
    node *= innerRadius / node.length();
  nodes.push_back(outer * (outerRadius / outer.length()));
  EXPECT_GT(0.15, uncrossed_sign_negative_fraction(*shell, nodes));
  EXPECT_EQ(-1, uncrossed_element_sign(*shell, nodes, {true, true, true, true}));
}

}
