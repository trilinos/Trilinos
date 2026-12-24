// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// A study, not a test (nothing is checked, and the CTest and rtest filters exclude *Study*: decomp/unit_tests/
// CMakeLists.txt, decomp_unit_tests.test), of how the decomposition handles features of faceted surfaces that are not
// captured: sharp wedges and corners, wedges rounded below the mesh's scale,
// a wedge with a hole along its apex closed by the winding number, a nearly flat ridge whose joint has sharp noise,
// the mating halves of a cuboid, a tapered gap, and a sphere.  Each is decomposed snapping and cutting only, with a set
// of settings (the handling of multiple edge crossings, the length scale, merging), and one line is printed per run:
//   UNRESOLVED <case> <snap|cut> <setting> rounds <r> belowQ0.1 <n> belowQ0.2 <n> worstNear <q> nodeFromSurface/tol <d>
//     featureFromInterface/tol <d> elements <n> digest <h> volumes <v>...
// Quality is krino's mean ratio.  nodeFromSurface is the farthest an interface node is from the surfaces;
// featureFromInterface the farthest a point sampled on the features is from the interface (large where a fold's tip is
// cut off).  The digest is the same for any decomposition across processors, so runs on different numbers of
// processors can be compared.  See notes/feature_strategy_plan_2026-12-08.md (stage 1).

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_Unit_MatingFacetedSurfaces.hpp>
#include <stk_util/parallel/Parallel.hpp>

namespace krino
{

namespace
{

constexpr double unresolvedMeshSize = 0.2;
constexpr double unresolvedEdgeTolerance = 0.1;
constexpr double unresolvedTolerance = unresolvedEdgeTolerance * unresolvedMeshSize;
const stk::math::Vector3d unresolvedApex(0.03, -0.02, 0.05);

using UnresolvedSurfaces = std::vector<std::unique_ptr<MeshFacetedSurface>>;

// An orthonormal frame off the lattice: e along a wedge's apex, u and v across it.
struct UnresolvedFrame
{
  stk::math::Vector3d e, u, v;
};

UnresolvedFrame unresolved_frame()
{
  const stk::math::Vector3d e = stk::math::Vector3d(1., 0.37, 0.21).unit_vector();
  const stk::math::Vector3d u = Cross(e, stk::math::Vector3d(0.13, 1., 0.29)).unit_vector();
  return {e, u, Cross(e, u)};
}

bool is_inside_unresolved_domain(const stk::math::Vector3d & x, const bool is2D)
{
  const double inner = 1. - unresolvedMeshSize;
  return std::abs(x[0]) < inner && std::abs(x[1]) < inner && (is2D || std::abs(x[2]) < inner);
}

std::vector<stk::math::Vector3d> unresolved_points_on_line(const stk::math::Vector3d & x0, const stk::math::Vector3d & dir,
    const double from, const double to, const bool is2D)
{
  std::vector<stk::math::Vector3d> points;
  for (double t = from; t <= to; t += 0.5 * unresolvedTolerance)
  {
    const stk::math::Vector3d x = x0 + t * dir;
    if (is_inside_unresolved_domain(x, is2D)) points.push_back(x);
  }
  return points;
}

// Each facet of a closed convex polyhedron facing out (away from its vertex centroid).
std::vector<std::array<unsigned, 3>> unresolved_outward(const std::vector<stk::math::Vector3d> & x, std::vector<std::array<unsigned, 3>> facets)
{
  stk::math::Vector3d c = stk::math::Vector3d::ZERO;
  for (auto & p : x) c += p;
  c /= x.size();
  for (auto & f : facets)
  {
    const stk::math::Vector3d n = Cross(x[f[1]] - x[f[0]], x[f[2]] - x[f[0]]);
    if (Dot(n, (x[f[0]] + x[f[1]] + x[f[2]]) / 3. - c) < 0.) std::swap(f[1], f[2]);
  }
  return facets;
}

std::unique_ptr<MeshFacetedSurface> unresolved_surface(const std::vector<stk::math::Vector3d> & x, const std::vector<std::array<unsigned, 3>> & facets)
{
  const bool owns = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  return std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, x, owns ? unresolved_outward(x, facets) : std::vector<std::array<unsigned, 3>>{});
}

// A prism whose cross-section (in u, v from the apex) is a convex polygon, extruded along e far past the domain.
std::unique_ptr<MeshFacetedSurface> unresolved_prism(const std::vector<stk::math::Vector3d> & section)
{
  const UnresolvedFrame f = unresolved_frame();
  const double L = 10.;
  const unsigned n = section.size();
  std::vector<stk::math::Vector3d> x;
  for (const double t : {-L, L})
    for (const auto & p : section) x.push_back(unresolvedApex + t * f.e + p[0] * f.u + p[1] * f.v);
  std::vector<std::array<unsigned, 3>> facets;
  for (unsigned i = 0; i < n; ++i)
  {
    const unsigned j = (i + 1) % n;
    facets.push_back({{i, j, n + j}});
    facets.push_back({{i, n + j, n + i}});
  }
  for (unsigned i = 1; i + 1 < n; ++i)
  {
    facets.push_back({{0, i, i + 1}});
    facets.push_back({{n, n + i, n + i + 1}});
  }
  return unresolved_surface(x, facets);
}

// The cross-section of a wedge of interior angle theta (radians) with its apex rounded at radius r (numArc facets;
// none if r is 0), in (u, v) from the apex, and the point of the rounded tip.
std::pair<std::vector<stk::math::Vector3d>, stk::math::Vector3d> unresolved_wedge_section(const double theta, const double r, const int numArc)
{
  const double R = 10.;
  const stk::math::Vector3d d1(1., 0., 0.), d2(std::cos(theta), std::sin(theta), 0.);
  if (r == 0.) return {{stk::math::Vector3d::ZERO, R * d1, R * d2}, stk::math::Vector3d::ZERO};
  const stk::math::Vector3d b = (d1 + d2).unit_vector();
  const stk::math::Vector3d c = (r / std::sin(0.5 * theta)) * b;
  const stk::math::Vector3d t1 = (r / std::tan(0.5 * theta)) * d1, t2 = (r / std::tan(0.5 * theta)) * d2;
  const stk::math::Vector3d a1 = (t1 - c).unit_vector(), a2 = (t2 - c).unit_vector();
  const double arc = std::acos(std::clamp(Dot(a1, a2), -1., 1.));
  std::vector<stk::math::Vector3d> section{R * d1, t1};
  for (int i = 1; i < numArc; ++i)
  {
    const double s = double(i) / numArc;
    section.push_back(c + r * (std::sin((1. - s) * arc) * a1 + std::sin(s * arc) * a2) / std::sin(arc));
  }
  section.push_back(t2);
  section.push_back(R * d2);
  return {section, c - r * b};
}

// The cross-section of a trapezoid prism, in (u, v) from the apex: a narrow top face of width topWidth at v = 0 between
// two edges of interior angle topAngle (radians, > 90 degrees), the sides widening down to a base far below.
std::vector<stk::math::Vector3d> unresolved_trapezoid_section(const double topWidth, const double topAngle)
{
  const double depth = 10., spread = depth / std::tan(std::numbers::pi - topAngle);
  const double h = 0.5 * topWidth;
  return {stk::math::Vector3d(-h - spread, -depth, 0.), stk::math::Vector3d(h + spread, -depth, 0.), stk::math::Vector3d(h, 0., 0.),
      stk::math::Vector3d(-h, 0., 0.)};
}

stk::math::Vector3d unresolved_in_frame(const stk::math::Vector3d & p)
{
  const UnresolvedFrame f = unresolved_frame();
  return unresolvedApex + p[0] * f.u + p[1] * f.v;
}

// The sharp wedge with a hole along its apex on both faces (|t| < a along it, within hr of it on each face), signed
// by the winding number.
std::unique_ptr<MeshFacetedSurface> unresolved_holed_wedge(const double theta, const double a, const double hr)
{
  const UnresolvedFrame f = unresolved_frame();
  const double R = 10., L = 10.;
  const stk::math::Vector3d d1 = f.u, d2 = std::cos(theta) * f.u + std::sin(theta) * f.v;
  const std::array<double, 4> ts{-L, -a, a, L};
  const std::array<double, 3> rs{0., hr, R};
  std::vector<stk::math::Vector3d> x;
  auto faceIndex = [](unsigned face, unsigned it, unsigned ir) { return 4 + face * 8 + it * 2 + (ir - 1); };
  for (unsigned it = 0; it < 4; ++it) x.push_back(unresolvedApex + ts[it] * f.e);
  for (unsigned face = 0; face < 2; ++face)
    for (unsigned it = 0; it < 4; ++it)
      for (unsigned ir = 1; ir < 3; ++ir) x.push_back(unresolvedApex + ts[it] * f.e + rs[ir] * (face == 0 ? d1 : d2));
  auto vertex = [&](unsigned face, unsigned it, unsigned ir) { return ir == 0 ? it : faceIndex(face, it, ir); };
  std::vector<std::array<unsigned, 3>> facets;
  for (unsigned face = 0; face < 2; ++face)
    for (unsigned it = 0; it < 3; ++it)
      for (unsigned ir = 0; ir < 2; ++ir)
      {
        if (it == 1 && ir == 0) continue; // the hole
        const unsigned p00 = vertex(face, it, ir), p10 = vertex(face, it + 1, ir), p01 = vertex(face, it, ir + 1),
                       p11 = vertex(face, it + 1, ir + 1);
        facets.push_back({{p00, p10, p11}});
        facets.push_back({{p00, p11, p01}});
      }
  for (unsigned it = 0; it < 3; ++it)
  {
    const unsigned p0 = faceIndex(0, it, 2), p1 = faceIndex(0, it + 1, 2), q0 = faceIndex(1, it, 2), q1 = faceIndex(1, it + 1, 2);
    facets.push_back({{p0, p1, q1}});
    facets.push_back({{p0, q1, q0}});
  }
  for (const unsigned it : {0u, 3u})
  {
    const std::array<unsigned, 5> poly{it, faceIndex(0, it, 1), faceIndex(0, it, 2), faceIndex(1, it, 2), faceIndex(1, it, 1)};
    for (unsigned i = 1; i + 1 < 5; ++i) facets.push_back({{poly[0], poly[i], poly[i + 1]}});
  }
  auto surface = unresolved_surface(x, facets);
  surface->set_sign_method(FacetedSurfaceSignMethod::WINDING_NUMBER);
  return surface;
}

// A ridge of two planes meeting at the interior angle (radians) along the apex line, with a zigzag strip of facets
// along the joint (|s| < halfWidth, amplitude amp, half period halfPeriod), as the top of a prism far down.
std::unique_ptr<MeshFacetedSurface> unresolved_noisy_ridge(const double interior, const double halfWidth, const double amp, const double halfPeriod)
{
  const UnresolvedFrame f = unresolved_frame();
  const double slope = std::tan(0.5 * (std::numbers::pi - interior)), R = 10., L = 10., bottom = -5.;
  auto ridge = [&](const double s) { return -slope * std::abs(s); };
  std::vector<std::array<double, 2>> section{{-R, ridge(-R)}};
  const int n = int(std::round(2. * halfWidth / halfPeriod));
  for (int k = 0; k <= n; ++k)
  {
    const double s = -halfWidth + k * halfPeriod;
    section.push_back({s, ridge(s) + ((k % 2) ? amp : -amp)});
  }
  section.push_back({R, ridge(R)});
  section.push_back({R, bottom});
  section.push_back({-R, bottom});
  const unsigned m = section.size();
  std::vector<stk::math::Vector3d> x;
  for (const double t : {-L, L})
    for (const auto & p : section) x.push_back(unresolvedApex + t * f.e + p[0] * f.u + p[1] * f.v);
  std::vector<std::array<unsigned, 3>> facets;
  for (unsigned i = 0; i < m; ++i)
  {
    const unsigned j = (i + 1) % m;
    facets.push_back({{i, j, m + j}});
    facets.push_back({{i, m + j, m + i}});
  }
  for (unsigned i = 0; i + 2 < m; ++i) // the caps, outside the domain, as fans from the bottom-left corner
  {
    facets.push_back({{m - 1, i, i + 1}});
    facets.push_back({{2 * m - 1, m + i, m + i + 1}});
  }
  return unresolved_surface(x, facets);
}

// A corner: the apex of a tetrahedron with its edges at alpha (radians) from its axis e.
std::unique_ptr<MeshFacetedSurface> unresolved_corner(const double alpha, std::vector<stk::math::Vector3d> & edgeDirections)
{
  const UnresolvedFrame f = unresolved_frame();
  const double R = 10.;
  std::vector<stk::math::Vector3d> x{unresolvedApex};
  edgeDirections.clear();
  for (int i = 0; i < 3; ++i)
  {
    const double phi = 2. * std::numbers::pi * i / 3.;
    edgeDirections.push_back(std::cos(alpha) * f.e + std::sin(alpha) * (std::cos(phi) * f.u + std::sin(phi) * f.v));
    x.push_back(unresolvedApex + R * edgeDirections.back());
  }
  return unresolved_surface(x, {{{0, 1, 2}}, {{0, 2, 3}}, {{0, 3, 1}}, {{1, 2, 3}}});
}

std::unique_ptr<MeshFacetedSurface> unresolved_sphere(const double radius, const int levels, std::vector<stk::math::Vector3d> & vertices)
{
  const double g = (1. + std::sqrt(5.)) / 2.;
  std::vector<stk::math::Vector3d> x{{-1, g, 0}, {1, g, 0}, {-1, -g, 0}, {1, -g, 0}, {0, -1, g}, {0, 1, g}, {0, -1, -g}, {0, 1, -g},
      {g, 0, -1}, {g, 0, 1}, {-g, 0, -1}, {-g, 0, 1}};
  std::vector<std::array<unsigned, 3>> tris{{{0, 11, 5}}, {{0, 5, 1}}, {{0, 1, 7}}, {{0, 7, 10}}, {{0, 10, 11}}, {{1, 5, 9}}, {{5, 11, 4}},
      {{11, 10, 2}}, {{10, 7, 6}}, {{7, 1, 8}}, {{3, 9, 4}}, {{3, 4, 2}}, {{3, 2, 6}}, {{3, 6, 8}}, {{3, 8, 9}}, {{4, 9, 5}}, {{2, 4, 11}},
      {{6, 2, 10}}, {{8, 6, 7}}, {{9, 8, 1}}};
  for (auto & p : x) p = p.unit_vector();
  for (int l = 0; l < levels; ++l)
  {
    std::map<std::pair<unsigned, unsigned>, unsigned> mid;
    auto midpoint = [&](unsigned a, unsigned b)
    {
      const auto key = std::minmax(a, b);
      auto it = mid.find(key);
      if (it != mid.end()) return it->second;
      x.push_back((0.5 * (x[a] + x[b])).unit_vector());
      return mid[key] = x.size() - 1;
    };
    std::vector<std::array<unsigned, 3>> next;
    for (auto & t : tris)
    {
      const unsigned a = midpoint(t[0], t[1]), b = midpoint(t[1], t[2]), c = midpoint(t[2], t[0]);
      next.push_back({{t[0], a, c}});
      next.push_back({{t[1], b, a}});
      next.push_back({{t[2], c, b}});
      next.push_back({{a, b, c}});
    }
    tris = next;
  }
  for (auto & p : x) p = unresolvedApex + radius * p;
  vertices = x;
  return unresolved_surface(x, tris);
}

// In 2D: a triangle with its apex (of angle theta) in the domain and the rest far outside, counterclockwise.
std::unique_ptr<MeshFacetedSurface> unresolved_corner_2d(const double theta, const stk::math::Vector3d & apex, std::array<stk::math::Vector3d, 2> & edgeDirections)
{
  const double phi0 = 0.37, R = 10.;
  edgeDirections = {stk::math::Vector3d(std::cos(phi0), std::sin(phi0), 0.), stk::math::Vector3d(std::cos(phi0 + theta), std::sin(phi0 + theta), 0.)};
  const std::vector<stk::math::Vector3d> x{apex, apex + R * edgeDirections[0], apex + R * edgeDirections[1]};
  const bool owns = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  const std::vector<std::array<unsigned, 3>> segments{{{0, 1, 0}}, {{1, 2, 0}}, {{2, 0, 0}}};
  return std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 2, x, owns ? segments : std::vector<std::array<unsigned, 3>>{});
}

// The tapered gap: two slabs as one surface, rotated off the lattice, the lower slab's top at z = 0 and the upper
// slab's bottom at z = t(a) = tol (1.625 + 1.375 a / w), from 0.25 tol to 3 tol across the footprint.  In 2D two
// rectangles, the gap normal along y.
constexpr double unresolvedTaperHalfWidth = 0.5;
constexpr double unresolvedTaperSlabThickness = 0.5;

stk::math::Vector3d unresolved_taper_rotated(const stk::math::Vector3d & x, const bool is2D)
{
  const double az = 17. * std::numbers::pi / 180.;
  const stk::math::Vector3d rz(std::cos(az) * x[0] - std::sin(az) * x[1], std::sin(az) * x[0] + std::cos(az) * x[1], x[2]);
  if (is2D) return rz;
  const double ax = 11. * std::numbers::pi / 180.;
  return stk::math::Vector3d(rz[0], std::cos(ax) * rz[1] - std::sin(ax) * rz[2], std::sin(ax) * rz[1] + std::cos(ax) * rz[2]);
}

double unresolved_taper_gap(const double a, const double tol) { return tol * (1.625 + 1.375 * a / unresolvedTaperHalfWidth); }

std::unique_ptr<MeshFacetedSurface> unresolved_tapered_slabs(const double tol, const bool is2D)
{
  const double w = unresolvedTaperHalfWidth, T = unresolvedTaperSlabThickness;
  std::vector<stk::math::Vector3d> x;
  std::vector<std::array<unsigned, 3>> facets;
  const bool owns = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  auto point = [&](const double a, const double b, const double gapCoord)
  { return is2D ? unresolved_taper_rotated({a, gapCoord, 0.}, true) : unresolved_taper_rotated({a, b, gapCoord}, false); };
  if (is2D)
  {
    const std::vector<std::array<double, 2>> lower{{-w, -T}, {w, -T}, {w, 0.}, {-w, 0.}};
    const std::vector<std::array<double, 2>> upper{{-w, unresolved_taper_gap(-w, tol)}, {w, unresolved_taper_gap(w, tol)},
        {w, unresolved_taper_gap(w, tol) + T}, {-w, unresolved_taper_gap(-w, tol) + T}};
    for (auto * poly : {&lower, &upper})
    {
      const unsigned first = x.size();
      for (auto & p : *poly) x.push_back(point(p[0], 0., p[1]));
      if (owns)
        for (unsigned i = 0; i < 4; ++i) facets.push_back({{first + i, first + (i + 1) % 4, 0}});
    }
    return std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 2, x, facets);
  }
  auto box = [&](const std::array<double, 4> & zLo, const std::array<double, 4> & zHi)
  {
    const unsigned first = x.size();
    const std::array<std::array<double, 2>, 4> ab{{{-w, -w}, {w, -w}, {w, w}, {-w, w}}};
    for (unsigned v = 0; v < 4; ++v) x.push_back(point(ab[v][0], ab[v][1], zLo[v]));
    for (unsigned v = 0; v < 4; ++v) x.push_back(point(ab[v][0], ab[v][1], zHi[v]));
    if (!owns) return;
    const std::vector<std::array<unsigned, 3>> boxFacets{{{0, 4, 7}}, {{0, 7, 3}}, {{1, 2, 6}}, {{1, 6, 5}}, {{0, 1, 5}},
        {{0, 5, 4}}, {{2, 3, 7}}, {{2, 7, 6}}, {{0, 3, 2}}, {{0, 2, 1}}, {{4, 5, 6}}, {{4, 6, 7}}};
    for (auto & fc : boxFacets) facets.push_back({{first + fc[0], first + fc[1], first + fc[2]}});
  };
  box({-T, -T, -T, -T}, {0., 0., 0., 0.});
  const double gLo = unresolved_taper_gap(-w, tol), gHi = unresolved_taper_gap(w, tol);
  box({gLo, gHi, gHi, gLo}, {gLo + T, gHi + T, gHi + T, gLo + T});
  return std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, x, facets);
}

// The points on the gap's two faces over the inner footprint where the gap is kept (at least 1.5 tolerances thick):
// where it is thinner than the tolerance it may close, and then has no interface.
std::vector<stk::math::Vector3d> unresolved_taper_face_points(const double tol, const bool is2D)
{
  std::vector<stk::math::Vector3d> points;
  const double inner = 0.8 * unresolvedTaperHalfWidth, step = 0.5 * unresolvedTolerance;
  for (double a = -inner; a <= inner; a += step)
    if (unresolved_taper_gap(a, tol) >= 1.5 * tol)
    for (double b = is2D ? 0. : -inner; b <= (is2D ? 0. : inner); b += step)
      for (const double z : {0., unresolved_taper_gap(a, tol)})
        points.push_back(is2D ? unresolved_taper_rotated({a, z, 0.}, true) : unresolved_taper_rotated({a, b, z}, false));
  return points;
}

// A case: its surfaces (made fresh for each run), the points sampled on its features, and its dimension.
struct UnresolvedCase
{
  std::string name;
  std::function<UnresolvedSurfaces()> make_surfaces;
  std::vector<stk::math::Vector3d> featurePoints;
  bool is2D = false;
  double edgeTolerance = unresolvedEdgeTolerance;
};

UnresolvedSurfaces unresolved_one(std::unique_ptr<MeshFacetedSurface> surface, const std::optional<double> angleInDegrees = std::nullopt)
{
  if (angleInDegrees) surface->set_sharp_feature_angle(*angleInDegrees);
  UnresolvedSurfaces surfaces;
  surfaces.push_back(std::move(surface));
  return surfaces;
}

std::vector<UnresolvedCase> unresolved_3d_cases()
{
  const UnresolvedFrame f = unresolved_frame();
  std::vector<UnresolvedCase> cases;
  const std::vector<stk::math::Vector3d> apexLine = unresolved_points_on_line(unresolvedApex, f.e, -2., 2., false);
  for (const double thetaDegrees : {30., 60., 90., 120.})
  {
    const double theta = thetaDegrees * std::numbers::pi / 180.;
    cases.push_back({"wedge" + std::to_string(int(thetaDegrees)),
        [theta]() { return unresolved_one(unresolved_prism(unresolved_wedge_section(theta, 0., 0).first)); }, apexLine});
  }
  for (const double thetaDegrees : {30., 60.})
  {
    const double theta = thetaDegrees * std::numbers::pi / 180.;
    cases.push_back({"wedge" + std::to_string(int(thetaDegrees)) + "_angle140",
        [theta]() { return unresolved_one(unresolved_prism(unresolved_wedge_section(theta, 0., 0).first), 140.); }, apexLine});
  }
  for (const double rOverTol : {0.25, 0.5, 1., 2.})
  {
    const double theta = 30. * std::numbers::pi / 180., r = rOverTol * unresolvedTolerance;
    const auto [section, tip] = unresolved_wedge_section(theta, r, 24);
    cases.push_back({"rounded30_r" + std::to_string(rOverTol).substr(0, 4) + "tol",
        [section]() { return unresolved_one(unresolved_prism(section)); },
        unresolved_points_on_line(unresolved_in_frame(tip), f.e, -2., 2., false)});
  }
  for (const double wOverTol : {0.25, 0.5, 1., 2., 4.})
  {
    const double w = wOverTol * unresolvedTolerance, angle = 110. * std::numbers::pi / 180.;
    std::vector<stk::math::Vector3d> points;
    for (const double side : {-0.5, 0.5})
      for (const auto & p : unresolved_points_on_line(unresolved_in_frame(stk::math::Vector3d(side * w, 0., 0.)), f.e, -2., 2., false))
        points.push_back(p);
    const std::string name = "trapezoid_top" + std::to_string(wOverTol).substr(0, 4) + "tol";
    cases.push_back({name, [w, angle]() { return unresolved_one(unresolved_prism(unresolved_trapezoid_section(w, angle))); }, points});
    cases.push_back({name + "_angle140", [w, angle]() { return unresolved_one(unresolved_prism(unresolved_trapezoid_section(w, angle)), 140.); }, points});
  }
  cases.push_back({"holed30", []() { return unresolved_one(unresolved_holed_wedge(30. * std::numbers::pi / 180., 0.05, 0.04)); }, apexLine});
  const double ridge = 160. * std::numbers::pi / 180.;
  cases.push_back({"ridge160", [ridge]() { return unresolved_one(unresolved_noisy_ridge(ridge, 0.5 * unresolvedTolerance, 0., 0.1 * unresolvedTolerance)); }, apexLine});
  cases.push_back({"ridge160_noise", [ridge]() { return unresolved_one(unresolved_noisy_ridge(ridge, 0.5 * unresolvedTolerance, 0.075 * unresolvedTolerance, 0.1 * unresolvedTolerance)); }, apexLine});
  cases.push_back({"ridge160_noise_angle140", [ridge]() { return unresolved_one(unresolved_noisy_ridge(ridge, 0.5 * unresolvedTolerance, 0.075 * unresolvedTolerance, 0.1 * unresolvedTolerance), 140.); }, apexLine});
  for (const double alphaDegrees : {20., 35., 54.7356})
  {
    const double alpha = alphaDegrees * std::numbers::pi / 180.;
    std::vector<stk::math::Vector3d> edges;
    unresolved_corner(alpha, edges);
    std::vector<stk::math::Vector3d> points;
    for (const auto & d : edges)
      for (const auto & p : unresolved_points_on_line(unresolvedApex, d, 0., 0.5, false)) points.push_back(p);
    cases.push_back({"corner" + std::to_string(int(alphaDegrees)),
        [alpha]() { std::vector<stk::math::Vector3d> unused; return unresolved_one(unresolved_corner(alpha, unused)); }, points});
    if (alphaDegrees < 50.)
      cases.push_back({"corner" + std::to_string(int(alphaDegrees)) + "_angle140",
          [alpha]() { std::vector<stk::math::Vector3d> unused; return unresolved_one(unresolved_corner(alpha, unused), 140.); }, points});
  }
  {
    std::vector<stk::math::Vector3d> vertices;
    unresolved_sphere(0.5, 3, vertices);
    cases.push_back({"sphere", []() { std::vector<stk::math::Vector3d> unused; return unresolved_one(unresolved_sphere(0.5, 3, unused)); }, vertices});
  }
  {
    std::array<stk::math::Vector3d, 8> c;
    for (unsigned i = 0; i < 8; ++i) c[i] = matingCuboid.vertex_location(i);
    std::vector<stk::math::Vector3d> points;
    auto edge = [&](const stk::math::Vector3d & a, const stk::math::Vector3d & b)
    {
      for (const auto & p : unresolved_points_on_line(a, (b - a).unit_vector(), 0., (b - a).length(), false)) points.push_back(p);
    };
    for (unsigned i = 0; i < 4; ++i)
    {
      const unsigned j = (i + 1) % 4;
      edge(c[i], c[j]);
      edge(c[4 + i], c[4 + j]);
      edge(c[i], c[4 + i]);
      edge(0.5 * (c[i] + c[4 + i]), 0.5 * (c[j] + c[4 + j])); // where the mating face meets the elsewhere phase
    }
    cases.push_back({"halves", []()
        {
          auto h = mating_halves_of_cuboid(matingCuboid, true);
          UnresolvedSurfaces surfaces;
          for (auto & half : h) surfaces.push_back(std::move(half));
          return surfaces;
        }, points});
    cases.push_back({"halves_angle135", []()
        {
          auto h = mating_halves_of_cuboid(matingCuboid, true);
          UnresolvedSurfaces surfaces;
          for (auto & half : h)
          {
            half->set_sharp_feature_angle(135.);
            surfaces.push_back(std::move(half));
          }
          return surfaces;
        }, points});
  }
  for (const double edgeTol : {0.1, 0.05})
  {
    const double tol = edgeTol * unresolvedMeshSize;
    cases.push_back({"taper3d_tol" + std::to_string(edgeTol).substr(0, 4), [tol]() { return unresolved_one(unresolved_tapered_slabs(tol, false)); },
        unresolved_taper_face_points(tol, false), false, edgeTol});
  }
  return cases;
}

std::vector<UnresolvedCase> unresolved_2d_cases()
{
  std::vector<UnresolvedCase> cases;
  const stk::math::Vector3d apex(0.03, -0.02, 0.);
  for (const double thetaDegrees : {15., 30., 60.})
  {
    const double theta = thetaDegrees * std::numbers::pi / 180.;
    std::array<stk::math::Vector3d, 2> edges;
    unresolved_corner_2d(theta, apex, edges);
    std::vector<stk::math::Vector3d> points;
    for (const auto & d : edges)
      for (const auto & p : unresolved_points_on_line(apex, d, 0., 0.5, true)) points.push_back(p);
    cases.push_back({"corner2d" + std::to_string(int(thetaDegrees)),
        [theta, apex]() { std::array<stk::math::Vector3d, 2> unused; return unresolved_one(unresolved_corner_2d(theta, apex, unused)); }, points, true});
  }
  for (const double edgeTol : {0.1, 0.05})
  {
    const double tol = edgeTol * unresolvedMeshSize;
    cases.push_back({"taper2d_tol" + std::to_string(edgeTol).substr(0, 4), [tol]() { return unresolved_one(unresolved_tapered_slabs(tol, true)); },
        unresolved_taper_face_points(tol, true), true, edgeTol});
  }
  return cases;
}

// The settings compared: the end tolerance of multiple crossings, snapping onto them, the length scale, and merging.
struct UnresolvedSetting
{
  std::string name;
  bool isLengthScaleFixed;
  MultipleCrossingEndTolerance endTolerance;
  bool doSnapToMultipleCrossings;
  bool doMergeThinFeatures;
};

const std::vector<UnresolvedSetting> unresolvedSettings{
    {"local_thirdOfEdge", false, MultipleCrossingEndTolerance::THIRD_OF_EDGE, false, false},
    {"local_captureTol", false, MultipleCrossingEndTolerance::CAPTURE_TOLERANCE, false, false},
    {"local_nearestEnd", false, MultipleCrossingEndTolerance::NEAREST_END, false, false},
    {"fixed_thirdOfEdge", true, MultipleCrossingEndTolerance::THIRD_OF_EDGE, false, false},
    {"fixed_captureTol", true, MultipleCrossingEndTolerance::CAPTURE_TOLERANCE, false, false},
    {"fixed_captureTol_snapMult", true, MultipleCrossingEndTolerance::CAPTURE_TOLERANCE, true, false},
    {"fixed_captureTol_merge", true, MultipleCrossingEndTolerance::CAPTURE_TOLERANCE, false, true}};

void run_unresolved_case(const UnresolvedCase & unresolvedCase)
{
  const double tol = unresolvedCase.edgeTolerance * unresolvedMeshSize;
  for (const Edge_Degeneracy_Handling handling : {SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, SNAP_TO_NODE})
  {
    const bool isSnapping = handling != SNAP_TO_NODE;
    for (const UnresolvedSetting & setting : unresolvedSettings)
    {
      if (setting.doSnapToMultipleCrossings && !isSnapping) continue;
      const UnresolvedSurfaces surfaces = unresolvedCase.make_surfaces();
      std::vector<const Surface *> surfacePtrs;
      for (auto & surface : surfaces) surfacePtrs.push_back(surface.get());
      MatingSurfacesDecomposition decomposition(unresolvedCase.is2D ? matingSquareDomain : matingDomain,
          unresolvedMeshSize,
          surfacePtrs.size(),
          handling,
          unresolvedCase.is2D ? stk::topology::TRIANGLE_3_2D : stk::topology::TETRAHEDRON_4);
      CDFEM_Support & support = decomposition.cdfem_support();
      support.set_capture_tolerance(setting.isLengthScaleFixed ?
              CaptureTolerance::relative_to_length_scale(unresolvedCase.edgeTolerance, unresolvedMeshSize) :
              CaptureTolerance::relative(unresolvedCase.edgeTolerance));
      support.set_multiple_crossing_end_tolerance(setting.endTolerance);
      support.set_snap_to_multiple_crossings(setting.doSnapToMultipleCrossings);
      support.set_merge_thin_features(setting.doMergeThinFeatures);
      const MatingDecompositionMeasures m = decomposition.decompose_and_measure(surfacePtrs);
      const MatingFeatureMeasures fm =
          decomposition.measure_near_features(surfacePtrs, unresolvedCase.featurePoints, 2. * unresolvedMeshSize);
      if (stk::parallel_machine_rank(MPI_COMM_WORLD) != 0) continue;
      std::cout << std::setprecision(4) << "UNRESOLVED " << std::left << std::setw(26) << unresolvedCase.name << " "
                << std::setw(4) << (isSnapping ? "snap" : "cut") << " " << std::setw(26) << setting.name
                << " rounds " << fm.numMultipleCrossingRounds << " belowQ0.1 " << fm.numBelow01 << " belowQ0.2 "
                << fm.numBelow02 << " worstNear " << fm.worstNearFeatures << " nodeFromSurface/tol "
                << fm.farthestInterfaceNodeFromSurfaces / tol << " featureFromInterface/tol "
                << fm.farthestFeaturePointFromInterface / tol << " elements " << fm.numElements << " digest " << fm.digest
                << " volumes";
      for (const double v : m.phaseVolumes) std::cout << " " << std::setprecision(10) << v;
      std::cout << " " << m.elsewhereVolume << std::endl;
    }
  }
}

} // namespace

TEST(UnresolvedFeaturesStudy, cases3d)
{
  for (const UnresolvedCase & unresolvedCase : unresolved_3d_cases())
    run_unresolved_case(unresolvedCase);
}

// The trapezoid prisms alone: two sharp edges closer together than (or about) the capture tolerance.
TEST(UnresolvedFeaturesStudy, trapezoids)
{
  for (const UnresolvedCase & unresolvedCase : unresolved_3d_cases())
    if (unresolvedCase.name.rfind("trapezoid", 0) == 0) run_unresolved_case(unresolvedCase);
}

TEST(UnresolvedFeaturesStudy, cases2d)
{
  for (const UnresolvedCase & unresolvedCase : unresolved_2d_cases())
    run_unresolved_case(unresolvedCase);
}

} // namespace krino
