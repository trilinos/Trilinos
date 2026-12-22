#ifndef KRINO_KRINO_LEVELSET_SHAPE_SENS_AKRI_SINGLELEVELSETCONFORMINGMESH_HPP_
#define KRINO_KRINO_LEVELSET_SHAPE_SENS_AKRI_SINGLELEVELSETCONFORMINGMESH_HPP_

#include <filesystem>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <variant>
#include <vector>

#include <mpi.h>

#include <Akri_LevelSetShapeSensitivityTypes.hpp>
#include <stk_mesh/base/Types.hpp>  // stk::mesh::EntityId

//------------------------------------------------------------------------------
// SingleLevelSetConformingMesh: the interface between krino and plato's level
// set topology optimization.
//
// This header is the krino side of the plato <-> krino boundary.  It declares
// what plato needs from krino and nothing else; krino owns the implementation.
// Plato includes only this header and Akri_LevelSetShapeSensitivityTypes.hpp,
// plus the krino::Surface types plato uses to build initialization surfaces
// (see compute_signed_distance_level_set).  Plato does not use CDFEM_Support,
// AuxMetaData, Phase_Support, LS_Field, LevelSetPolicy, MeshInterface,
// ConformingDecompositionWithSensitivities or the output utilities directly.
//
// Use:
//   * Initial design: compute_signed_distance_level_set(options, surface)
//     returns the level set values of the signed distance to a surface,
//     without decomposing anything.
//   * Each design, including the first: make_conforming_mesh_cutting_only or
//     make_conforming_mesh_with_snapping(modeOptions, options, values).  Each
//     reads the mesh, declares the level set on every block except the fixed
//     blocks, registers everything the decomposition and the sensitivities
//     need, applies the cutting or snapping options, commits, activates the
//     mesh, sets the level set to values, and decomposes.  Every
//     SingleLevelSetConformingMesh is therefore decomposed, exactly once; all
//     its methods are const queries.  A new design gets a new
//     SingleLevelSetConformingMesh.
//
// Conventions:
//   * One level set, nodal, double, written to the cut mesh as the nodal field
//     "LS".
//   * The level set is negative in the void and positive in the material.
//     The signed distance to a surface is negative inside it, so the insides of
//     plato's initialization primitives (e.g. spheres) are void.
//   * Fixed blocks have no level set, are never cut, and are always material.
//     Their nodes are not level set nodes, except nodes shared with a design
//     block.
//   * Elements in the void phase are in blocks whose names contain
//     conforming_mesh_void_phase_name() (e.g. "block_1_void").
//   * Node ids are the ids of the mesh file.  Nodes created by the
//     decomposition get new ids that never collide with background node ids.
//
// Parallel:
//   * The make functions, compute_signed_distance_level_set,
//     level_set_node_ids, cut_mesh_node_ids and write_cut_mesh are collective;
//     the other methods are not.
//   * Id lists (level_set_node_ids, cut_mesh_node_ids) are gathered over all
//     processors, sorted by id and without duplicates, so they are the same on
//     every processor.  Level set values (NodalLevelSetValues) are complete on
//     every processor: every processor passes the same values to the make
//     functions, and compute_signed_distance_level_set returns the same values
//     on every processor.
//   * sensitivities() contains each owned or shared interface node on this
//     processor, so a shared interface node appears on every processor that
//     has it.
//
// Errors:
//   * Invalid input (described with each function) is returned as a
//     ConformingMeshError rather than thrown.  The check is collective: if the
//     input is invalid on any processor, every processor returns an error, with
//     the same message.
//   * Unexpected internal failures (in krino, STK or Ioss) may still throw.
//------------------------------------------------------------------------------

namespace krino {

class Surface;

// Why a function could not do what was asked.  The same on every processor.
struct ConformingMeshError
{
  std::string message;
};

// The result of a function that returns invalid input as an error: either the
// value or the error, the same alternative on every processor.
template <typename T>
using ConformingMeshResult = std::variant<T, ConformingMeshError>;

// Whether the void phase is part of the cut mesh: written by write_cut_mesh and
// counted by cut_mesh_node_ids.
enum class VoidPhaseOutput
{
  INCLUDE_IN_MESH,
  EXCLUDE_FROM_MESH
};

// How the mesh file is distributed over the processors when it is read.
enum class MeshDecompositionMethod
{
  // The file is already split per processor; it is not redistributed.
  ALREADY_DECOMPOSED,
  // The Ioss DECOMPOSITION_METHOD of the same name.  A method this Trilinos
  // build does not support (e.g. without Zoltan) is invalid input.
  RIB,
  RCB,
  HSFC,
  LINEAR
};

// How make_conforming_mesh_cutting_only cuts the mesh at the interface, without
// snapping nodes to it.
//
// QUESTION FOR KRINO DEVELOPERS: are there other cutting parameters we should
// be aware of that could be included here, with sensible defaults, so that this
// interface stays stable?
struct ConformingMeshCuttingOptions
{
  // The CDFEM edge tolerance: edge cuts closer than this fraction of the edge
  // length to a node are moved to the node.  The default is the smallest
  // tolerance krino allows, which keeps the sensitivities exact.
  double cdfemEdgeTolerance = 1.e-12;
};

// How make_conforming_mesh_with_snapping snaps nodes near the interface onto
// it before cutting.
//
// QUESTION FOR KRINO DEVELOPERS: are there other snapping parameters we should
// be aware of, so that this interface stays stable?
struct ConformingMeshSnappingOptions
{
  // Snap a node only if the snap moves it by at most this fraction of the edge
  // length.
  double maxSnapEdgeRatio = 0.15;
  // Nodes on sharp features (angles below this, in degrees) are not snapped off
  // them.
  double sharpFeatureAngleDegrees = 135.;
  // The CDFEM edge tolerance: edge cuts closer than this fraction of the edge
  // length to a node are moved to the node.
  double cdfemEdgeTolerance = 1.e-3;
};

struct ConformingMeshOptions
{
  // An exodus mesh.  Its transient fields are not read.
  std::filesystem::path fileName;
  MPI_Comm communicator;
  MeshDecompositionMethod decompositionMethod = MeshDecompositionMethod::RIB;
  // Names of the blocks with no level set (see the conventions above).
  std::set<std::string> fixedBlocks{};
  // Described in Akri_LevelSetShapeSensitivityTypes.hpp.
  ShapeSensitivityMethod sensitivityMethod = ShapeSensitivityMethod::EDGE_DIRECTION_USING_EDGE_GRADIENT;
};

// Level set values keyed by node id.  As input to the make functions, the keys
// must be exactly the level set nodes, SingleLevelSetConformingMesh::level_set_node_ids()
// (see the conventions above).  Every processor has all the values.
using NodalLevelSetValues = std::unordered_map<stk::mesh::EntityId, double>;

// The level set values of the signed distance from each level set node of the
// mesh of options to surface, which is negative inside it.  Plato builds
// surface (for example a CSG_Surface uniting spheres and planes); krino
// prepares it for the mesh's bounding box (Surface::prepare_to_compute), which
// changes its internal search structures but not its geometry, so it can be
// reused.  Every field of options except sensitivityMethod is used; nothing is
// decomposed.  Collective.
//
// Returns an error if the file cannot be read, a fixed block is not a block of
// the mesh, or the decomposition method is not supported.
[[nodiscard]] ConformingMeshResult<NodalLevelSetValues> compute_signed_distance_level_set(
    const ConformingMeshOptions & options,
    Surface & surface);

class SingleLevelSetConformingMesh;

// Reads the mesh of options, sets the level set to levelSetValues, and
// decomposes it by cutting at the interface, without snapping.  Collective.
//
// Returns an error if the file cannot be read, a fixed block is not a block of
// the mesh, the decomposition method is not supported, or the keys of
// levelSetValues are not exactly the level set nodes (the message names some of
// the missing or unexpected ids).
[[nodiscard]] ConformingMeshResult<SingleLevelSetConformingMesh> make_conforming_mesh_cutting_only(
    const ConformingMeshCuttingOptions & cuttingOptions,
    const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues);

// Reads the mesh of options, sets the level set to levelSetValues, and
// decomposes it, snapping nodes near the interface onto it.  Collective.
//
// Returns the same errors as make_conforming_mesh_cutting_only.
[[nodiscard]] ConformingMeshResult<SingleLevelSetConformingMesh> make_conforming_mesh_with_snapping(
    const ConformingMeshSnappingOptions & snappingOptions,
    const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues);

// A background mesh with one level set, decomposed to conform to it, and its
// shape sensitivities.  Owns the mesh and the decomposition.  Move-only.
// Construct with make_conforming_mesh_cutting_only or
// make_conforming_mesh_with_snapping.
class SingleLevelSetConformingMesh
{
public:
  ~SingleLevelSetConformingMesh();
  SingleLevelSetConformingMesh(SingleLevelSetConformingMesh &&) noexcept;
  SingleLevelSetConformingMesh & operator=(SingleLevelSetConformingMesh &&) noexcept;
  SingleLevelSetConformingMesh(const SingleLevelSetConformingMesh &) = delete;
  SingleLevelSetConformingMesh & operator=(const SingleLevelSetConformingMesh &) = delete;

  // 2 or 3.
  unsigned spatial_dimension() const;

  // The ids of the background nodes with a level set (see the conventions
  // above), sorted.  Nodes created by the decomposition are not included.
  std::vector<stk::mesh::EntityId> level_set_node_ids() const;

  // The ids of the nodes of the active elements of the cut mesh, with or without
  // the void phase, sorted: the background nodes that remain and the interface
  // nodes created by the decomposition.  Background nodes only in removed
  // (inactive or excluded void) elements are not included.
  std::vector<stk::mesh::EntityId> cut_mesh_node_ids(VoidPhaseOutput voidPhase) const;

  // The shape sensitivities of the interface, computed with the options'
  // sensitivity method: for each interface node on this processor, the
  // derivative of its coordinates with respect to the level set at its parent
  // background nodes.  Parent ids are background node ids, and may include
  // fixed block nodes, which have no level set.
  std::vector<LevelSetShapeSensitivity> sensitivities() const;

  // Writes the cut mesh, with or without the void phase, to the exodus file
  // fileName at the given step and time.  The output has at least the
  // coordinates and the level set ("LS"); other krino fields may also be
  // written.  Its element blocks include the phase blocks krino adds (e.g.
  // "block_1_nonconformal", "block_1_void").  Collective.
  //
  // Logically const: the ownership of entities on processor boundaries may
  // change so that every written entity has an owned element, which changes
  // nothing else this interface reports.
  //
  // Returns an error if fileName cannot be written; otherwise nothing.
  [[nodiscard]] std::optional<ConformingMeshError> write_cut_mesh(const std::filesystem::path & fileName,
      VoidPhaseOutput voidPhase,
      int step = 1,
      double time = 0.0) const;

private:
  SingleLevelSetConformingMesh(const ConformingMeshCuttingOptions & cuttingOptions,
      const ConformingMeshOptions & options,
      const NodalLevelSetValues & levelSetValues);
  SingleLevelSetConformingMesh(const ConformingMeshSnappingOptions & snappingOptions,
      const ConformingMeshOptions & options,
      const NodalLevelSetValues & levelSetValues);

  friend ConformingMeshResult<SingleLevelSetConformingMesh> make_conforming_mesh_cutting_only(
      const ConformingMeshCuttingOptions & cuttingOptions,
      const ConformingMeshOptions & options,
      const NodalLevelSetValues & levelSetValues);
  friend ConformingMeshResult<SingleLevelSetConformingMesh> make_conforming_mesh_with_snapping(
      const ConformingMeshSnappingOptions & snappingOptions,
      const ConformingMeshOptions & options,
      const NodalLevelSetValues & levelSetValues);

  class Impl;
  std::unique_ptr<Impl> myImpl;
};

// The part of the names of the void phase blocks: "void".
std::string_view conforming_mesh_void_phase_name();

} // namespace krino

#endif /* KRINO_KRINO_LEVELSET_SHAPE_SENS_AKRI_SINGLELEVELSETCONFORMINGMESH_HPP_ */
