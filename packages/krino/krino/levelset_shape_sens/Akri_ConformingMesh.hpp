#ifndef KRINO_KRINO_LEVELSET_SHAPE_SENS_AKRI_CONFORMINGMESH_HPP_
#define KRINO_KRINO_LEVELSET_SHAPE_SENS_AKRI_CONFORMINGMESH_HPP_

#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

#include <mpi.h>

#include <Akri_LevelSetShapeSensitivityTypes.hpp>
#include <stk_mesh/base/Types.hpp>  // stk::mesh::EntityId

//------------------------------------------------------------------------------
// ConformingMesh: the interface between krino and plato's level set
// topology optimization.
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
//   * Each design, including the first: ConformingMesh(options, values).  The
//     constructor reads the mesh, declares the level set on every block except
//     the fixed blocks, registers everything the decomposition and the
//     sensitivities need, applies the snapping options, commits, activates the
//     mesh, sets the level set to values, and decomposes.  Every ConformingMesh
//     is therefore decomposed, exactly once; all its other methods are const
//     queries.  A new design gets a new ConformingMesh.
//
// Conventions:
//   * One level set, nodal, double, named conforming_mesh_level_set_field_name().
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
//   * The constructor, compute_signed_distance_level_set, level_set_node_ids,
//     cut_mesh_node_ids and write_cut_mesh are collective; the other methods
//     are not.
//   * Id and value lists (compute_signed_distance_level_set,
//     level_set_node_ids, cut_mesh_node_ids, block_names) are gathered over
//     all processors, sorted by id and without duplicates, so they are the
//     same on every processor.  Every processor passes the same values to the
//     constructor.
//   * sensitivities() contains each owned or shared interface node on this
//     processor, so a shared interface node appears on every processor that
//     has it.
//   * Invalid arguments on any processor throw on every processor.
//------------------------------------------------------------------------------

namespace krino {

class Surface;

// Whether the void phase is part of the cut mesh: written by write_cut_mesh and
// counted by cut_mesh_node_ids.
enum class VoidPhaseOutput
{
  INCLUDE_IN_MESH,
  EXCLUDE_FROM_MESH
};

// How the decomposition snaps nodes near the interface onto it.
struct ConformingMeshSnappingOptions
{
  bool doSnapping = true;
  // Snap a node only if the snap moves it by at most this fraction of the edge
  // length.  Used only when snapping.
  double maxSnapEdgeRatio = 0.15;
  // Nodes on sharp features (angles below this, in degrees) are not snapped off
  // them.  Used only when snapping.
  double sharpFeatureAngleDegrees = 135.;
  // The CDFEM edge tolerance when not snapping: edge cuts closer than this
  // fraction of the edge length to a node are moved to the node.  If empty,
  // krino's no-snapping default is used.
  std::optional<double> edgeToleranceWithoutSnapping{};
};

struct ConformingMeshOptions
{
  // The communicator is required: the caller chooses it (krino never assumes the
  // world communicator).
  explicit ConformingMeshOptions(MPI_Comm comm) : communicator(comm) {}

  // An exodus mesh.  Its transient fields are not read.
  std::string fileName;
  MPI_Comm communicator;
  // The parallel decomposition of the file, or "" if it is already split per
  // processor.
  std::string decompositionMethod = "rib";
  // Names of the blocks with no level set (see the conventions above).  Every
  // name must be a block of the mesh.
  std::set<std::string> fixedBlocks{};
  ConformingMeshSnappingOptions snapping{};
  // Described in Akri_LevelSetShapeSensitivityTypes.hpp.
  ShapeSensitivityMethod sensitivityMethod = ShapeSensitivityMethod::EDGE_DIRECTION_USING_EDGE_GRADIENT;
};

// Level set values, one per level set node (see the conventions above), ordered
// by ascending global node id: values[i] is the value at
// ConformingMesh::level_set_node_ids()[i].  Every processor has all the values.
using GlobalNodeIDOrderedLevelSetValues = std::vector<double>;

// The level set values of the signed distance from each level set node of the
// mesh of options to surface, which is negative inside it.  Plato
// builds surface (for example a CSG_Surface uniting spheres and planes); krino
// prepares and evaluates it.  Only the fileName, communicator,
// decompositionMethod and fixedBlocks of options are used; nothing is
// decomposed.  Collective.
GlobalNodeIDOrderedLevelSetValues compute_signed_distance_level_set(const ConformingMeshOptions & options,
    Surface & surface);

// A background mesh with one level set, decomposed to conform to it, and its
// shape sensitivities.  Owns the mesh and the decomposition.  Move-only.
class ConformingMesh
{
public:
  // Reads the mesh of options, sets the level set to levelSetValues, and
  // decomposes it, snapping according to the options.  levelSetValues.size()
  // must be level_set_node_ids().size().
  ConformingMesh(const ConformingMeshOptions & options, const GlobalNodeIDOrderedLevelSetValues & levelSetValues);

  ~ConformingMesh();
  ConformingMesh(ConformingMesh &&) noexcept;
  ConformingMesh & operator=(ConformingMesh &&) noexcept;
  ConformingMesh(const ConformingMesh &) = delete;
  ConformingMesh & operator=(const ConformingMesh &) = delete;

  // The options this was constructed with.
  const ConformingMeshOptions & options() const;
  // 2 or 3.
  unsigned spatial_dimension() const;
  MPI_Comm communicator() const;

  // Names of every element block, including the blocks krino adds for the
  // phases (e.g. "block_1_nonconformal", "block_1_void").
  std::vector<std::string> block_names() const;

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
  // fileName at the given step and time.  The output has the coordinates and
  // the level set, and the element blocks named as in block_names(); the
  // ownership of entities on processor boundaries may change so that every
  // written entity has an owned element, which changes nothing else this
  // interface reports.
  void write_cut_mesh(const std::string & fileName,
      VoidPhaseOutput voidPhase,
      int step = 1,
      double time = 0.0) const;

private:
  class Impl;
  std::unique_ptr<Impl> myImpl;
};

// The name of the level set field, in the mesh and the cut mesh output: "LS".
std::string_view conforming_mesh_level_set_field_name();

// The part of the names of the void phase blocks: "void".
std::string_view conforming_mesh_void_phase_name();

} // namespace krino

#endif /* KRINO_KRINO_LEVELSET_SHAPE_SENS_AKRI_CONFORMINGMESH_HPP_ */
