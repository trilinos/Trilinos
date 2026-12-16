#include <Akri_ConformingMesh.hpp>

#include <algorithm>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/ExodusTranslator.hpp>
#include <stk_mesh/base/FieldParallel.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_io/IossBridge.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>
#include <stk_util/util/ReportHandler.hpp>

#include <Akri_AuxMetaData.hpp>
#include <Akri_CaptureTolerance.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_LevelSetPolicy.hpp>
#include <Akri_LevelSetShapeSensitivities.hpp>
#include <Akri_LS_Field.hpp>
#include <Akri_MeshFromFile.hpp>
#include <Akri_MeshParts.hpp>
#include <Akri_NodalSurfaceDistance.hpp>
#include <Akri_OutputUtils.hpp>
#include <Akri_ParallelErrorMessage.hpp>

namespace krino {

std::string_view conforming_mesh_level_set_field_name() { return "LS"; }

std::string_view conforming_mesh_void_phase_name() { return "void"; }

namespace {

// The element blocks of the mesh: element parts with a topology and no element block subsets, not declared by stk.
std::vector<stk::mesh::Part *> conforming_mesh_element_blocks(const stk::mesh::MetaData & meta)
{
  std::vector<stk::mesh::Part *> blocks;
  for (stk::mesh::Part * part : meta.get_parts())
    if (stk::mesh::is_element_block(*part) && !stk::mesh::is_auto_declared_part(*part))
      blocks.push_back(part);
  return blocks;
}

void check_conforming_mesh_options_before_reading(const ConformingMeshOptions & options)
{
  ParallelErrorMessage err(options.communicator);
  // A mesh already split per processor has one file per processor, which the reader reports if missing.
  const bool isOneFile = !options.decompositionMethod.empty() || stk::parallel_machine_size(options.communicator) == 1;
  if (isOneFile && 0 == stk::parallel_machine_rank(options.communicator) && !does_file_exist(options.fileName))
    err << "The mesh file " << options.fileName << " does not exist.\n";

  const std::optional<double> & edgeTolerance = options.snapping.edgeToleranceWithoutSnapping;
  if (edgeTolerance && !(*edgeTolerance >= 0. && *edgeTolerance < 0.5))
    err << "The edge tolerance without snapping is " << *edgeTolerance << ", but must be at least 0 and less than 0.5.\n";

  err.require_empty("ConformingMesh: invalid options.");
}

stk::mesh::PartVector conforming_mesh_design_blocks(const ConformingMeshOptions & options, const stk::mesh::MetaData & meta)
{
  const std::vector<stk::mesh::Part *> blocks = conforming_mesh_element_blocks(meta);

  // The meta data is the same on every processor, so these checks are too.
  std::string unknownBlocks;
  for (const std::string & fixedBlock : options.fixedBlocks)
    if (std::none_of(blocks.begin(), blocks.end(), [&](const stk::mesh::Part * block) { return block->name() == fixedBlock; }))
      unknownBlocks += " " + fixedBlock;
  STK_ThrowRequireMsg(unknownBlocks.empty(),
      "ConformingMesh: the fixed blocks" << unknownBlocks << " are not element blocks of " << options.fileName << ".");

  stk::mesh::PartVector designBlocks;
  for (stk::mesh::Part * block : blocks)
    if (options.fixedBlocks.count(block->name()) == 0)
      designBlocks.push_back(block);
  STK_ThrowRequireMsg(!designBlocks.empty(), "ConformingMesh: every block of " << options.fileName << " is fixed.");
  return designBlocks;
}

// The mesh of the options with the level set on its design blocks, populated and activated.  beforeCommit runs after
// the level set is declared and before the meta data is committed.
std::unique_ptr<MeshFromFile> read_conforming_mesh(const ConformingMeshOptions & options,
    std::vector<LS_Field> & lsFields,
    const std::function<void(stk::mesh::MetaData &)> & beforeCommit)
{
  check_conforming_mesh_options_before_reading(options);

  constexpr bool useAllSidesForShells = true;
  constexpr bool readFields = false;
  auto mesh = std::make_unique<MeshFromFile>(
      options.fileName, options.communicator, options.decompositionMethod, useAllSidesForShells, readFields);
  stk::mesh::MetaData & meta = mesh->meta_data();

  lsFields = LSPerInterfacePolicy::setup_levelsets_on_blocks_with_void_phase_for_any_negative_levelset(
      meta, 1, conforming_mesh_design_blocks(options, meta));
  STK_ThrowRequire(lsFields.size() == 1 && lsFields[0].isovar.name() == conforming_mesh_level_set_field_name());

  if (beforeCommit) beforeCommit(meta);

  mesh->populate_mesh();
  activate_all_entities(mesh->bulk_data(), AuxMetaData::get(meta).active_part());
  return mesh;
}

// The background nodes with the level set: every node with the field except the nodes created by the decomposition.
stk::mesh::Selector conforming_mesh_level_set_nodes(const stk::mesh::MetaData & meta, const LS_Field & lsField)
{
  return stk::mesh::selectField(lsField.isovar) & !CDFEM_Support::get(meta).get_child_node_part();
}

template <typename T>
std::vector<T> gather_over_processors(const stk::ParallelMachine comm, const std::vector<T> & local)
{
  std::vector<T> global;
  stk::parallel_vector_concat(comm, local, global);
  return global;
}

// The ids of the owned nodes of the selector on every processor, sorted.
std::vector<stk::mesh::EntityId> gather_sorted_node_ids(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & selector)
{
  std::vector<stk::mesh::EntityId> localIds;
  for (const stk::mesh::Bucket * bucket : mesh.get_buckets(stk::topology::NODE_RANK, selector & mesh.mesh_meta_data().locally_owned_part()))
    for (const stk::mesh::Entity node : *bucket)
      localIds.push_back(mesh.identifier(node));

  std::vector<stk::mesh::EntityId> ids = gather_over_processors(mesh.parallel(), localIds);
  std::sort(ids.begin(), ids.end());
  ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
  return ids;
}

struct ConformingMeshNodeValue
{
  stk::mesh::EntityId id;
  double value;
};

} // namespace

GlobalNodeIDOrderedLevelSetValues compute_signed_distance_level_set(const ConformingMeshOptions & options,
    Surface & surface)
{
  std::vector<LS_Field> lsFields;
  const std::unique_ptr<MeshFromFile> mesh = read_conforming_mesh(options, lsFields, {});
  const stk::mesh::BulkData & bulk = mesh->bulk_data();
  const stk::mesh::MetaData & meta = mesh->meta_data();
  const LS_Field & lsField = lsFields[0];

  compute_nodal_surface_distance(bulk, FieldRef(meta.coordinate_field()), lsField.isovar, surface);

  const auto levelSet = lsField.isovar.data<double>();
  std::vector<ConformingMeshNodeValue> localValues;
  for (const stk::mesh::Bucket * bucket : bulk.get_buckets(stk::topology::NODE_RANK, conforming_mesh_level_set_nodes(meta, lsField) & meta.locally_owned_part()))
    for (const stk::mesh::Entity node : *bucket)
      localValues.push_back({bulk.identifier(node), levelSet.entity_values(node)()});

  std::vector<ConformingMeshNodeValue> nodeValues = gather_over_processors(bulk.parallel(), localValues);
  std::sort(nodeValues.begin(), nodeValues.end(),
      [](const ConformingMeshNodeValue & a, const ConformingMeshNodeValue & b) { return a.id < b.id; });

  GlobalNodeIDOrderedLevelSetValues values;
  values.reserve(nodeValues.size());
  for (const ConformingMeshNodeValue & nodeValue : nodeValues)
    values.push_back(nodeValue.value);
  return values;
}

class ConformingMesh::Impl
{
public:
  Impl(const ConformingMeshOptions & options, const GlobalNodeIDOrderedLevelSetValues & levelSetValues);

  const ConformingMeshOptions & options() const { return myOptions; }
  stk::mesh::MetaData & meta_data() const { return myMesh->meta_data(); }
  stk::mesh::BulkData & bulk_data() const { return myMesh->bulk_data(); }
  const LS_Field & level_set_field() const { return myLSFields[0]; }
  const ConformingDecompositionWithSensitivities & decomposition() const { return *myDecomposition; }
  stk::mesh::Selector cut_mesh_selector(const VoidPhaseOutput voidPhase) const;

private:
  void create_decomposition_and_set_its_options(stk::mesh::MetaData & meta);
  void set_level_set_values(const GlobalNodeIDOrderedLevelSetValues & levelSetValues);

  ConformingMeshOptions myOptions;
  std::vector<LS_Field> myLSFields;
  std::unique_ptr<MeshFromFile> myMesh;
  // Refers to the meta data of myMesh, so it is declared after it.
  std::unique_ptr<ConformingDecompositionWithSensitivities> myDecomposition;
};

ConformingMesh::Impl::Impl(const ConformingMeshOptions & options, const GlobalNodeIDOrderedLevelSetValues & levelSetValues)
: myOptions(options)
{
  myMesh = read_conforming_mesh(myOptions, myLSFields,
      [this](stk::mesh::MetaData & meta) { create_decomposition_and_set_its_options(meta); });
  set_level_set_values(levelSetValues);
  myDecomposition->decompose();
}

void ConformingMesh::Impl::create_decomposition_and_set_its_options(stk::mesh::MetaData & meta)
{
  const ConformingMeshSnappingOptions & snapping = myOptions.snapping;
  myDecomposition = std::make_unique<ConformingDecompositionWithSensitivities>(meta, myLSFields, snapping.doSnapping);

  // After the decomposition, which sets its own tolerance without snapping.
  CDFEM_Support & cdfemSupport = CDFEM_Support::get(meta);
  if (snapping.doSnapping)
  {
    cdfemSupport.set_max_edge_snap(snapping.maxSnapEdgeRatio);
    cdfemSupport.set_snapping_sharp_feature_angle_in_degrees(snapping.sharpFeatureAngleDegrees);
  }
  else if (snapping.edgeToleranceWithoutSnapping)
  {
    cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(*snapping.edgeToleranceWithoutSnapping));
  }
}

void ConformingMesh::Impl::set_level_set_values(const GlobalNodeIDOrderedLevelSetValues & levelSetValues)
{
  const stk::mesh::BulkData & mesh = bulk_data();
  const stk::mesh::Selector levelSetNodes = conforming_mesh_level_set_nodes(meta_data(), level_set_field());
  const std::vector<stk::mesh::EntityId> ids = gather_sorted_node_ids(mesh, levelSetNodes);

  ParallelErrorMessage err(mesh.parallel());
  if (levelSetValues.size() != ids.size())
    err << levelSetValues.size() << " level set values for " << ids.size() << " level set nodes on processor "
        << mesh.parallel_rank() << ".\n";
  err.require_empty("ConformingMesh: invalid level set values.");

  // Every node with the field on this processor (owned, shared or ghosted) is a level set node, so each gets its value
  // directly and the field is consistent without communication.
  auto levelSet = level_set_field().isovar.data<double, stk::mesh::ReadWrite>();
  for (const stk::mesh::Bucket * bucket : mesh.get_buckets(stk::topology::NODE_RANK, levelSetNodes))
  {
    for (const stk::mesh::Entity node : *bucket)
    {
      const auto it = std::lower_bound(ids.begin(), ids.end(), mesh.identifier(node));
      STK_ThrowRequire(it != ids.end() && *it == mesh.identifier(node));
      levelSet.entity_values(node)() = levelSetValues[it - ids.begin()];
    }
  }
}

stk::mesh::Selector ConformingMesh::Impl::cut_mesh_selector(const VoidPhaseOutput voidPhase) const
{
  const std::string voidPhaseInName = '_' + std::string(conforming_mesh_void_phase_name());
  stk::mesh::PartVector outputParts;
  for (stk::mesh::Part * part : meta_data().get_parts())
  {
    if (!stk::io::is_part_io_part(*part)) continue;
    if (voidPhase == VoidPhaseOutput::EXCLUDE_FROM_MESH && part->name().find(voidPhaseInName) != std::string::npos)
      continue;
    outputParts.push_back(part);
  }
  return AuxMetaData::get(meta_data()).active_part() & stk::mesh::selectUnion(outputParts);
}

ConformingMesh::ConformingMesh(const ConformingMeshOptions & options, const GlobalNodeIDOrderedLevelSetValues & levelSetValues)
: myImpl(std::make_unique<Impl>(options, levelSetValues))
{
}

ConformingMesh::~ConformingMesh() = default;
ConformingMesh::ConformingMesh(ConformingMesh &&) noexcept = default;
ConformingMesh & ConformingMesh::operator=(ConformingMesh &&) noexcept = default;

const ConformingMeshOptions & ConformingMesh::options() const { return myImpl->options(); }

unsigned ConformingMesh::spatial_dimension() const { return myImpl->meta_data().spatial_dimension(); }

MPI_Comm ConformingMesh::communicator() const { return myImpl->options().communicator; }

std::vector<std::string> ConformingMesh::block_names() const
{
  std::vector<std::string> names;
  for (const stk::mesh::Part * block : conforming_mesh_element_blocks(myImpl->meta_data()))
    names.push_back(block->name());
  std::sort(names.begin(), names.end());
  return names;
}

std::vector<stk::mesh::EntityId> ConformingMesh::level_set_node_ids() const
{
  return gather_sorted_node_ids(myImpl->bulk_data(), conforming_mesh_level_set_nodes(myImpl->meta_data(), myImpl->level_set_field()));
}

std::vector<stk::mesh::EntityId> ConformingMesh::cut_mesh_node_ids(const VoidPhaseOutput voidPhase) const
{
  return gather_sorted_node_ids(myImpl->bulk_data(), myImpl->cut_mesh_selector(voidPhase));
}

std::vector<LevelSetShapeSensitivity> ConformingMesh::sensitivities() const
{
  return myImpl->decomposition().sensitivities(0, myImpl->options().sensitivityMethod);
}

void ConformingMesh::write_cut_mesh(const std::string & fileName,
    const VoidPhaseOutput voidPhase,
    const int step,
    const double time) const
{
  fix_ownership_and_output_composed_mesh_with_fields(
      myImpl->bulk_data(), myImpl->cut_mesh_selector(voidPhase), fileName, step, time);
}

} // namespace krino
