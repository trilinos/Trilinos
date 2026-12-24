#include <Akri_SingleLevelSetConformingMesh.hpp>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Ioss_CodeTypes.h>
#include <Ioss_Utils.h>
#include <ioss_export.h>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/ExodusTranslator.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_io/IossBridge.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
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

// Ioss declares this in Ioss_Decomposition.h, which includes parmetis.h and zoltan_cpp.h unless Ioss's own private
// NO_PARMETIS_SUPPORT / NO_ZOLTAN_SUPPORT definitions are set, so it is not safe to include from outside Ioss.
namespace Ioss {
IOSS_EXPORT const Ioss::NameList & valid_decomp_methods();
}

namespace krino {

std::string_view conforming_mesh_void_phase_name() { return "void"; }

namespace {

constexpr std::string_view singleLevelSetFieldName = "LS";
constexpr size_t maxIdsInMessage = 10;

// Invalid input, found the same on every processor: thrown by the constructors and returned as a ConformingMeshError
// by the make functions.
class InvalidConformingMeshInput : public std::runtime_error
{
public:
  using std::runtime_error::runtime_error;
};

// The local messages of every processor, in processor order and the same on every processor, or nothing if no
// processor has one.  Collective.
std::optional<std::string> gather_local_errors(const stk::ParallelMachine comm, const std::string & localErrors)
{
  if (!stk::is_true_on_any_proc(comm, !localErrors.empty()))
    return std::nullopt;
  const std::vector<char> local(localErrors.begin(), localErrors.end());
  std::vector<char> all;
  stk::parallel_vector_concat(comm, local, all);
  return std::string(all.begin(), all.end());
}

// Throws InvalidConformingMeshInput on every processor if any processor has local errors.  Collective.
void throw_if_any_local_errors(const stk::ParallelMachine comm, const std::string & localErrors)
{
  if (const std::optional<std::string> errors = gather_local_errors(comm, localErrors))
    throw InvalidConformingMeshInput(*errors);
}

std::string upper_case(std::string name)
{
  std::transform(name.begin(), name.end(), name.begin(), [](const unsigned char c) { return std::toupper(c); });
  return name;
}

// The Ioss DECOMPOSITION_METHOD, or "" for a file already split per processor.
std::string decomposition_method_name(const MeshDecompositionMethod method)
{
  switch (method)
  {
    case MeshDecompositionMethod::ALREADY_DECOMPOSED: return "";
    case MeshDecompositionMethod::RIB: return "RIB";
    case MeshDecompositionMethod::RCB: return "RCB";
    case MeshDecompositionMethod::HSFC: return "HSFC";
    case MeshDecompositionMethod::LINEAR: return "LINEAR";
  }
  return "";
}

bool is_decomposition_method_supported(const std::string & methodName)
{
  if (methodName.empty()) return true;
  for (const std::string & valid : Ioss::valid_decomp_methods())
    if (upper_case(valid) == methodName) return true;
  return false;
}

bool can_read_file(const std::string & fileName)
{
  return std::ifstream(fileName).good();
}

// The file each processor reads: the file itself, or, already split per processor, this processor's part of it.
std::string file_read_by_this_processor(const ConformingMeshOptions & options)
{
  const int numProcs = stk::parallel_machine_size(options.communicator);
  if (options.decompositionMethod != MeshDecompositionMethod::ALREADY_DECOMPOSED || numProcs == 1)
    return options.fileName.string();
  return Ioss::Utils::decode_filename(options.fileName.string(), stk::parallel_machine_rank(options.communicator), numProcs);
}

void throw_if_mesh_options_invalid_before_reading(const ConformingMeshOptions & options)
{
  std::ostringstream err;
  const std::string methodName = decomposition_method_name(options.decompositionMethod);
  if (0 == stk::parallel_machine_rank(options.communicator) && !is_decomposition_method_supported(methodName))
    err << "The mesh decomposition method " << methodName << " is not supported by this build.\n";
  const std::string fileName = file_read_by_this_processor(options);
  const bool doesEveryProcessorReadTheSameFile = fileName == options.fileName.string();
  if ((!doesEveryProcessorReadTheSameFile || 0 == stk::parallel_machine_rank(options.communicator)) && !can_read_file(fileName))
    err << "The mesh file " << fileName << " cannot be read.\n";
  throw_if_any_local_errors(options.communicator, err.str());
}

void throw_if_edge_tolerance_invalid(const stk::ParallelMachine comm, const double cdfemEdgeTolerance)
{
  std::ostringstream err;
  if (0 == stk::parallel_machine_rank(comm) && !(cdfemEdgeTolerance >= 0. && cdfemEdgeTolerance < 0.5))
    err << "The CDFEM edge tolerance is " << cdfemEdgeTolerance << ", but must be at least 0 and less than 0.5.\n";
  throw_if_any_local_errors(comm, err.str());
}

// The element blocks of the mesh: element parts with a topology and no element block subsets, not declared by stk.
std::vector<stk::mesh::Part *> element_blocks(const stk::mesh::MetaData & meta)
{
  std::vector<stk::mesh::Part *> blocks;
  for (stk::mesh::Part * part : meta.get_parts())
    if (stk::mesh::is_element_block(*part) && !stk::mesh::is_auto_declared_part(*part))
      blocks.push_back(part);
  return blocks;
}

stk::mesh::PartVector design_blocks(const ConformingMeshOptions & options, const stk::mesh::MetaData & meta)
{
  const std::vector<stk::mesh::Part *> blocks = element_blocks(meta);

  // The meta data is the same on every processor, so processor 0 checks it for all.
  std::ostringstream err;
  if (0 == stk::parallel_machine_rank(options.communicator))
  {
    for (const std::string & fixedBlock : options.fixedBlocks)
      if (std::none_of(blocks.begin(), blocks.end(), [&](const stk::mesh::Part * block) { return block->name() == fixedBlock; }))
        err << "The fixed block " << fixedBlock << " is not an element block of " << options.fileName.string() << ".\n";
  }

  stk::mesh::PartVector designBlocks;
  for (stk::mesh::Part * block : blocks)
    if (options.fixedBlocks.count(block->name()) == 0)
      designBlocks.push_back(block);
  if (0 == stk::parallel_machine_rank(options.communicator) && designBlocks.empty())
    err << "Every block of " << options.fileName.string() << " is fixed, so none has the level set.\n";

  throw_if_any_local_errors(options.communicator, err.str());
  return designBlocks;
}

// The mesh of the options with the level set on its design blocks, populated and activated.  beforeCommit runs after
// the level set is declared and before the meta data is committed.
std::unique_ptr<MeshFromFile> read_mesh_with_level_set(const ConformingMeshOptions & options,
    std::vector<LS_Field> & lsFields,
    const std::function<void(stk::mesh::MetaData &)> & beforeCommit)
{
  throw_if_mesh_options_invalid_before_reading(options);

  constexpr bool useAllSidesForShells = true;
  constexpr bool readFields = false;
  auto mesh = std::make_unique<MeshFromFile>(options.fileName.string(),
      options.communicator,
      decomposition_method_name(options.decompositionMethod),
      useAllSidesForShells,
      readFields);
  stk::mesh::MetaData & meta = mesh->meta_data();

  lsFields = LSPerInterfacePolicy::setup_levelsets_on_blocks_with_void_phase_for_any_negative_levelset(
      meta, 1, design_blocks(options, meta));
  STK_ThrowRequire(lsFields.size() == 1 && lsFields[0].isovar.name() == singleLevelSetFieldName);

  if (beforeCommit) beforeCommit(meta);

  mesh->populate_mesh();
  activate_all_entities(mesh->bulk_data(), AuxMetaData::get(meta).active_part());
  return mesh;
}

// The background nodes with the level set: every node with the field except the nodes created by the decomposition.
stk::mesh::Selector level_set_nodes(const stk::mesh::MetaData & meta, const LS_Field & lsField)
{
  return stk::mesh::selectField(lsField.isovar) & !CDFEM_Support::get(meta).get_child_node_part();
}

// The ids of the owned nodes of the selector on every processor, sorted.  Collective.
std::vector<stk::mesh::EntityId> gather_sorted_node_ids(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & selector)
{
  std::vector<stk::mesh::EntityId> localIds;
  for (const stk::mesh::Bucket * bucket : mesh.get_buckets(stk::topology::NODE_RANK, selector & mesh.mesh_meta_data().locally_owned_part()))
    for (const stk::mesh::Entity node : *bucket)
      localIds.push_back(mesh.identifier(node));

  std::vector<stk::mesh::EntityId> ids;
  stk::parallel_vector_concat(mesh.parallel(), localIds, ids);
  std::sort(ids.begin(), ids.end());
  ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
  return ids;
}

void append_ids(std::ostringstream & os, const std::vector<stk::mesh::EntityId> & ids)
{
  for (size_t i = 0; i < std::min(ids.size(), maxIdsInMessage); ++i)
    os << " " << ids[i];
  if (ids.size() > maxIdsInMessage) os << " ...";
}

// The keys of levelSetValues must be exactly levelSetNodeIds.  Every processor has all the values, so processor 0
// checks them for all.  Collective.
void throw_if_level_set_values_not_exactly_at_level_set_nodes(const stk::ParallelMachine comm,
    const std::vector<stk::mesh::EntityId> & levelSetNodeIds,
    const NodalLevelSetValues & levelSetValues)
{
  std::ostringstream err;
  if (0 == stk::parallel_machine_rank(comm))
  {
    std::vector<stk::mesh::EntityId> missingIds;
    for (const stk::mesh::EntityId id : levelSetNodeIds)
      if (levelSetValues.count(id) == 0) missingIds.push_back(id);

    std::vector<stk::mesh::EntityId> unexpectedIds;
    for (const auto & [id, value] : levelSetValues)
      if (!std::binary_search(levelSetNodeIds.begin(), levelSetNodeIds.end(), id)) unexpectedIds.push_back(id);
    std::sort(unexpectedIds.begin(), unexpectedIds.end());

    if (!missingIds.empty())
    {
      err << missingIds.size() << " level set nodes have no level set value:";
      append_ids(err, missingIds);
      err << "\n";
    }
    if (!unexpectedIds.empty())
    {
      err << unexpectedIds.size() << " level set values are at nodes that are not level set nodes:";
      append_ids(err, unexpectedIds);
      err << "\n";
    }
  }
  throw_if_any_local_errors(comm, err.str());
}

} // namespace

ConformingMeshResult<NodalLevelSetValues> compute_signed_distance_level_set(const ConformingMeshOptions & options,
    Surface & surface)
{
  try
  {
    std::vector<LS_Field> lsFields;
    const std::unique_ptr<MeshFromFile> mesh = read_mesh_with_level_set(options, lsFields, {});
    const stk::mesh::BulkData & bulk = mesh->bulk_data();
    const stk::mesh::MetaData & meta = mesh->meta_data();
    const LS_Field & lsField = lsFields[0];

    compute_nodal_surface_distance(bulk, FieldRef(meta.coordinate_field()), lsField.isovar, surface);

    const auto levelSet = lsField.isovar.data<double>();
    std::vector<std::pair<stk::mesh::EntityId, double>> localValues;
    for (const stk::mesh::Bucket * bucket : bulk.get_buckets(stk::topology::NODE_RANK, level_set_nodes(meta, lsField) & meta.locally_owned_part()))
      for (const stk::mesh::Entity node : *bucket)
        localValues.emplace_back(bulk.identifier(node), levelSet.entity_values(node)());

    std::vector<std::pair<stk::mesh::EntityId, double>> allValues;
    stk::parallel_vector_concat(bulk.parallel(), localValues, allValues);
    return NodalLevelSetValues(allValues.begin(), allValues.end());
  }
  catch (const InvalidConformingMeshInput & error)
  {
    return ConformingMeshError{error.what()};
  }
}

class SingleLevelSetConformingMesh::Impl
{
public:
  Impl(const ConformingMeshOptions & options,
      const NodalLevelSetValues & levelSetValues,
      const std::function<void(CDFEM_Support &)> & setCuttingOrSnappingOptions,
      const bool doSnapping);

  stk::mesh::MetaData & meta_data() const { return myMesh->meta_data(); }
  stk::mesh::BulkData & bulk_data() const { return myMesh->bulk_data(); }
  const LS_Field & level_set_field() const { return myLSFields[0]; }
  ShapeSensitivityMethod sensitivity_method() const { return myOptions.sensitivityMethod; }
  const ConformingDecompositionWithSensitivities & decomposition() const { return *myDecomposition; }
  stk::mesh::Selector level_set_nodes() const { return krino::level_set_nodes(meta_data(), level_set_field()); }
  stk::mesh::Selector cut_mesh_selector(const VoidPhaseOutput voidPhase) const;

private:
  void set_level_set_values(const NodalLevelSetValues & levelSetValues);

  ConformingMeshOptions myOptions;
  std::vector<LS_Field> myLSFields;
  std::unique_ptr<MeshFromFile> myMesh;
  // Refers to the meta data of myMesh, so it is declared after it.
  std::unique_ptr<ConformingDecompositionWithSensitivities> myDecomposition;
};

SingleLevelSetConformingMesh::Impl::Impl(const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues,
    const std::function<void(CDFEM_Support &)> & setCuttingOrSnappingOptions,
    const bool doSnapping)
: myOptions(options)
{
  myMesh = read_mesh_with_level_set(myOptions, myLSFields,
      [&](stk::mesh::MetaData & meta)
      {
        myDecomposition = std::make_unique<ConformingDecompositionWithSensitivities>(meta, myLSFields, doSnapping);
        // After the decomposition, which sets its own defaults.
        setCuttingOrSnappingOptions(CDFEM_Support::get(meta));
      });
  set_level_set_values(levelSetValues);
  myDecomposition->decompose();
}

void SingleLevelSetConformingMesh::Impl::set_level_set_values(const NodalLevelSetValues & levelSetValues)
{
  const stk::mesh::BulkData & mesh = bulk_data();
  throw_if_level_set_values_not_exactly_at_level_set_nodes(
      mesh.parallel(), gather_sorted_node_ids(mesh, level_set_nodes()), levelSetValues);

  // Every node with the field on this processor (owned, shared or ghosted) is a level set node, so each gets its value
  // directly and the field is consistent without communication.
  auto levelSet = level_set_field().isovar.data<double, stk::mesh::ReadWrite>();
  for (const stk::mesh::Bucket * bucket : mesh.get_buckets(stk::topology::NODE_RANK, level_set_nodes()))
    for (const stk::mesh::Entity node : *bucket)
      levelSet.entity_values(node)() = levelSetValues.at(mesh.identifier(node));
}

stk::mesh::Selector SingleLevelSetConformingMesh::Impl::cut_mesh_selector(const VoidPhaseOutput voidPhase) const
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

SingleLevelSetConformingMesh::SingleLevelSetConformingMesh(const ConformingMeshCuttingOptions & cuttingOptions,
    const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues)
{
  throw_if_edge_tolerance_invalid(options.communicator, cuttingOptions.cdfemEdgeTolerance);
  const auto setCuttingOptions = [&](CDFEM_Support & cdfemSupport)
  { cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(cuttingOptions.cdfemEdgeTolerance)); };
  constexpr bool doSnapping = false;
  myImpl = std::make_unique<Impl>(options, levelSetValues, setCuttingOptions, doSnapping);
}

SingleLevelSetConformingMesh::SingleLevelSetConformingMesh(const ConformingMeshSnappingOptions & snappingOptions,
    const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues)
{
  throw_if_edge_tolerance_invalid(options.communicator, snappingOptions.cdfemEdgeTolerance);
  const auto setSnappingOptions = [&](CDFEM_Support & cdfemSupport)
  {
    cdfemSupport.set_max_edge_snap(snappingOptions.maxSnapEdgeRatio);
    cdfemSupport.set_snapping_sharp_feature_angle_in_degrees(snappingOptions.sharpFeatureAngleDegrees);
    cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(snappingOptions.cdfemEdgeTolerance));
  };
  constexpr bool doSnapping = true;
  myImpl = std::make_unique<Impl>(options, levelSetValues, setSnappingOptions, doSnapping);
}

ConformingMeshResult<SingleLevelSetConformingMesh> make_conforming_mesh_cutting_only(
    const ConformingMeshCuttingOptions & cuttingOptions,
    const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues)
{
  try
  {
    return SingleLevelSetConformingMesh(cuttingOptions, options, levelSetValues);
  }
  catch (const InvalidConformingMeshInput & error)
  {
    return ConformingMeshError{error.what()};
  }
}

ConformingMeshResult<SingleLevelSetConformingMesh> make_conforming_mesh_with_snapping(
    const ConformingMeshSnappingOptions & snappingOptions,
    const ConformingMeshOptions & options,
    const NodalLevelSetValues & levelSetValues)
{
  try
  {
    return SingleLevelSetConformingMesh(snappingOptions, options, levelSetValues);
  }
  catch (const InvalidConformingMeshInput & error)
  {
    return ConformingMeshError{error.what()};
  }
}

SingleLevelSetConformingMesh::~SingleLevelSetConformingMesh() = default;
SingleLevelSetConformingMesh::SingleLevelSetConformingMesh(SingleLevelSetConformingMesh &&) noexcept = default;
SingleLevelSetConformingMesh & SingleLevelSetConformingMesh::operator=(SingleLevelSetConformingMesh &&) noexcept = default;

unsigned SingleLevelSetConformingMesh::spatial_dimension() const { return myImpl->meta_data().spatial_dimension(); }

std::vector<stk::mesh::EntityId> SingleLevelSetConformingMesh::level_set_node_ids() const
{
  return gather_sorted_node_ids(myImpl->bulk_data(), myImpl->level_set_nodes());
}

std::vector<stk::mesh::EntityId> SingleLevelSetConformingMesh::cut_mesh_node_ids(const VoidPhaseOutput voidPhase) const
{
  return gather_sorted_node_ids(myImpl->bulk_data(), myImpl->cut_mesh_selector(voidPhase));
}

std::vector<LevelSetShapeSensitivity> SingleLevelSetConformingMesh::sensitivities() const
{
  return myImpl->decomposition().sensitivities(0, myImpl->sensitivity_method());
}

std::optional<ConformingMeshError> SingleLevelSetConformingMesh::write_cut_mesh(const std::filesystem::path & fileName,
    const VoidPhaseOutput voidPhase,
    const int step,
    const double time) const
{
  // Each processor writes its own file in parallel, all in the directory of fileName.
  const stk::mesh::BulkData & mesh = myImpl->bulk_data();
  std::ostringstream err;
  const std::filesystem::path directory = fileName.has_parent_path() ? fileName.parent_path() : std::filesystem::path(".");
  std::error_code errorCode;
  if (0 == mesh.parallel_rank() && !std::filesystem::is_directory(directory, errorCode))
    err << "The cut mesh cannot be written to " << fileName.string() << ": " << directory.string() << " is not a directory.\n";
  if (const std::optional<std::string> errors = gather_local_errors(mesh.parallel(), err.str()))
    return ConformingMeshError{*errors};

  fix_ownership_and_output_composed_mesh_with_fields(
      myImpl->bulk_data(), myImpl->cut_mesh_selector(voidPhase), fileName.string(), step, time);
  return std::nullopt;
}

} // namespace krino
