#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

#include <Akri_SingleLevelSetConformingMesh.hpp>

// Only for making the test meshes and checking the results; Plato uses Akri_SingleLevelSetConformingMesh.hpp alone.
#include <Akri_AnalyticSurf.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_MeshFromFile.hpp>
#include <Akri_OutputUtils.hpp>
#include <Akri_ScopedTestFile.hpp>
#include <Ioss_ElementBlock.h>
#include <Ioss_IOFactory.h>
#include <Ioss_NodeBlock.h>
#include <Ioss_Region.h>
#include <stk_io/IossBridge.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>

namespace krino {

namespace {

constexpr double conformingMeshTestSize = 0.25;

// The unit cube in a tet mesh (with nodes at the cube corners and centers), in block_1 and, with twoBlocks, in block_2
// where x > 0.5, written to one file on processor 0.
void write_conforming_mesh_test_cube(const std::string & fileName, const bool twoBlocks)
{
  if (0 == stk::parallel_machine_rank(MPI_COMM_WORLD))
  {
    BoundingBoxMesh bboxMesh(stk::topology::TETRAHEDRON_4, MPI_COMM_SELF);
    stk::mesh::MetaData & meta = bboxMesh.meta_data();
    stk::mesh::Part & block1 = *meta.get_part("block_1");
    stk::mesh::Part & block2 = meta.declare_part_with_topology("block_2", stk::topology::TETRAHEDRON_4);
    stk::io::put_io_part_attribute(block2);
    bboxMesh.set_domain(BoundingBoxMesh::BoundingBoxType(stk::math::Vector3d::ZERO, stk::math::Vector3d(1., 1., 1.)),
        conformingMeshTestSize);
    bboxMesh.populate_mesh();

    stk::mesh::BulkData & mesh = bboxMesh.bulk_data();
    if (twoBlocks)
    {
      const auto coords = meta.coordinate_field()->data<double>();
      stk::mesh::EntityVector block2Elems;
      for (const stk::mesh::Bucket * bucket : mesh.get_buckets(stk::topology::ELEMENT_RANK, block1))
        for (const stk::mesh::Entity elem : *bucket)
        {
          double centroidX = 0.;
          for (const stk::mesh::Entity node : mesh.get_connected_entities(elem, stk::topology::NODE_RANK))
            centroidX += coords.entity_values(node)(stk::mesh::ComponentIdx(0)) / 4.;
          // The tets between the cube centers either side of x = 0.5 have their centroid on it.
          if (centroidX > 0.5 - 1.e-9) block2Elems.push_back(elem);
        }
      mesh.modification_begin();
      for (const stk::mesh::Entity elem : block2Elems)
        mesh.change_entity_parts(elem, stk::mesh::ConstPartVector{&block2}, stk::mesh::ConstPartVector{&block1});
      mesh.modification_end();
    }
    output_mesh_with_fields(mesh, block1 | block2, fileName, 1, 0.);
  }
  stk::parallel_machine_barrier(MPI_COMM_WORLD);
}

struct ConformingMeshTestNodeX
{
  stk::mesh::EntityId id;
  double x;
};

// The x coordinate of every node of the file, by id, on every processor.
std::map<stk::mesh::EntityId, double> conforming_mesh_test_node_x(const std::string & fileName)
{
  MeshFromFile meshFromFile(fileName, MPI_COMM_WORLD, "rib");
  meshFromFile.populate_mesh();
  const stk::mesh::BulkData & mesh = meshFromFile.bulk_data();
  const auto coords = mesh.mesh_meta_data().coordinate_field()->data<double>();
  std::vector<ConformingMeshTestNodeX> local;
  for (const stk::mesh::Bucket * bucket : mesh.get_buckets(stk::topology::NODE_RANK, mesh.mesh_meta_data().locally_owned_part()))
    for (const stk::mesh::Entity node : *bucket)
      local.push_back({mesh.identifier(node), coords.entity_values(node)(stk::mesh::ComponentIdx(0))});
  std::vector<ConformingMeshTestNodeX> global;
  stk::parallel_vector_concat(MPI_COMM_WORLD, local, global);

  std::map<stk::mesh::EntityId, double> nodeX;
  for (const ConformingMeshTestNodeX & node : global)
    nodeX[node.id] = node.x;
  return nodeX;
}

ConformingMeshOptions conforming_mesh_test_options(const std::string & fileName)
{
  ConformingMeshOptions options;
  options.fileName = fileName;
  options.communicator = MPI_COMM_WORLD;
  return options;
}

// The value of a result expected to have one: an error throws, failing the test with its message.
template <typename T>
T value_of(ConformingMeshResult<T> result)
{
  if (const ConformingMeshError * error = std::get_if<ConformingMeshError>(&result))
    throw std::runtime_error("Unexpected ConformingMeshError: " + error->message);
  return std::get<T>(std::move(result));
}

NodalLevelSetValues plane_level_set(const ConformingMeshOptions & options, const double planeX)
{
  Plane plane(stk::math::Vector3d(1., 0., 0.), -planeX);
  return value_of(compute_signed_distance_level_set(options, plane));
}

SingleLevelSetConformingMesh cut_mesh(const ConformingMeshOptions & options, const NodalLevelSetValues & values,
    const ConformingMeshCuttingOptions & cuttingOptions = {})
{
  return value_of(make_conforming_mesh_cutting_only(cuttingOptions, options, values));
}

std::vector<stk::mesh::EntityId> ids_where_x(const std::map<stk::mesh::EntityId, double> & nodeX,
    const std::function<bool(double)> & condition)
{
  std::vector<stk::mesh::EntityId> ids;
  for (const auto & [id, x] : nodeX)
    if (condition(x)) ids.push_back(id);
  return ids;
}

std::vector<stk::mesh::EntityId> background_ids_of(const std::vector<stk::mesh::EntityId> & ids,
    const std::map<stk::mesh::EntityId, double> & nodeX)
{
  std::vector<stk::mesh::EntityId> backgroundIds;
  for (const stk::mesh::EntityId id : ids)
    if (nodeX.count(id) > 0) backgroundIds.push_back(id);
  return backgroundIds;
}

std::vector<stk::mesh::EntityId> sorted_keys(const NodalLevelSetValues & values)
{
  std::vector<stk::mesh::EntityId> ids;
  for (const auto & [id, value] : values)
    ids.push_back(id);
  std::sort(ids.begin(), ids.end());
  return ids;
}

template <typename T>
bool is_the_same_on_every_processor(const std::vector<T> & local)
{
  std::vector<T> all;
  stk::parallel_vector_concat(MPI_COMM_WORLD, local, all);
  const size_t numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  for (size_t proc = 1; proc < numProcs; ++proc)
    if (!std::equal(local.begin(), local.end(), all.begin() + proc * local.size())) return false;
  return all.size() == numProcs * local.size();
}

// The result is an error, with the same message on every processor, that contains expectedText.
template <typename T>
void expect_error_containing(const ConformingMeshResult<T> & result, const std::string & expectedText)
{
  const ConformingMeshError * error = std::get_if<ConformingMeshError>(&result);
  ASSERT_TRUE(error != nullptr) << "expected an error containing '" << expectedText << "'";
  EXPECT_NE(std::string::npos, error->message.find(expectedText)) << error->message;
  EXPECT_TRUE(is_the_same_on_every_processor(std::vector<char>(error->message.begin(), error->message.end())));
}

std::vector<std::string> element_block_names_of_file(const std::string & fileName)
{
  Ioss::DatabaseIO * db = Ioss::IOFactory::create("exodusII", fileName, Ioss::READ_MODEL, MPI_COMM_SELF);
  STK_ThrowRequire(db != nullptr && db->ok());
  Ioss::Region io(db, "SingleLevelSetConformingMeshRegion");
  std::vector<std::string> names;
  for (const Ioss::ElementBlock * block : io.get_element_blocks())
    names.push_back(block->name());
  return names;
}

} // namespace

TEST(SingleLevelSetConformingMesh, signedDistanceFromPlane_distanceAtEachLevelSetNode)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());

  const NodalLevelSetValues values = plane_level_set(options, 0.44);
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, values);
  const std::vector<stk::mesh::EntityId> ids = mesh.level_set_node_ids();

  EXPECT_EQ(3u, mesh.spatial_dimension());
  EXPECT_TRUE(is_the_same_on_every_processor(ids));
  EXPECT_EQ(ids_where_x(nodeX, [](double) { return true; }), ids);
  EXPECT_EQ(ids, sorted_keys(values));
  for (const auto & [id, value] : values)
    EXPECT_NEAR(nodeX.at(id) - 0.44, value, 1.e-12);
}

TEST(SingleLevelSetConformingMesh, linearDecomposition_sameLevelSetNodesAsRib)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions rib = conforming_mesh_test_options(meshFile.name());
  ConformingMeshOptions linear = rib;
  linear.decompositionMethod = MeshDecompositionMethod::LINEAR;

  const NodalLevelSetValues values = plane_level_set(linear, 0.44);
  EXPECT_EQ(cut_mesh(rib, values).level_set_node_ids(), cut_mesh(linear, values).level_set_node_ids());
}

TEST(SingleLevelSetConformingMesh, fixedBlock_noLevelSetAndNotCut)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_two_blocks.g");
  write_conforming_mesh_test_cube(meshFile.name(), true);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  options.fixedBlocks = {"block_2"};

  // The plane crosses both blocks, but only the design block has the level set.  The nodes on x = 0.5 are shared with
  // the design block.
  const NodalLevelSetValues values = plane_level_set(options, 0.44);
  const std::vector<stk::mesh::EntityId> designNodes = ids_where_x(nodeX, [](double x) { return x < 0.5 + 1.e-12; });
  EXPECT_EQ(designNodes, sorted_keys(values));
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, values);
  EXPECT_EQ(designNodes, mesh.level_set_node_ids());

  // Without the void, every node of the fixed block remains.
  const std::vector<stk::mesh::EntityId> withoutVoid =
      background_ids_of(mesh.cut_mesh_node_ids(VoidPhaseOutput::EXCLUDE_FROM_MESH), nodeX);
  for (const stk::mesh::EntityId id : ids_where_x(nodeX, [](double x) { return x > 0.5 - 1.e-12; }))
    EXPECT_TRUE(std::binary_search(withoutVoid.begin(), withoutVoid.end(), id)) << id;
}

TEST(SingleLevelSetConformingMesh, planeThroughCube_cutMeshHasInterfaceNodesAndVoidNodesOnlyWhenIncluded)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, plane_level_set(options, 0.44));

  const std::vector<stk::mesh::EntityId> withVoid = mesh.cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH);
  const std::vector<stk::mesh::EntityId> withoutVoid = mesh.cut_mesh_node_ids(VoidPhaseOutput::EXCLUDE_FROM_MESH);
  EXPECT_TRUE(is_the_same_on_every_processor(withVoid));
  EXPECT_TRUE(is_the_same_on_every_processor(withoutVoid));

  EXPECT_EQ(ids_where_x(nodeX, [](double) { return true; }), background_ids_of(withVoid, nodeX));
  EXPECT_EQ(ids_where_x(nodeX, [](double x) { return x > 0.44; }), background_ids_of(withoutVoid, nodeX));

  // The interface nodes are in both.
  const size_t numInterfaceNodes = withVoid.size() - nodeX.size();
  EXPECT_GT(numInterfaceNodes, 0u);
  EXPECT_EQ(numInterfaceNodes, withoutVoid.size() - background_ids_of(withoutVoid, nodeX).size());
}

TEST(SingleLevelSetConformingMesh, negativeAtOneNode_onlyThatNodeIsVoid)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());

  const std::vector<stk::mesh::EntityId> ids = ids_where_x(nodeX, [](double) { return true; });
  const stk::mesh::EntityId voidNode = ids[ids.size() / 2];
  NodalLevelSetValues values;
  for (const stk::mesh::EntityId id : ids)
    values[id] = (id == voidNode) ? -1. : 1.;
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, values);

  std::vector<stk::mesh::EntityId> idsButVoidNode = ids;
  idsButVoidNode.erase(std::find(idsButVoidNode.begin(), idsButVoidNode.end(), voidNode));
  EXPECT_EQ(idsButVoidNode, background_ids_of(mesh.cut_mesh_node_ids(VoidPhaseOutput::EXCLUDE_FROM_MESH), nodeX));
}

// For the plane x = 0.44 as level set, each interface node moves by -1 along x for a unit increase of the level set at
// both its parents.
TEST(SingleLevelSetConformingMesh, planeThroughCube_sensitivitiesOfBackgroundParentsMoveTheInterfaceAlongX)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, plane_level_set(options, 0.44));

  const std::vector<LevelSetShapeSensitivity> sensitivities = mesh.sensitivities();
  int numSensitivities = sensitivities.size();
  EXPECT_GT(stk::get_global_sum(MPI_COMM_WORLD, numSensitivities), 0);
  for (const LevelSetShapeSensitivity & sens : sensitivities)
  {
    ASSERT_EQ(2u, sens.parentNodeIds.size());
    stk::math::Vector3d total = stk::math::Vector3d::ZERO;
    for (size_t i = 0; i < 2; ++i)
    {
      EXPECT_EQ(1u, nodeX.count(sens.parentNodeIds[i]));
      total += sens.dCoordsdParentLevelSets[i];
    }
    EXPECT_NEAR(-1., total[0], 1.e-9);
  }
}

// The plane x = 0.51 is 0.04 of an edge from the nodes on x = 0.5: snapping moves them onto it, and a CDFEM edge
// tolerance of 0.1 cuts the edges at them, so either makes fewer interface nodes than cutting every edge.
TEST(SingleLevelSetConformingMesh, planeNearNodes_snappingAndEdgeToleranceCaptureTheNodes)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const NodalLevelSetValues values = plane_level_set(options, 0.51);
  const size_t numCutEveryEdge = cut_mesh(options, values).cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH).size();

  const SingleLevelSetConformingMesh snapped = value_of(make_conforming_mesh_with_snapping({}, options, values));
  EXPECT_LT(snapped.cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH).size(), numCutEveryEdge);

  ConformingMeshCuttingOptions edgeTolerance;
  edgeTolerance.cdfemEdgeTolerance = 0.1;
  EXPECT_LT(cut_mesh(options, values, edgeTolerance).cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH).size(), numCutEveryEdge);
}

TEST(SingleLevelSetConformingMesh, writeCutMesh_levelSetAndVoidBlocksOnlyWhenIncluded)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  if (!is_parallel_io_enabled() && stk::parallel_machine_size(comm) > 1) return;

  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, plane_level_set(options, 0.44));

  const ScopedTestFile withoutVoidFile("single_ls_conforming_mesh_cut.e");
  EXPECT_FALSE(mesh.write_cut_mesh(withoutVoidFile.name(), VoidPhaseOutput::EXCLUDE_FROM_MESH).has_value());
  const ScopedTestFile withVoidFile("single_ls_conforming_mesh_cut_with_void.e");
  EXPECT_FALSE(mesh.write_cut_mesh(withVoidFile.name(), VoidPhaseOutput::INCLUDE_IN_MESH).has_value());
  const size_t numNodes = mesh.cut_mesh_node_ids(VoidPhaseOutput::EXCLUDE_FROM_MESH).size();

  if (0 == stk::parallel_machine_rank(comm))
  {
    {
      Ioss::DatabaseIO * db = Ioss::IOFactory::create("exodusII", withoutVoidFile.name(), Ioss::READ_MODEL, MPI_COMM_SELF);
      ASSERT_TRUE(db != nullptr && db->ok());
      Ioss::Region io(db, "SingleLevelSetConformingMeshRegion");
      EXPECT_EQ(numNodes, size_t(io.get_property("node_count").get_int()));
      EXPECT_TRUE(io.get_node_blocks()[0]->field_exists("LS"));
    }
    for (const std::string & name : element_block_names_of_file(withoutVoidFile.name()))
      EXPECT_EQ(std::string::npos, name.find(conforming_mesh_void_phase_name())) << name;
    const std::vector<std::string> withVoidNames = element_block_names_of_file(withVoidFile.name());
    EXPECT_TRUE(std::find(withVoidNames.begin(), withVoidNames.end(), "block_1_void") != withVoidNames.end());
  }
}

TEST(SingleLevelSetConformingMesh, invalidMeshOptions_errorOnEveryProcessor)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_two_blocks.g");
  write_conforming_mesh_test_cube(meshFile.name(), true);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const NodalLevelSetValues values = plane_level_set(options, 0.44);
  Plane plane(stk::math::Vector3d(1., 0., 0.), -0.44);

  ConformingMeshOptions missingFile = options;
  missingFile.fileName = "no_such_single_ls_conforming_mesh.g";
  expect_error_containing(compute_signed_distance_level_set(missingFile, plane), "cannot be read");
  expect_error_containing(make_conforming_mesh_cutting_only({}, missingFile, values), "cannot be read");
  expect_error_containing(make_conforming_mesh_with_snapping({}, missingFile, values), "cannot be read");

  ConformingMeshOptions unknownBlock = options;
  unknownBlock.fixedBlocks = {"block_3"};
  expect_error_containing(compute_signed_distance_level_set(unknownBlock, plane), "block_3");
  expect_error_containing(make_conforming_mesh_cutting_only({}, unknownBlock, values), "block_3");

  ConformingMeshOptions everyBlockFixed = options;
  everyBlockFixed.fixedBlocks = {"block_1", "block_2"};
  expect_error_containing(make_conforming_mesh_cutting_only({}, everyBlockFixed, values), "Every block");
}

TEST(SingleLevelSetConformingMesh, edgeToleranceOfHalfOrMore_errorOnEveryProcessor)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const NodalLevelSetValues values = plane_level_set(options, 0.44);

  ConformingMeshCuttingOptions cutting;
  cutting.cdfemEdgeTolerance = 0.5;
  expect_error_containing(make_conforming_mesh_cutting_only(cutting, options, values), "edge tolerance");
  ConformingMeshSnappingOptions snapping;
  snapping.cdfemEdgeTolerance = -0.1;
  expect_error_containing(make_conforming_mesh_with_snapping(snapping, options, values), "edge tolerance");
}

TEST(SingleLevelSetConformingMesh, levelSetValuesNotExactlyAtLevelSetNodes_errorNamingTheIds)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_two_blocks.g");
  write_conforming_mesh_test_cube(meshFile.name(), true);
  ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  options.fixedBlocks = {"block_2"};
  const NodalLevelSetValues values = plane_level_set(options, 0.44);

  const stk::mesh::EntityId firstId = sorted_keys(values).front();
  NodalLevelSetValues missingOne = values;
  missingOne.erase(firstId);
  expect_error_containing(make_conforming_mesh_cutting_only({}, options, missingOne),
      "1 level set nodes have no level set value: " + std::to_string(firstId));

  // The nodes of the fixed block not shared with the design block are not level set nodes.
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const stk::mesh::EntityId fixedNode = ids_where_x(nodeX, [](double x) { return x > 0.5 + 1.e-12; }).front();
  NodalLevelSetValues withFixedNode = values;
  withFixedNode[fixedNode] = 1.;
  expect_error_containing(make_conforming_mesh_with_snapping({}, options, withFixedNode),
      "1 level set values are at nodes that are not level set nodes: " + std::to_string(fixedNode));
}

TEST(SingleLevelSetConformingMesh, writeCutMeshToMissingDirectory_errorOnEveryProcessor)
{
  const ScopedTestFile meshFile("single_ls_conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const SingleLevelSetConformingMesh mesh = cut_mesh(options, plane_level_set(options, 0.44));

  const std::optional<ConformingMeshError> error =
      mesh.write_cut_mesh("no_such_directory_for_single_ls/cut.e", VoidPhaseOutput::INCLUDE_IN_MESH);
  ASSERT_TRUE(error.has_value());
  EXPECT_NE(std::string::npos, error->message.find("not a directory")) << error->message;
  EXPECT_TRUE(is_the_same_on_every_processor(std::vector<char>(error->message.begin(), error->message.end())));
}

} // namespace krino
