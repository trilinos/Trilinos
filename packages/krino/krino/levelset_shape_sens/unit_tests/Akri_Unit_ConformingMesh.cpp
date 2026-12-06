#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include <Akri_ConformingMesh.hpp>

// Only for making the test meshes and checking the results; Plato uses Akri_ConformingMesh.hpp alone.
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

ConformingMeshOptions conforming_mesh_test_options(const std::string & fileName, const bool doSnapping = false)
{
  ConformingMeshOptions options(MPI_COMM_WORLD);
  options.fileName = fileName;
  options.snapping.doSnapping = doSnapping;
  return options;
}

GlobalNodeIDOrderedLevelSetValues plane_level_set(const ConformingMeshOptions & options, const double planeX)
{
  Plane plane(stk::math::Vector3d(1., 0., 0.), -planeX);
  return compute_signed_distance_level_set(options, plane);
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

bool is_the_same_on_every_processor(const std::vector<stk::mesh::EntityId> & ids)
{
  std::vector<stk::mesh::EntityId> allIds;
  stk::parallel_vector_concat(MPI_COMM_WORLD, ids, allIds);
  const size_t numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  for (size_t proc = 1; proc < numProcs; ++proc)
    if (!std::equal(ids.begin(), ids.end(), allIds.begin() + proc * ids.size())) return false;
  return allIds.size() == numProcs * ids.size();
}

} // namespace

TEST(ConformingMesh, planeThroughCube_optionsKeptAndPhaseBlocksNamed)
{
  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const ConformingMesh mesh(options, plane_level_set(options, 0.44));

  EXPECT_EQ(meshFile.name(), mesh.options().fileName);
  EXPECT_FALSE(mesh.options().snapping.doSnapping);
  EXPECT_EQ(3u, mesh.spatial_dimension());
  const std::vector<std::string> names = mesh.block_names();
  EXPECT_TRUE(std::is_sorted(names.begin(), names.end()));
  for (const std::string name : {"block_1", "block_1_nonconformal", "block_1_void"})
    EXPECT_TRUE(std::find(names.begin(), names.end(), name) != names.end()) << name;
}

TEST(ConformingMesh, invalidOptionsOrValues_throwOnEveryProcessor)
{
  const ScopedTestFile meshFile("conforming_mesh_two_blocks.g");
  write_conforming_mesh_test_cube(meshFile.name(), true);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const GlobalNodeIDOrderedLevelSetValues values = plane_level_set(options, 0.44);

  ConformingMeshOptions missingFile = options;
  missingFile.fileName = "no_such_conforming_mesh.g";
  EXPECT_ANY_THROW(const ConformingMesh mesh(missingFile, values));

  ConformingMeshOptions unknownBlock = options;
  unknownBlock.fixedBlocks = {"block_3"};
  EXPECT_ANY_THROW(const ConformingMesh mesh(unknownBlock, values));

  ConformingMeshOptions everyBlockFixed = options;
  everyBlockFixed.fixedBlocks = {"block_1", "block_2"};
  EXPECT_ANY_THROW(const ConformingMesh mesh(everyBlockFixed, values));

  ConformingMeshOptions halfEdgeTolerance = options;
  halfEdgeTolerance.snapping.edgeToleranceWithoutSnapping = 0.5;
  EXPECT_ANY_THROW(const ConformingMesh mesh(halfEdgeTolerance, values));

  const GlobalNodeIDOrderedLevelSetValues oneTooFew(values.begin() + 1, values.end());
  EXPECT_ANY_THROW(const ConformingMesh mesh(options, oneTooFew));
}

TEST(ConformingMesh, signedDistanceFromPlane_distanceAtEachLevelSetNodeInIdOrder)
{
  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());

  const GlobalNodeIDOrderedLevelSetValues values = plane_level_set(options, 0.44);
  const ConformingMesh mesh(options, values);
  const std::vector<stk::mesh::EntityId> ids = mesh.level_set_node_ids();

  EXPECT_TRUE(is_the_same_on_every_processor(ids));
  EXPECT_EQ(ids_where_x(nodeX, [](double) { return true; }), ids);
  ASSERT_EQ(ids.size(), values.size());
  for (size_t i = 0; i < ids.size(); ++i)
    EXPECT_NEAR(nodeX.at(ids[i]) - 0.44, values[i], 1.e-12);
}

TEST(ConformingMesh, fixedBlock_noLevelSetAndNotCut)
{
  const ScopedTestFile meshFile("conforming_mesh_two_blocks.g");
  write_conforming_mesh_test_cube(meshFile.name(), true);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  options.fixedBlocks = {"block_2"};

  // The plane crosses both blocks, but only the design block has the level set.
  const GlobalNodeIDOrderedLevelSetValues values = plane_level_set(options, 0.44);
  const ConformingMesh mesh(options, values);

  // The nodes on x = 0.5 are shared with the design block.
  EXPECT_EQ(ids_where_x(nodeX, [](double x) { return x < 0.5 + 1.e-12; }), mesh.level_set_node_ids());
  EXPECT_EQ(mesh.level_set_node_ids().size(), values.size());

  const std::vector<std::string> names = mesh.block_names();
  EXPECT_TRUE(std::find(names.begin(), names.end(), "block_1_void") != names.end());
  for (const std::string & name : names)
    EXPECT_TRUE(name == "block_2" || name.find("block_2") == std::string::npos) << name;
}

TEST(ConformingMesh, planeThroughCube_cutMeshHasInterfaceNodesAndVoidNodesOnlyWhenIncluded)
{
  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const ConformingMesh mesh(options, plane_level_set(options, 0.44));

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

TEST(ConformingMesh, negativeAtOneNode_onlyThatNodeIsVoid)
{
  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());

  const std::vector<stk::mesh::EntityId> ids = ids_where_x(nodeX, [](double) { return true; });
  const size_t voidNode = ids.size() / 2;
  GlobalNodeIDOrderedLevelSetValues values(ids.size(), 1.);
  values[voidNode] = -1.;
  const ConformingMesh mesh(options, values);

  std::vector<stk::mesh::EntityId> idsButVoidNode = ids;
  idsButVoidNode.erase(idsButVoidNode.begin() + voidNode);
  EXPECT_EQ(idsButVoidNode, background_ids_of(mesh.cut_mesh_node_ids(VoidPhaseOutput::EXCLUDE_FROM_MESH), nodeX));
}

// For the plane x = 0.44 as level set, each interface node moves by -1 along x for a unit increase of the level set at
// both its parents.
TEST(ConformingMesh, planeThroughCube_sensitivitiesOfBackgroundParentsMoveTheInterfaceAlongX)
{
  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const std::map<stk::mesh::EntityId, double> nodeX = conforming_mesh_test_node_x(meshFile.name());
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const ConformingMesh mesh(options, plane_level_set(options, 0.44));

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

// The plane x = 0.51 is 0.04 of an edge from the nodes on x = 0.5: snapping moves them onto it, and an edge tolerance
// of 0.1 cuts the edges at them, so either makes fewer interface nodes than cutting every edge.
TEST(ConformingMesh, planeNearNodes_snappingAndEdgeToleranceCaptureTheNodes)
{
  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions cutEveryEdge = conforming_mesh_test_options(meshFile.name());
  const GlobalNodeIDOrderedLevelSetValues values = plane_level_set(cutEveryEdge, 0.51);
  const size_t numCutEveryEdge = ConformingMesh(cutEveryEdge, values).cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH).size();

  const ConformingMeshOptions snap = conforming_mesh_test_options(meshFile.name(), true);
  EXPECT_LT(ConformingMesh(snap, values).cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH).size(), numCutEveryEdge);

  ConformingMeshOptions edgeTolerance = cutEveryEdge;
  edgeTolerance.snapping.edgeToleranceWithoutSnapping = 0.1;
  EXPECT_LT(ConformingMesh(edgeTolerance, values).cut_mesh_node_ids(VoidPhaseOutput::INCLUDE_IN_MESH).size(), numCutEveryEdge);
}

TEST(ConformingMesh, writeCutMeshWithoutVoid_itsNodesAndLevelSetWithoutVoidBlocks)
{
  const stk::ParallelMachine comm = MPI_COMM_WORLD;
  if (!is_parallel_io_enabled() && stk::parallel_machine_size(comm) > 1) return;

  const ScopedTestFile meshFile("conforming_mesh_cube.g");
  write_conforming_mesh_test_cube(meshFile.name(), false);
  const ConformingMeshOptions options = conforming_mesh_test_options(meshFile.name());
  const ConformingMesh mesh(options, plane_level_set(options, 0.44));

  const ScopedTestFile outputFile("conforming_mesh_cut.e");
  mesh.write_cut_mesh(outputFile.name(), VoidPhaseOutput::EXCLUDE_FROM_MESH);
  const size_t numNodes = mesh.cut_mesh_node_ids(VoidPhaseOutput::EXCLUDE_FROM_MESH).size();

  if (0 == stk::parallel_machine_rank(comm))
  {
    Ioss::DatabaseIO * db = Ioss::IOFactory::create("exodusII", outputFile.name(), Ioss::READ_MODEL, MPI_COMM_SELF);
    ASSERT_TRUE(db != nullptr && db->ok());
    Ioss::Region io(db, "ConformingMeshRegion");
    EXPECT_EQ(numNodes, size_t(io.get_property("node_count").get_int()));
    EXPECT_TRUE(io.get_node_blocks()[0]->field_exists(std::string(conforming_mesh_level_set_field_name())));
    for (const Ioss::ElementBlock * block : io.get_element_blocks())
      EXPECT_EQ(std::string::npos, block->name().find(conforming_mesh_void_phase_name())) << block->name();
  }
}

} // namespace krino
