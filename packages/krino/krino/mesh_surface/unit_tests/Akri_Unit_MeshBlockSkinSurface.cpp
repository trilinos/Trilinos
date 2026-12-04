// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_MeshBlockSkinSurface.hpp>
#include <Akri_ScopedTestFile.hpp>
#include <Akri_Unit_MultiBlockMesh.hpp>

#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace krino
{

namespace
{

// The two hexes of two_hex_blocks, with the quadrilateral between them not planar, in a file written by
// processor 0 and removed at the end.
class TwoHexBlocksFile
{
public:
  static constexpr double sharedNodeShift = 0.2;

  TwoHexBlocksFile()
  {
    write_mesh_file_on_processor_0(myFile.name(),
        [](const stk::ParallelMachine comm) { return two_hex_blocks(sharedNodeShift, comm); });
  }

  const std::string & filename() const { return myFile.name(); }

private:
  ScopedTestFile myFile{"MeshBlockSkinSurfaceTwoHexBlocks.e"};
};

std::unique_ptr<MeshBlockSkinSurface> build_prepared_block_skin(std::shared_ptr<BlockSkinMeshFile> file,
    const std::vector<std::string> & blockNames,
    const int sign)
{
  auto skin = std::make_unique<MeshBlockSkinSurface>(3, file, blockNames, sign);
  skin->prepare_to_compute(0., skinQueryBox, 0.);
  return skin;
}

size_t global_count_of_owned_facets(const MeshFacetedSurface & surface)
{
  const size_t local = surface.num_owned_facets();
  size_t global = 0;
  stk::all_reduce_sum(MPI_COMM_WORLD, &local, &global, 1);
  return global;
}

std::vector<stk::math::Vector3d> points_in_and_around_two_hexes()
{
  std::vector<stk::math::Vector3d> points;
  for (double x = -0.45; x < 2.5; x += 0.3)
    for (double y = -0.45; y < 1.5; y += 0.3)
      for (double z = -0.45; z < 1.5; z += 0.3)
        points.push_back(stk::math::Vector3d(x, y, z));
  return points;
}

// Two unit hexes in block_1, sharing the quadrilateral x = 1, written to a file by processor 0, with that
// quadrilateral, which is inside the block, in a sideset if isSharedSideInSideset.
void write_two_hexes_of_one_block_file(const std::string & filename, const bool isSharedSideInSideset)
{
  if (0 == stk::parallel_machine_rank(MPI_COMM_WORLD))
  {
    std::shared_ptr<stk::mesh::MetaData> meta = stk::mesh::MeshBuilder().set_spatial_dimension(3).create_meta_data();
    stk::mesh::Part & block = meta->declare_part_with_topology("block_1", stk::topology::HEXAHEDRON_8);
    stk::io::put_io_part_attribute(block);
    meta->set_part_id(block, 1);
    stk::mesh::Part & sideset = meta->declare_part_with_topology("surface_1", stk::topology::QUAD_4);
    stk::io::put_io_part_attribute(sideset);
    meta->set_part_id(sideset, 1);
    meta->set_surface_to_block_mapping(&sideset, {&block});
    auto & coords = meta->declare_field<double>(stk::topology::NODE_RANK, "coordinates", 1);
    stk::mesh::put_field_on_mesh(coords, meta->universal_part(), 3, nullptr);
    meta->set_coordinate_field(&coords);
    meta->commit();

    std::unique_ptr<stk::mesh::BulkData> mesh = stk::mesh::MeshBuilder(MPI_COMM_SELF).create(meta);
    mesh->modification_begin();
    // ids 1-6 at z=0 and 7-12 at z=1, at (0,0) (1,0) (1,1) (0,1) (2,0) (2,1); the shared side is 2, 3, 9, 8.
    const stk::mesh::Entity hex1 = stk::mesh::declare_element(*mesh, block, 1, stk::mesh::EntityIdVector{1, 2, 3, 4, 7, 8, 9, 10});
    stk::mesh::declare_element(*mesh, block, 2, stk::mesh::EntityIdVector{2, 5, 6, 3, 8, 11, 12, 9});
    if (isSharedSideInSideset)
      mesh->declare_element_side(hex1, 1, stk::mesh::PartVector{&sideset});
    mesh->modification_end();

    const std::array<std::array<double, 2>, 6> xy{{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {2, 0}, {2, 1}}};
    auto coordsData = coords.data<stk::mesh::ReadWrite>();
    for (stk::mesh::EntityId id = 1; id <= 12; ++id)
    {
      auto x = coordsData.entity_values(mesh->get_entity(stk::topology::NODE_RANK, id));
      x(stk::mesh::ComponentIdx(0)) = xy[(id - 1) % 6][0];
      x(stk::mesh::ComponentIdx(1)) = xy[(id - 1) % 6][1];
      x(stk::mesh::ComponentIdx(2)) = (id <= 6) ? 0. : 1.;
    }

    stk::io::StkMeshIoBroker io(MPI_COMM_SELF);
    io.set_bulk_data(*mesh);
    const size_t output = io.create_output_mesh(filename, stk::io::WRITE_RESULTS);
    io.write_output_mesh(output);
  }
  stk::parallel_machine_barrier(MPI_COMM_WORLD);
}

} // namespace

// A side the file has inside a block, here in a sideset, is not on the block's skin: the skin is that of
// the same file without the sideset, its 10 outer quadrilaterals.
TEST(MeshBlockSkinSurface, sidesetSideInsideTheBlock_isNotOnItsSkin)
{
  const ScopedTestFile withSideset("MeshBlockSkinSurfaceTwoHexesWithSideset.e");
  const ScopedTestFile withoutSideset("MeshBlockSkinSurfaceTwoHexesWithoutSideset.e");
  write_two_hexes_of_one_block_file(withSideset.name(), true);
  write_two_hexes_of_one_block_file(withoutSideset.name(), false);

  const auto skin = build_prepared_block_skin(get_block_skin_mesh_file(MPI_COMM_WORLD, withSideset.name()), {"block_1"}, 1);
  const auto expectedSkin = build_prepared_block_skin(get_block_skin_mesh_file(MPI_COMM_WORLD, withoutSideset.name()), {"block_1"}, 1);

  EXPECT_EQ(20u, global_count_of_owned_facets(*skin));
  EXPECT_EQ(global_count_of_owned_facets(*expectedSkin), global_count_of_owned_facets(*skin));
  for (auto & x : points_in_and_around_two_hexes())
  {
    EXPECT_DOUBLE_EQ(expectedSkin->point_signed_distance(x), skin->point_signed_distance(x)) << "at " << x;
  }
}

// Reading the file gives the skins of the mesh it was written from: of each block and of both, with any
// sign, the same number of facets and vertices and the same signed distances.
TEST(MeshBlockSkinSurface, twoHexBlocksFile_skinsAreThoseOfTheMeshItWasWrittenFrom)
{
  const TwoHexBlocksFile file;
  const MultiBlockMesh mesh = two_hex_blocks(TwoHexBlocksFile::sharedNodeShift);
  for (const std::vector<unsigned> & blockIndices : std::vector<std::vector<unsigned>>{{0}, {1}, {0, 1}})
    for (const int sign : {1, -1})
    {
      std::vector<std::string> blockNames;
      for (auto b : blockIndices)
        blockNames.push_back(mesh.myBlocks[b]->name());
      const auto fileSkin = build_prepared_block_skin(get_block_skin_mesh_file(MPI_COMM_WORLD, file.filename()), blockNames, sign);
      const auto memorySkin = mesh.build_skin(blockIndices, sign);

      EXPECT_EQ(global_count_of_owned_facets(*memorySkin), global_count_of_owned_facets(*fileSkin));
      EXPECT_EQ(memorySkin->global_num_vertices(), fileSkin->global_num_vertices());
      for (auto & x : points_in_and_around_two_hexes())
      {
        EXPECT_DOUBLE_EQ(memorySkin->point_signed_distance(x), fileSkin->point_signed_distance(x)) << "at " << x;
      }
    }
}

// The bounding box is that of the blocks' nodes, before the facets are built and after the file's mesh is
// let go.
TEST(MeshBlockSkinSurface, twoHexBlocksFile_boundingBoxIsThatOfTheBlocksNodes)
{
  const TwoHexBlocksFile file;
  MeshBlockSkinSurface skin(3, get_block_skin_mesh_file(MPI_COMM_WORLD, file.filename()), {"block_2"}, 1);
  const BoundingBox expected(stk::math::Vector3d(1, 0, 0), stk::math::Vector3d(2, 1, 1));
  for (const bool isPrepared : {false, true})
  {
    if (isPrepared)
      skin.prepare_to_compute(0., skinQueryBox, 0.);
    BoundingBox bbox;
    skin.insert_into(bbox);
    EXPECT_EQ(expected.get_min(), bbox.get_min()) << "prepared " << isPrepared;
    EXPECT_EQ(expected.get_max(), bbox.get_max()) << "prepared " << isPrepared;
  }
}

// The surfaces of one file share its mesh, read once, which is let go when the last of them has its facets.
TEST(MeshBlockSkinSurface, surfacesOfOneFile_shareItsMeshAndLetItGoOnceBuilt)
{
  const TwoHexBlocksFile file;
  auto sharedFile = get_block_skin_mesh_file(MPI_COMM_WORLD, file.filename());
  EXPECT_EQ(sharedFile, get_block_skin_mesh_file(MPI_COMM_WORLD, file.filename()));
  MeshBlockSkinSurface skin1(3, sharedFile, {"block_1"}, 1);
  MeshBlockSkinSurface skin2(3, sharedFile, {"block_2"}, 1);
  const std::weak_ptr<BlockSkinMeshFile> heldFile = sharedFile;
  sharedFile.reset();

  skin1.prepare_to_compute(0., skinQueryBox, 0.);
  EXPECT_FALSE(heldFile.expired());
  skin2.prepare_to_compute(0., skinQueryBox, 0.);
  EXPECT_TRUE(heldFile.expired());
}

// A name that is not a block of the file is an error that lists the file's blocks.
TEST(MeshBlockSkinSurface, nameThatIsNotABlock_throwsListingTheBlocks)
{
  const TwoHexBlocksFile file;
  MeshBlockSkinSurface skin(3, get_block_skin_mesh_file(MPI_COMM_WORLD, file.filename()), {"block_7"}, 1);
  try
  {
    skin.prepare_to_compute(0., skinQueryBox, 0.);
    ADD_FAILURE() << "expected an error for block_7";
  }
  catch (const std::exception & error)
  {
    const std::string message = error.what();
    EXPECT_NE(std::string::npos, message.find("no block named block_7")) << message;
    EXPECT_NE(std::string::npos, message.find("block_1 block_2")) << message;
  }
}

} // namespace krino
