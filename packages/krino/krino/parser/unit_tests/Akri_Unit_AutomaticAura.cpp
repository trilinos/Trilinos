#include <gtest/gtest.h>
#include <Akri_AutomaticAura.hpp>
#include <Akri_AuxMetaData.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_InitialMeshSmoothing.hpp>
#include <Akri_RefinementSupport.hpp>
#include <stk_mesh/base/MeshBuilder.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <functional>
#include <memory>

namespace krino {

namespace {

bool does_region_with_settings_need_automatic_aura(const InitialMeshSmoothing & initialMeshSmoothing,
    const std::function<void(CDFEM_Support &, RefinementSupport &)> & setUp)
{
  std::shared_ptr<stk::mesh::MetaData> meta = stk::mesh::MeshBuilder(stk::parallel_machine_world()).set_spatial_dimension(3).create_meta_data();
  AuxMetaData::create(*meta); // interface refinement declares its node marker field through it
  CDFEM_Support & cdfemSupport = CDFEM_Support::get(*meta);
  RefinementSupport & refinementSupport = RefinementSupport::get(*meta);
  setUp(cdfemSupport, refinementSupport);
  return does_region_need_automatic_aura(cdfemSupport, initialMeshSmoothing, refinementSupport);
}

const InitialMeshSmoothing noSmoothing{};
const InitialMeshSmoothing smoothingWithSlidingBoundaryNodes{true, true, std::nullopt};
const InitialMeshSmoothing smoothingWithFixedBoundaryNodes{true, false, std::nullopt};

void nothing_else(CDFEM_Support &, RefinementSupport &) {}

}

TEST(RegionAutomaticAura, defaults_noAura)
{
  EXPECT_FALSE(does_region_with_settings_need_automatic_aura(noSmoothing, nothing_else));
}

TEST(RegionAutomaticAura, snapping_aura)
{
  EXPECT_TRUE(does_region_with_settings_need_automatic_aura(noSmoothing, [](CDFEM_Support & cdfemSupport, RefinementSupport &)
      { cdfemSupport.set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE); }));
}

TEST(RegionAutomaticAura, smoothingWithSlidingBoundaryNodes_aura)
{
  EXPECT_TRUE(does_region_with_settings_need_automatic_aura(smoothingWithSlidingBoundaryNodes, nothing_else));
}

TEST(RegionAutomaticAura, smoothingWithFixedBoundaryNodes_noAura)
{
  EXPECT_FALSE(does_region_with_settings_need_automatic_aura(smoothingWithFixedBoundaryNodes, nothing_else));
}

TEST(RegionAutomaticAura, adaptiveInterfaceRefinementWithChordalErrorEstimator_aura)
{
  EXPECT_TRUE(does_region_with_settings_need_automatic_aura(noSmoothing, [](CDFEM_Support &, RefinementSupport & refinementSupport)
      {
        refinementSupport.activate_interface_refinement(1, 3);
        refinementSupport.set_interface_refinement_chordal_error_tolerance(0.001);
      }));
}

TEST(RegionAutomaticAura, adaptiveInterfaceRefinementWithCurvatureEstimator_noAura)
{
  EXPECT_FALSE(does_region_with_settings_need_automatic_aura(noSmoothing, [](CDFEM_Support &, RefinementSupport & refinementSupport)
      {
        refinementSupport.activate_interface_refinement(1, 3);
        refinementSupport.set_interface_refinement_curvature_tolerance(0.2);
      }));
}

TEST(RegionAutomaticAura, interfaceRefinementToASingleLevel_noAura)
{
  EXPECT_FALSE(does_region_with_settings_need_automatic_aura(noSmoothing, [](CDFEM_Support &, RefinementSupport & refinementSupport)
      { refinementSupport.activate_interface_refinement(2, 2); }));
}

}
