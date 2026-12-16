#include <gtest/gtest.h>
#include <Akri_AuxMetaData.hpp>
#include <Akri_CurvatureErrorEstimator.hpp>
#include <Akri_RefinementSupport.hpp>
#include <stk_mesh/base/MeshBuilder.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <functional>
#include <memory>

namespace krino {

namespace {

struct InterfaceRefinementErrorEstimatorUse
{
  bool usesErrorEstimator;
  bool needsAura;
};

InterfaceRefinementErrorEstimatorUse interface_refinement_error_estimator_use(const std::function<void(RefinementSupport &)> & setUp)
{
  std::shared_ptr<stk::mesh::MetaData> meta = stk::mesh::MeshBuilder(stk::parallel_machine_world()).set_spatial_dimension(3).create_meta_data();
  AuxMetaData::create(*meta); // interface refinement declares its node marker field through it
  RefinementSupport & refinementSupport = RefinementSupport::get(*meta);
  setUp(refinementSupport);
  return {does_interface_refinement_use_error_estimator(refinementSupport), does_interface_refinement_error_estimator_need_aura(refinementSupport)};
}

void expect_interface_refinement_error_estimator_use(const std::function<void(RefinementSupport &)> & setUp, const bool usesErrorEstimator, const bool needsAura)
{
  const InterfaceRefinementErrorEstimatorUse use = interface_refinement_error_estimator_use(setUp);
  EXPECT_EQ(usesErrorEstimator, use.usesErrorEstimator);
  EXPECT_EQ(needsAura, use.needsAura);
}

}

TEST(InterfaceRefinementErrorEstimator, noInterfaceRefinement_noEstimatorNoAura)
{
  expect_interface_refinement_error_estimator_use([](RefinementSupport &) {}, false, false);
}

TEST(InterfaceRefinementErrorEstimator, maximumLevelEqualToMinimum_noEstimatorNoAura)
{
  expect_interface_refinement_error_estimator_use([](RefinementSupport & support) { support.activate_interface_refinement(2, 2); }, false, false);
}

TEST(InterfaceRefinementErrorEstimator, maximumLevelAboveMinimumWithoutTolerances_facetAngleEstimatorNeedsAura)
{
  expect_interface_refinement_error_estimator_use([](RefinementSupport & support) { support.activate_interface_refinement(1, 3); }, true, true);
}

TEST(InterfaceRefinementErrorEstimator, chordalErrorTolerance_chordalErrorEstimatorNeedsAura)
{
  expect_interface_refinement_error_estimator_use([](RefinementSupport & support)
      {
        support.activate_interface_refinement(1, 3);
        support.set_interface_refinement_chordal_error_tolerance(0.001);
      }, true, true);
}

TEST(InterfaceRefinementErrorEstimator, curvatureTolerance_curvatureTimesElementSizeEstimatorNeedsNoAura)
{
  expect_interface_refinement_error_estimator_use([](RefinementSupport & support)
      {
        support.activate_interface_refinement(1, 3);
        support.set_interface_refinement_curvature_tolerance(0.2);
      }, true, false);
}

TEST(InterfaceRefinementErrorEstimator, chordalErrorAndCurvatureTolerances_chordalErrorEstimatorNeedsAura)
{
  expect_interface_refinement_error_estimator_use([](RefinementSupport & support)
      {
        support.activate_interface_refinement(1, 3);
        support.set_interface_refinement_chordal_error_tolerance(0.001);
        support.set_interface_refinement_curvature_tolerance(0.2);
      }, true, true);
}

}
