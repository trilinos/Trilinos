// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>

#include "Panzer_WorksetDescriptor.hpp"

namespace panzer {

TEUCHOS_UNIT_TEST(workset_cache, workset_descriptor_hash_matches_equality)
{
  const WorksetDescriptor classic_block("block");
  const WorksetDescriptor same_classic_block("block");
  const WorksetDescriptor all_elements_block("block", WorksetSizeType::ALL_ELEMENTS, false, true);
  const WorksetDescriptor partitioned_block("block", WorksetSizeType::ALL_ELEMENTS, true, true);
  const WorksetDescriptor no_orientation_block("block", WorksetSizeType::ALL_ELEMENTS, true, false);

  TEST_ASSERT(classic_block == same_classic_block);
  TEST_EQUALITY(std::hash<WorksetDescriptor>()(classic_block),
                std::hash<WorksetDescriptor>()(same_classic_block));

  // These flags all change how a workset is built, so descriptors that differ
  // only by these fields must not compare equal inside WorksetContainer's
  // unordered-map caches. Equality and hashing must stay in lock step or a
  // hash collision can silently return worksets built for a different request.
  TEST_ASSERT(not (classic_block == all_elements_block));
  TEST_ASSERT(not (all_elements_block == partitioned_block));
  TEST_ASSERT(not (partitioned_block == no_orientation_block));

  const WorksetDescriptor side_descriptor("block", "surface", WorksetSizeType::CLASSIC_MODE, false, true);
  const WorksetDescriptor explicit_side_descriptor("block", "surface", 4, false, true);
  const WorksetDescriptor interface_descriptor("left", "right", "surface", "surface", WorksetSizeType::CLASSIC_MODE, false, true);
  const WorksetDescriptor reversed_interface_descriptor("right", "left", "surface", "surface", WorksetSizeType::CLASSIC_MODE, false, true);

  TEST_ASSERT(not (side_descriptor == explicit_side_descriptor));
  TEST_ASSERT(not (interface_descriptor == reversed_interface_descriptor));
}

} // end namespace panzer
