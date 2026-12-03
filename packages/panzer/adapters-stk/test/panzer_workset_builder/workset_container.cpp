// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <algorithm>

#include <Teuchos_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_RCP.hpp>
#include <Teuchos_TimeMonitor.hpp>

using Teuchos::RCP;
using Teuchos::rcp;

#include "Teuchos_DefaultComm.hpp"
#include "Teuchos_GlobalMPISession.hpp"

#include "Panzer_STK_Version.hpp"
#include "PanzerAdaptersSTK_config.hpp"

#include "Panzer_WorksetContainer.hpp"
#include "Panzer_BasisDescriptor.hpp"
#include "Panzer_CellData.hpp"
#include "Panzer_IntrepidBasisFactory.hpp"
#include "Panzer_DOFManager.hpp"
#include "Panzer_Workset_Utilities.hpp"

#include "Panzer_STK_Interface.hpp"
#include "Panzer_STK_CubeHexMeshFactory.hpp"
#include "Panzer_STKConnManager.hpp"
#include "Panzer_STK_WorksetFactory.hpp"

namespace panzer {
namespace {

RCP<panzer_stk::STK_Interface>
buildHexMesh(const int x_elements,
             const int y_elements,
             const int z_elements)
{
  RCP<Teuchos::ParameterList> pl = rcp(new Teuchos::ParameterList);
  pl->set("X Elements",x_elements);
  pl->set("Y Elements",y_elements);
  pl->set("Z Elements",z_elements);

  panzer_stk::CubeHexMeshFactory factory;
  factory.setParameterList(pl);
  return factory.buildMesh(MPI_COMM_WORLD);
}

WorksetNeeds
buildHGradNeeds(const int workset_size,
                const Teuchos::RCP<const shards::CellTopology> & cell_topology)
{
  WorksetNeeds needs;
  needs.cellData = CellData(workset_size,cell_topology);
  needs.addBasis(BasisDescriptor(1,"HGrad"));
  return needs;
}

RCP<WorksetContainer>
buildWorksetContainer(const RCP<panzer_stk::STK_Interface> & mesh,
                      const std::string & element_block,
                      const WorksetNeeds & needs)
{
  RCP<panzer_stk::WorksetFactory> wkstFactory = rcp(new panzer_stk::WorksetFactory(mesh));
  RCP<WorksetContainer> wkstContainer = rcp(new WorksetContainer);
  wkstContainer->setNeeds(element_block,needs);
  wkstContainer->setFactory(wkstFactory);
  return wkstContainer;
}

int
getLocalCellCount(const RCP<panzer_stk::STK_Interface> & mesh,
                  const std::string & element_block)
{
  std::vector<stk::mesh::Entity> elements;
  mesh->getMyElements(element_block,elements);
  return elements.size();
}

std::vector<int>
chunkCellCounts(const int num_cells,
                const int workset_size)
{
  std::vector<int> counts;
  for(int remaining = num_cells; remaining > 0; ) {
    const int cells_in_workset = std::min(remaining,workset_size);
    counts.push_back(cells_in_workset);
    remaining -= cells_in_workset;
  }
  return counts;
}

void
checkCellCounts(const std::vector<Workset> & worksets,
                const std::vector<int> & expected_counts,
                Teuchos::FancyOStream & out,
                bool & success)
{
  TEST_EQUALITY(worksets.size(),expected_counts.size());

  const std::size_t shared_size = std::min(worksets.size(),expected_counts.size());
  for(std::size_t i=0; i<shared_size; ++i)
    TEST_EQUALITY(worksets[i].num_cells,expected_counts[i]);
}

} // end anonymous namespace

  TEUCHOS_UNIT_TEST(workset_container, identifiers)
  {
    using Teuchos::RCP;
    using Teuchos::rcp;

    typedef Intrepid2::Basis<PHX::Device,double,double> IntrepidBasis;

    std::string element_block = "eblock-0_0_0";
    std::string sideset = "left";
    int workset_size = 10;

    RCP<Teuchos::ParameterList> pl = rcp(new Teuchos::ParameterList);
    pl->set("X Elements",8);
    pl->set("Y Elements",8);
    pl->set("Z Elements",8);

    panzer_stk::CubeHexMeshFactory factory;
    factory.setParameterList(pl);
    RCP<panzer_stk::STK_Interface> mesh = factory.buildMesh(MPI_COMM_WORLD);
    RCP<const Teuchos::MpiComm<int> > tComm = Teuchos::rcp(new Teuchos::MpiComm<int>(MPI_COMM_WORLD));

    // build DOF Manager (with a single HDiv basis)
    /////////////////////////////////////////////////////////////
 
    // build the connection manager 
    const RCP<panzer::ConnManager> 
      conn_manager = rcp(new panzer_stk::STKConnManager(mesh));

    RCP<panzer::DOFManager> dof_manager
        = rcp(new panzer::DOFManager(conn_manager,MPI_COMM_WORLD));

    // build an intrepid basis and a related field pattern for seeding the DOFManager
    {
       RCP<IntrepidBasis> intrepid_basis
           = panzer::createIntrepid2Basis<PHX::Device,double,double>("HGrad",1,
                                                                                      *mesh->getCellTopology(element_block));
      RCP<panzer::Intrepid2FieldPattern> field_pattern = rcp(new panzer::Intrepid2FieldPattern(intrepid_basis));

      dof_manager->addField(element_block, "T", field_pattern);
    }
    dof_manager->buildGlobalUnknowns();

    // build WorksetContainer
    //////////////////////////////////////////////////////////////
    
    RCP<panzer_stk::WorksetFactory> wkstFactory 
       = rcp(new panzer_stk::WorksetFactory(mesh)); // build STK workset factory
    RCP<panzer::WorksetContainer> wkstContainer     // attach it to a workset container (uses lazy evaluation)
       = rcp(new panzer::WorksetContainer);

    // I'm surprised the needs are required
    { 
      BasisDescriptor basis_desc(1,"HGrad");
      WorksetNeeds needs;
      needs.cellData = CellData(workset_size,mesh->getCellTopology(element_block));
      needs.addBasis(basis_desc);
      wkstContainer->setNeeds(element_block,needs);
    }

    wkstContainer->setFactory(wkstFactory);
    wkstContainer->setGlobalIndexer(dof_manager);
    wkstContainer->setWorksetSize(workset_size);

    // check volume worksets, both for deviation from 0 (required) and number
    // of unique identifiers
    {
      std::vector<Workset> & worksets = *wkstContainer->getWorksets(blockDescriptor(element_block));

      std::set<std::size_t> identifiers;
      for(auto wkst : worksets) {
        // check a unique identifier 
        TEST_ASSERT(wkst.getIdentifier()!=0u);
 
        identifiers.insert(wkst.getIdentifier());
      }

      // check uniqueness of identifiers
      TEST_EQUALITY(worksets.size(),identifiers.size());
    }

    // check side set worksets, both for deviation from 0 (required) and number
    // of unique identifiers
    {

      Teuchos::RCP<std::map<unsigned,Workset> > rcp_worksets = wkstContainer->getSideWorksets(sidesetDescriptor(element_block,sideset));

      // because this is a boundary workset, sometimes these things are not relevant
      if(rcp_worksets!=Teuchos::null) {
        std::map<unsigned,Workset> & worksets = *rcp_worksets;

        TEST_ASSERT(worksets.size()>0);

        std::set<std::size_t> identifiers;
        for(auto wkst : worksets) {
          out << "IS THIS ZERO ???? " << wkst.second.getIdentifier() << " " << wkst.first << std::endl; 

          // check a unique identifier 
          TEST_ASSERT(wkst.second.getIdentifier()!=0u);
 
          identifiers.insert(wkst.second.getIdentifier());
        }

        // check uniqueness of identifiers
        TEST_EQUALITY(worksets.size(),identifiers.size());
      }
    }

    // check side set worksets, both for deviation from 0 (required) and number
    // of unique identifiers
    {
      Teuchos::RCP<std::map<unsigned,Workset> > rcp_worksets = wkstContainer->getSideWorksets(sidesetVolumeDescriptor(element_block,sideset));


      if(rcp_worksets!=Teuchos::null) {
        std::map<unsigned,Workset> & worksets = *rcp_worksets;

        TEST_ASSERT(worksets.size()>0);

        std::set<std::size_t> identifiers;
        for(auto wkst : worksets) {
          // check a unique identifier 
          TEST_ASSERT(wkst.second.getIdentifier()!=0u);
 
          identifiers.insert(wkst.second.getIdentifier());
        }

        // check uniqueness of identifiers
        TEST_EQUALITY(worksets.size(),identifiers.size());
      }
    }
  }

  TEUCHOS_UNIT_TEST(workset_container, classic_descriptor_uses_needs_when_container_size_is_default)
  {
    TEST_ASSERT(panzer::useLazyWorksetEvaluation());

    const std::string element_block = "eblock-0_0_0";
    auto mesh = buildHexMesh(8,1,1);

    // blockDescriptor(...) is CLASSIC_MODE, so the workset size must come from
    // WorksetNeeds::cellData rather than WorksetContainer::worksetSize_. Lazy
    // workset construction used to rewrite this request into an explicit size,
    // which made a default-constructed container silently build one-cell
    // worksets. Keep this test on the default-constructor path to guard that
    // regression.
    const auto needs = buildHGradNeeds(3,mesh->getCellTopology(element_block));
    auto wkstContainer = buildWorksetContainer(mesh,element_block,needs);

    const auto & worksets = *wkstContainer->getWorksets(blockDescriptor(element_block));
    checkCellCounts(worksets,chunkCellCounts(getLocalCellCount(mesh,element_block),3),out,success);
  }

  TEUCHOS_UNIT_TEST(workset_container, classic_descriptor_ignores_explicit_container_size)
  {
    TEST_ASSERT(panzer::useLazyWorksetEvaluation());

    const std::string element_block = "eblock-0_0_0";
    auto mesh = buildHexMesh(8,1,1);

    // This is the same CLASSIC_MODE contract check with an explicitly
    // conflicting container size. Even in lazy mode, blockDescriptor(...)
    // must ignore WorksetContainer::setWorksetSize(...) so the classic path
    // behaves the same way as the eager implementation and the factory's
    // documented CLASSIC_MODE semantics.
    const auto needs = buildHGradNeeds(3,mesh->getCellTopology(element_block));
    auto wkstContainer = buildWorksetContainer(mesh,element_block,needs);
    wkstContainer->setWorksetSize(4);

    const auto & worksets = *wkstContainer->getWorksets(blockDescriptor(element_block));
    checkCellCounts(worksets,chunkCellCounts(getLocalCellCount(mesh,element_block),3),out,success);
  }

  TEUCHOS_UNIT_TEST(workset_container, explicit_descriptor_still_overrides_needs)
  {
    TEST_ASSERT(panzer::useLazyWorksetEvaluation());

    const std::string element_block = "eblock-0_0_0";
    auto mesh = buildHexMesh(8,1,1);

    // Removing the lazy classic-mode rewrite must not change the nonclassic
    // contract. When a caller passes an explicit descriptor size, that newer
    // descriptor-driven request still overrides WorksetNeeds::cellData.
    const auto needs = buildHGradNeeds(3,mesh->getCellTopology(element_block));
    auto wkstContainer = buildWorksetContainer(mesh,element_block,needs);
    wkstContainer->setWorksetSize(1);

    const auto & worksets = *wkstContainer->getWorksets(WorksetDescriptor(element_block,2,false));
    checkCellCounts(worksets,chunkCellCounts(getLocalCellCount(mesh,element_block),2),out,success);
  }
}
