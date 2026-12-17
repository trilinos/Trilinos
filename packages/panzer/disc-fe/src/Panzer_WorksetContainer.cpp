// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "Panzer_WorksetContainer.hpp"

#include "Panzer_IntrepidOrientation.hpp"
#include "Panzer_OrientationsInterface.hpp"

#include "Panzer_Workset_Utilities.hpp"
#include "Panzer_CommonArrayFactories.hpp"
#include "Panzer_OrientationContainer.hpp"
#include "Panzer_Dimension.hpp"
#include "Panzer_LegacyIntegrationRuleDescriptor.hpp"

namespace panzer {

namespace {

// Cells with orientations: owned and ghost cells, since virtual cells have none.
// Worksets from the legacy builders do not set the owned count, so use num_cells.
int numOrientationCells(const WorksetDetails & details)
{
  const int num_cells = details.numOwnedCells() + details.numGhostCells();
  return (num_cells > 0) ? num_cells : details.num_cells;
}

}

//! Default contructor, starts with no workset factory objects
WorksetContainer::WorksetContainer()
   : worksetSize_(1)
{}
WorksetContainer::WorksetContainer(const Teuchos::RCP<const WorksetFactoryBase> & factory,
                                   const std::map<std::string,WorksetNeeds> & needs)
   : wkstFactory_(factory), worksetSize_(0)
{
  // thats all!
  ebToNeeds_ = needs;
}

/** Copies the workset factory and the workset size, but not constructed
  * worksets.
  */
WorksetContainer::WorksetContainer(const WorksetContainer & wc)
   : wkstFactory_(wc.wkstFactory_)
   , worksetSize_(wc.worksetSize_)
{
}

/** Clear all allocated worksets, maintain the workset factory and element to physics
  * block map.
  */
void WorksetContainer::clear()
{
   this->clearVolumeWorksets();
   this->clearSideWorksets();
}

void WorksetContainer::clearVolumeWorksets()
{
  worksets_.clear();
}

void WorksetContainer::clearSideWorksets()
{
  sideWorksets_.clear();
}

void WorksetContainer::
setNeeds(const std::string & eBlock,const WorksetNeeds & needs)
{
  clear(); // clear out old worksets
  ebToNeeds_[eBlock] = needs;
}

//! Look up an input physics block, throws an exception if it can be found.
const WorksetNeeds & WorksetContainer::lookupNeeds(const std::string & eBlock) const
{
   std::map<std::string,WorksetNeeds>::const_iterator itr = ebToNeeds_.find(eBlock);

   TEUCHOS_TEST_FOR_EXCEPTION(itr==ebToNeeds_.end(),std::logic_error,
                      "WorksetContainer::lookupNeeds no WorksetNeeds object is associated "
                      "with the element block \""+eBlock+"\".");

   return itr->second;
}

Teuchos::RCP<std::vector<Workset> >
WorksetContainer::getWorksets(const WorksetDescriptor & wd)
{
  PANZER_FUNC_TIME_MONITOR_DIFF("panzer::WorksetContainer::getWorksets()",pwkst_con_get_worksets);

   Teuchos::RCP<std::vector<Workset> > worksetVector;
   WorksetMap::iterator itr = worksets_.find(wd);
   if(itr==worksets_.end()) {
      // couldn't find workset, build it!
      WorksetNeeds needs;
      if(hasNeeds())
        needs = lookupNeeds(wd.getElementBlock());

      worksetVector = wkstFactory_->getWorksets(wd,needs);

      // apply orientations to the just constructed worksets
      if(worksetVector!=Teuchos::null && wd.applyOrientations()) {
        applyOrientations(wd,*worksetVector);
      }

      if(worksetVector!=Teuchos::null)
        setIdentifiers(wd,*worksetVector);

      // store vector for reuse in the future
      worksets_[wd] = worksetVector;
   }
   else
      worksetVector = itr->second;

   return worksetVector;
}

//! Access, and construction of side worksets
Teuchos::RCP<std::map<unsigned,Workset> >
WorksetContainer::getSideWorksets(const WorksetDescriptor & desc)
{
  PANZER_FUNC_TIME_MONITOR_DIFF("panzer::WorksetContainer::getSideWorksets()",pwkst_con_get_side_worksets);

   Teuchos::RCP<std::map<unsigned,Workset> > worksetMap;

   // this is the key for the workset map
   SideMap::iterator itr = sideWorksets_.find(desc);

   if(itr==sideWorksets_.end()) {
      // couldn't find workset, build it!
      if (desc.connectsElementBlocks()) {
        worksetMap = wkstFactory_->getSideWorksets(desc, lookupNeeds(desc.getElementBlock(0)),
                                                         lookupNeeds(desc.getElementBlock(1)));
      }
      else {
        worksetMap = wkstFactory_->getSideWorksets(desc,lookupNeeds(desc.getElementBlock(0)));
      }

      // apply orientations to the worksets for this side
      if(worksetMap!=Teuchos::null)
        applyOrientations(desc,*worksetMap);

      if(worksetMap!=Teuchos::null)
        setIdentifiers(desc,*worksetMap);

      // store map for reuse in the future
      sideWorksets_[desc] = worksetMap;
   }
   else {
      worksetMap = itr->second;
   }

   return worksetMap;
}


void WorksetContainer::
setGlobalIndexer(const Teuchos::RCP<const panzer::GlobalIndexer> & ugi)
{
  // apply the orientations for stored worksets
  applyOrientations(ugi);
}

void WorksetContainer::
addBasis(const std::string & type,int order,const std::string & rep_field)
{
  using Teuchos::RCP;
  using Teuchos::rcp;

  for(auto itr=ebToNeeds_.begin();itr!=ebToNeeds_.end();++itr) {
    WorksetNeeds & needs = itr->second;
    RCP<PureBasis> basis = rcp(new PureBasis(type,order,needs.cellData));

    // add in the new basis
    needs.bases.push_back(basis);
    needs.rep_field_name.push_back(rep_field);
  }

  // clear all arrays, lazy evaluation means it will be rebuilt
  clear();
}

void WorksetContainer::
applyOrientations(const Teuchos::RCP<const panzer::GlobalIndexer> & ugi)
{
  PANZER_FUNC_TIME_MONITOR_DIFF("panzer::WorksetContainer::applyOrientations(ugi)",pwkst_con_apply_orts);

  // this gurantees orientations won't accidently be applied twice.
  TEUCHOS_ASSERT(globalIndexer_==Teuchos::null);

  globalIndexer_ = ugi;

  // this should be created once and stored in an appropriate place
  TEUCHOS_TEST_FOR_EXCEPTION(globalIndexer_ == Teuchos::null, std::logic_error,
                             "global indexer is not set yet");
  // Local orientations, indexed by local cell id, for worksets with only owned
  // cells. Partitioned worksets get theirs from getOrientationsInterface().
  orientations_ = buildIntrepidOrientation(globalIndexer_);
  orientations_interface_ = OrientationsInterface::fromOrientations(orientations_);

  // loop over volume worksets, apply orientations to each
  for(WorksetMap::iterator itr=worksets_.begin();
      itr!=worksets_.end();++itr) {
    applyOrientations(itr->first,*itr->second);
  }

  // loop over side worksets, apply orientations to each
  for(SideMap::iterator itr=sideWorksets_.begin();
      itr!=sideWorksets_.end();itr++) {

    applyOrientations(itr->first,*itr->second);
  }
}

void WorksetContainer::
setIdentifiers(const WorksetDescriptor & wd,std::vector<Workset> & worksets)
{
  std::size_t hash = std::hash<WorksetDescriptor>()(wd); // this is really ugly, is this really a C++ standard?
  for(std::size_t i=0;i<worksets.size();i++)
    worksets[i].setIdentifier(hash+i);
}

void WorksetContainer::
setIdentifiers(const WorksetDescriptor & wd,std::map<unsigned,Workset> & workset_map)
{
  std::size_t hash = std::hash<WorksetDescriptor>()(wd); // this is really ugly, is this really a C++ standard?
  std::size_t offset = 0;
  for(auto itr : workset_map) {
    // itr.second.setIdentifier(hash+offset);
    workset_map[itr.first].setIdentifier(hash+offset);

    offset++;
  }
}

Teuchos::RCP<const OrientationsInterface> WorksetContainer::
getOrientationsInterface(const WorksetDescriptor & wd) const
{
  const auto factory_interface = wkstFactory_->getOrientationsInterface();

  if(not wd.requiresPartitioning())
    return (orientations_interface_ != Teuchos::null) ? orientations_interface_ : factory_interface;

  if(factory_interface != Teuchos::null)
    return factory_interface;

  if(globalIndexer_ == Teuchos::null)
    return Teuchos::null;

  if(partitioned_orientations_interface_ == Teuchos::null)
    partitioned_orientations_interface_ = Teuchos::rcp(new OrientationsInterface(globalIndexer_));

  return partitioned_orientations_interface_;
}

void WorksetContainer::
applyOrientations(const WorksetDescriptor & wd, std::vector<Workset> & worksets) const
{
  using Teuchos::RCP;

  const std::string & eBlock = wd.getElementBlock();

  PANZER_FUNC_TIME_MONITOR_DIFF("panzer::WorksetContainer::applyOrientations(eBlock,worksets)",pwkst_con_apply_orts_eb_w);

  /////////////////////////////////
  // this is for volume worksets //
  /////////////////////////////////

  const auto orientation_interface = getOrientationsInterface(wd);

  // short circuit if no orientation source exists
  if(orientation_interface == Teuchos::null) {
    Teuchos::FancyOStream fout(Teuchos::rcpFromRef(std::cout));
    fout.setOutputToRootOnly(0);

    fout << "Panzer Warning: No global indexer assigned to a workset container or factory. "
         << "Orientation of the basis for edge basis functions cannot be applied, "
         << "if those basis functions are used, there will be problems!" << std::endl;
    return;
  }

  const auto orientations = orientation_interface->getOrientations();
  TEUCHOS_TEST_FOR_EXCEPTION(orientations == Teuchos::null, std::logic_error,
                             "intrepid2 orientation is not constructed");

  // loop over each basis requiring orientations, then apply them
  //////////////////////////////////////////////////////////////////////////////////
  
  // Note: It may be faster to loop over the basis pairs on the inside (not really sure)

  WorksetNeeds needs;
  if(hasNeeds())
    needs = lookupNeeds(eBlock);

  if(needs.bases.size()>0) {
    // sanity check that we aren't missing something (the old and new "needs" should not be used together)
    TEUCHOS_ASSERT(needs.getBases().size()==0);

    for(std::size_t w=0;w<needs.bases.size();w++) {
      const PureBasis & basis = *needs.bases[w];
  
      // no need for this if orientations are not required!
      if(!basis.requiresOrientations())
        continue;
  
      // build accessors for orientation fields
      std::vector<Intrepid2::Orientation> ortsPerBlock;
  
      // loop over worksets compute and apply orientations
      for(std::size_t i=0;i<worksets.size();i++) {
        // break out of the workset loop
        if(worksets[i].num_cells<=0) continue;
  
        for(std::size_t j=0;j<worksets[i].numDetails();j++) {
          WorksetDetails & details = worksets[i](j);
          details.setOrientationsInterface(orientation_interface);

          // Lazy values pick up orientations from the interface when they are built
          if(panzer::useLazyWorksetEvaluation())
            continue;

          const int num_orientation_cells = numOrientationCells(details);
          ortsPerBlock.clear();
          for (int k=0;k<num_orientation_cells;++k) {
            ortsPerBlock.push_back((*orientations)[details.cell_local_ids[k]]);
          }

          const panzer::BasisDescriptor bd(basis.order(), basis.type());
          const bool is_side = details.getSubcellDimension() == needs.cellData.baseCellDimension() - 1;
          for(const auto & ir : needs.int_rules) {
            const panzer::IntegrationDescriptor id =
              panzer::impl::legacyIntegrationRuleToWorksetDescriptor(*ir,
                                                                     is_side,
                                                                     details.getSubcellIndex());
            auto & bv = details.getBasisValues(bd,id,false);
            if(not bv.orientationsApplied())
              bv.applyOrientations(ortsPerBlock,num_orientation_cells);
          }
        }
      }
    } // end for w
  }
  else if(needs.getBases().size()>0) {
    // sanity check that we aren't missing something (the old and new "needs" should not be used together)
    TEUCHOS_ASSERT(needs.bases.size()==0);

    // This is for forwards compatibility, the needs now use "getBasis" calls as opposed
    // to direct accessors.
    for(const auto & bd : needs.getBases()) {
  
      // build accessors for orientation fields
      std::vector<Intrepid2::Orientation> ortsPerBlock;
  
      // loop over worksets compute and apply orientations
      for(std::size_t i=0;i<worksets.size();i++) {
        // break out of the workset loop
        if(worksets[i].num_cells<=0) continue;
  
        for(std::size_t j=0;j<worksets[i].numDetails();j++) {
          WorksetDetails & details = worksets[i](j);
          details.setOrientationsInterface(orientation_interface);

          // Lazy values pick up orientations from the interface when they are built
          if(panzer::useLazyWorksetEvaluation())
            continue;

          const int num_orientation_cells = numOrientationCells(details);
          ortsPerBlock.clear();
          for (int k=0;k<num_orientation_cells;++k) {
            ortsPerBlock.push_back((*orientations)[details.cell_local_ids[k]]);
          }

          for(const auto & id : needs.getIntegrators()) {
            // apply orientations for this basis
            auto & bv = details.getBasisValues(bd,id,false);
            if(not bv.orientationsApplied())
              bv.applyOrientations(ortsPerBlock,num_orientation_cells);
          }
        }
      }
    } // end for w
  }
}
  
  
void WorksetContainer::
applyOrientations(const WorksetDescriptor & desc,std::map<unsigned,Workset> & worksets) const
{
  using Teuchos::RCP;
  
  PANZER_FUNC_TIME_MONITOR_DIFF("panzer::WorksetContainer::applyOrientations(wd,worksets)",pwkst_con_apply_orts_wd_wksts);

  /////////////////////////////////
  // this is for side worksets //
  /////////////////////////////////
  
  const auto orientation_interface = getOrientationsInterface(desc);

  // short circuit if no orientation source exists
  if(orientation_interface == Teuchos::null) {
    Teuchos::FancyOStream fout(Teuchos::rcpFromRef(std::cout));
    fout.setOutputToRootOnly(0);

    fout << "Panzer Warning: No global indexer assigned to a workset container or factory. "
         << "Orientation of the basis for edge basis functions cannot be applied, "
         << "if those basis functions are used, there will be problems!";
    return;
  }

  const auto orientations = orientation_interface->getOrientations();
  TEUCHOS_TEST_FOR_EXCEPTION(orientations == Teuchos::null, std::logic_error,
                             "intrepid2 orientation is not constructed");
  
  // loop over each basis requiring orientations, then apply them
  //////////////////////////////////////////////////////////////////////////////////
  
  // Note: It may be faster to loop over the basis pairs on the inside (not really sure)
  WorksetNeeds needs;
  if(hasNeeds())
    needs = lookupNeeds(desc.getElementBlock());

  if(needs.bases.size()>0) {
    // sanity check that we aren't missing something (the old and new "needs" should not be used together)
    TEUCHOS_ASSERT(needs.getBases().size()==0);
    for(std::size_t i=0;i<needs.bases.size();i++) {
      const PureBasis & basis = *needs.bases[i];
      
      // no need for this if orientations are not required!
      if(!basis.requiresOrientations()) continue;
      
      // build accessors for orientation fields
      std::vector<Intrepid2::Orientation> ortsPerBlock;  
      
      // loop over worksets compute and apply orientations
      for(std::map<unsigned,Workset>::iterator itr=worksets.begin(); 
          itr!=worksets.end();++itr) { 
        
        // break out of the workset loop
        if(itr->second.num_cells<=0) continue;
        
        for(std::size_t j=0;j<itr->second.numDetails();j++) {
          WorksetDetails & details = itr->second(j);
          details.setOrientationsInterface(orientation_interface);

          // Lazy values pick up orientations from the interface when they are built
          if(panzer::useLazyWorksetEvaluation())
            continue;

          const int num_orientation_cells = numOrientationCells(details);
          ortsPerBlock.clear();
          for (int k=0;k<num_orientation_cells;++k) {
            ortsPerBlock.push_back((*orientations)[details.cell_local_ids[k]]);
          }

          const panzer::BasisDescriptor bd(basis.order(), basis.type());
          const bool is_side = details.getSubcellDimension() == needs.cellData.baseCellDimension() - 1;
          for(const auto & ir : needs.int_rules) {
            const panzer::IntegrationDescriptor id =
              panzer::impl::legacyIntegrationRuleToWorksetDescriptor(*ir,
                                                                     is_side,
                                                                     details.getSubcellIndex());
            auto & bv = details.getBasisValues(bd,id,false);
            if(not bv.orientationsApplied())
              bv.applyOrientations(ortsPerBlock,num_orientation_cells);
          }
        }
      }
    } // end for i
  }
  else if(needs.getBases().size()>0) {
    // sanity check that we aren't missing something (the old and new "needs" should not be used together)
    TEUCHOS_ASSERT(needs.bases.size()==0);

    // This is for forwards compatibility, the needs now use "getBasis" calls as opposed
    // to direct accessors.
    for(const auto & bd : needs.getBases()) {
  
      // build accessors for orientation fields
      std::vector<Intrepid2::Orientation> ortsPerBlock;
  
      // loop over worksets compute and apply orientations
      for(std::map<unsigned,Workset>::iterator itr=worksets.begin(); 
          itr!=worksets.end();++itr) { 
        
        // break out of the workset loop
        if(itr->second.num_cells<=0) continue;
        
        for(std::size_t j=0;j<itr->second.numDetails();j++) {
          WorksetDetails & details = itr->second(j);
          details.setOrientationsInterface(orientation_interface);

          // Lazy values pick up orientations from the interface when they are built
          if(panzer::useLazyWorksetEvaluation())
            continue;

          const int num_orientation_cells = numOrientationCells(details);
          ortsPerBlock.clear();
          for (int k=0;k<num_orientation_cells;++k) {
            ortsPerBlock.push_back((*orientations)[details.cell_local_ids[k]]);
          }

          for(const auto & id : needs.getIntegrators()) {
            // apply orientations for this basis
            auto & bv = details.getBasisValues(bd,id,false);
            if(not bv.orientationsApplied())
              bv.applyOrientations(ortsPerBlock,num_orientation_cells);
          }
        }
      }
    } // end for w
  }
}

void getVolumeWorksetsFromContainer(WorksetContainer & wc,
                                    const std::vector<std::string> & elementBlockNames,
                                    std::map<std::string,Teuchos::RCP<std::vector<Workset> > > & volumeWksts)
{
   for(std::size_t i=0;i<elementBlockNames.size();i++) {
      WorksetDescriptor wd = blockDescriptor(elementBlockNames[i]);
      volumeWksts[elementBlockNames[i]] = wc.getWorksets(wd);
   }
}

void getSideWorksetsFromContainer(WorksetContainer & wc,
                                  const std::vector<BC> & bcs,
                                  std::map<BC,Teuchos::RCP<std::map<unsigned,Workset> >,LessBC> & sideWksts)
{
   for(std::size_t i=0;i<bcs.size();i++) {
      WorksetDescriptor wd(bcs[i].elementBlockID(),bcs[i].sidesetID());
      Teuchos::RCP<std::map<unsigned,Workset> > wksts = wc.getSideWorksets(wd);
      if(wksts!=Teuchos::null)
         sideWksts[bcs[i]] = wksts;
   }
}

}
