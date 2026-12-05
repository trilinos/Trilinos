// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "Panzer_Workset.hpp"

#include "Phalanx_DataLayout.hpp"
#include "Phalanx_DataLayout_MDALayout.hpp"

#include "Panzer_CommonArrayFactories.hpp"
#include "Panzer_Workset_Builder.hpp"
#include "Panzer_WorksetNeeds.hpp"
#include "Panzer_Dimension.hpp"
#include "Panzer_LocalMeshInfo.hpp"
#include "Panzer_PointGenerator.hpp"
#include "Panzer_PointValues2.hpp"
#include "Panzer_HashUtils.hpp"
#include "Panzer_ConvertNormalToRotationMatrix.hpp"

#include "Panzer_SubcellConnectivity.hpp"
#include "Panzer_OrientationsInterface.hpp"

#include "Shards_CellTopology.hpp"

namespace panzer {

namespace {

// Salt used to keep lazily constructed values separate from precomputed
// values registered under the descriptor key.
constexpr int lazy_workset_key_salt = 123;

void buildLocalOrientations(const int num_cells,
                            const Kokkos::View<const panzer::LocalOrdinal*,PHX::Device> & local_cell_ids,
                            const Teuchos::RCP<const OrientationsInterface> & orientations_interface,
                            std::vector<Intrepid2::Orientation> & workset_orientations)
{
  // from a list of cells in the workset, extract the subset of orientations that correspond

  const auto & local_orientations = *orientations_interface->getOrientations();
  workset_orientations.resize(num_cells);

  // We can only apply orientations to owned and ghost cells - virtual cells are ignored (no orientations available)
  auto local_cell_ids_host = Kokkos::create_mirror_view(local_cell_ids);
  Kokkos::deep_copy(local_cell_ids_host, local_cell_ids);
  for(int i=0; i<num_cells; ++i)
    workset_orientations[i] = local_orientations[local_cell_ids_host[i]];
}

void
applyBV2Orientations(const int num_cells,
                     BasisValues2<double> & basis_values,
                     const Kokkos::View<const panzer::LocalOrdinal*,PHX::Device> & local_cell_ids,
                     const Teuchos::RCP<const OrientationsInterface> & orientations_interface)
{
  // This call exists because there is a middle man we have to go through.
  // orientations_interface is a 'local' object, not a workset object so we need to map local cells to workset cells

  // If the object doesn't exist, feel free to skip applying orientations, they aren't needed in some cases (e.g. DG/FV)
  if(orientations_interface.is_null())
    return;

  // Ignore this operation if it has already been applied
  if(basis_values.orientationsApplied())
    return;

  // pull out the subset of orientations required for this workset
  std::vector<Intrepid2::Orientation> workset_orientations(num_cells);
  buildLocalOrientations(num_cells,local_cell_ids,orientations_interface, workset_orientations);

  basis_values.applyOrientations(workset_orientations,num_cells);
}

}

WorksetDetails::
WorksetDetails()
  : num_cells(0)
  , subcell_dim(-1)
  , subcell_index(-1)
  , setup_(false)
  , num_owned_cells_(0)
  , num_ghost_cells_(0)
  , num_virtual_cells_(0)
  , num_dimensions_(-1)
{ }

void
WorksetDetails::
setup(const panzer::LocalMeshPartition & partition,
      const WorksetOptions & options)
{

  num_cells = partition.local_cells.extent(0);
  num_owned_cells_ = partition.num_owned_cells;
  num_ghost_cells_ = partition.num_ghstd_cells;
  num_virtual_cells_ = partition.num_virtual_cells;
  options_ = options;

  TEUCHOS_ASSERT(num_cells == num_owned_cells_ + num_ghost_cells_ + num_virtual_cells_);

  TEUCHOS_ASSERT(partition.cell_topology != Teuchos::null);
  cell_topology_ = partition.cell_topology;

  num_dimensions_ = cell_topology_->getDimension();
  subcell_dim = partition.subcell_dimension;
  subcell_index = partition.subcell_index;
  block_id = partition.element_block_name;
  sideset_ = partition.sideset_name;


  // Allocate and fill the local cell indexes for this workset
  {
    Kokkos::View<LocalOrdinal*, PHX::Device> cell_ids = Kokkos::View<LocalOrdinal*, PHX::Device>("cell_ids",num_cells);
    Kokkos::deep_copy(cell_ids, partition.local_cells);
    cell_local_ids_k = cell_ids;

    // DEPRECATED - only retain for backward compatability
    auto local_cells_h = Kokkos::create_mirror_view(partition.local_cells);
    Kokkos::deep_copy(local_cells_h, partition.local_cells);
    cell_local_ids.resize(num_cells,-1);
    for(int cell=0;cell<num_cells;++cell){
      const int local_cell = local_cells_h(cell);
      cell_local_ids[cell] = local_cell;
    }
  }

  // Allocate and fill the cell nodes
  {
    // Double check this
    TEUCHOS_ASSERT(partition.cell_nodes.rank == 3);

    // Grab the size of the cell node array
    const int num_partition_cells = partition.cell_nodes.extent(0);
    const int num_nodes_per_cell = partition.cell_nodes.extent(1);
    const int num_dims_per_node = partition.cell_nodes.extent(2);

    // Make sure there isn't some strange problem going on
    TEUCHOS_ASSERT(num_partition_cells == num_cells);
    TEUCHOS_ASSERT(num_nodes_per_cell > 0);
    TEUCHOS_ASSERT(num_dims_per_node > 0);

    // Allocate the worksets copy of the cell nodes
    MDFieldArrayFactory af("",true);
    cell_node_coordinates = af.buildStaticArray<double, Cell, NODE, Dim>("cell nodes", num_partition_cells, num_nodes_per_cell, num_dims_per_node);

    // Copy nodes over
    const auto partition_nodes = partition.cell_nodes;
    auto cnc = cell_node_coordinates.get_view();
    Kokkos::parallel_for(num_cells, KOKKOS_LAMBDA (int i) {
      for(int j=0;j<num_nodes_per_cell;++j)
        for(int k=0;k<num_dims_per_node;++k)
          cnc(i,j,k) = partition_nodes(i,j,k);
      });
    Kokkos::fence();
  }

  // Add the subcell connectivity
  if(partition.has_connectivity){
    auto face_connectivity = Teuchos::rcp(new FaceConnectivity);
    face_connectivity->setup(partition);
    face_connectivity_ = face_connectivity;
  }
  // We have enough information to construct Basis/Point/Integration Values on the fly
  setup_ = true;

}

void
WorksetDetails::
setup(const std::string & element_block,
      const Teuchos::RCP<const shards::CellTopology> & cell_topology,
      const CellCoordArray & cell_node_coordinates_in,
      const std::vector<size_t> & local_cell_ids_in,
      const int subcell_dimension,
      const int subcell_index_in,
      const WorksetOptions & options)
{
  TEUCHOS_ASSERT(cell_topology != Teuchos::null);

  cell_topology_ = cell_topology;
  options_ = options;

  block_id = element_block;
  sideset_ = "";
  subcell_dim = subcell_dimension;
  subcell_index = subcell_index_in;
  num_dimensions_ = cell_topology_->getDimension();

  num_cells = local_cell_ids_in.size();
  num_owned_cells_ = num_cells;
  num_ghost_cells_ = 0;
  num_virtual_cells_ = 0;

  cell_node_coordinates = cell_node_coordinates_in;
  cell_local_ids = local_cell_ids_in;

  Kokkos::View<LocalOrdinal*, PHX::Device> cell_ids("cell_ids", cell_local_ids.size());
  auto cell_ids_h = Kokkos::create_mirror_view(cell_ids);
  for(std::size_t cell=0; cell<cell_local_ids.size(); ++cell)
    cell_ids_h(cell) = cell_local_ids[cell];
  Kokkos::deep_copy(cell_ids, cell_ids_h);
  cell_local_ids_k = cell_ids;

  setup_ = true;
}

void
WorksetDetails::
setOrientationsInterface(const Teuchos::RCP<const OrientationsInterface> & orientations)
{
  options_.orientations_ = orientations;
}

bool
WorksetDetails::
hasSubcellConnectivity(const unsigned int subcell_dimension) const
{
  TEUCHOS_ASSERT(setup_);
  return (subcell_dimension == (numDimensions() - 1)) and (not face_connectivity_.is_null());
}


const SubcellConnectivity &
WorksetDetails::
getSubcellConnectivity(const unsigned int subcell_dimension) const
{
  TEUCHOS_ASSERT(setup_);
  TEUCHOS_TEST_FOR_EXCEPT_MSG(not hasSubcellConnectivity(subcell_dimension),
                              "Workset::getSubcellConnectivity : Requested subcell dimension "<<subcell_dimension<<" for a "<<num_dimensions_<<"D workset. This is not supported.");
  // Right now we have only one option
  return *face_connectivity_;
}

const panzer::SubcellConnectivity &
WorksetDetails::getFaceConnectivity() const
{
  TEUCHOS_ASSERT(face_connectivity_ != Teuchos::null);
  return *face_connectivity_;
}

void
WorksetDetails::
addIntegrationValues(const Teuchos::RCP<panzer::IntegrationValues2<double> > & values) const
{
  TEUCHOS_TEST_FOR_EXCEPTION(values == Teuchos::null,
                             std::logic_error,
                             "WorksetDetails::addIntegrationValues : integration values cannot be null.");

  const auto integration_rule = values->getIntegrationRule();
  TEUCHOS_TEST_FOR_EXCEPTION(integration_rule == Teuchos::null,
                             std::logic_error,
                             "WorksetDetails::addIntegrationValues : integration values must have an integration rule.");

  integration_values_map_[integration_rule->getKey()] = values;
  _integration_rule_map[integration_rule->getKey()] = integration_rule;
}

void
WorksetDetails::
addBasisValues(const panzer::IntegrationDescriptor & integration_description,
               const Teuchos::RCP<panzer::BasisValues2<double> > & values) const
{
  TEUCHOS_TEST_FOR_EXCEPTION(values == Teuchos::null,
                             std::logic_error,
                             "WorksetDetails::addBasisValues : basis values cannot be null.");
  TEUCHOS_TEST_FOR_EXCEPTION(values->getBasisIRLayout() == Teuchos::null,
                             std::logic_error,
                             "WorksetDetails::addBasisValues : basis values must have a basis layout.");
  TEUCHOS_TEST_FOR_EXCEPTION(values->getBasisIRLayout()->getBasis() == Teuchos::null,
                             std::logic_error,
                             "WorksetDetails::addBasisValues : basis values must have a pure basis.");

  const panzer::BasisDescriptor basis_description = values->getBasisDescriptor();

  basis_integration_values_map_[basis_description.getKey()][integration_description.getKey()] = values;
  _pure_basis_map[basis_description.getKey()] = values->getBasisIRLayout()->getBasis();
}

std::size_t
WorksetDetails::
numIntegrationValues() const
{
  return integration_values_map_.size();
}

std::size_t
WorksetDetails::
numBasisValues() const
{
  std::size_t count = 0;
  for(const auto & basis_entry : basis_integration_values_map_)
    count += basis_entry.second.size();

  return count;
}

const panzer::IntegrationValues2<double> &
WorksetDetails::
getIntegrationValues(const panzer::IntegrationDescriptor & description,
                     const bool lazy_version) const
{
  // Lazy values are stored separately from precomputed values, which use the
  // descriptor key directly.
  size_t key = description.getKey();
  if(lazy_version)
    panzer::hash_combine<int>(key, lazy_workset_key_salt);

  // Check if exists
  const auto itr = integration_values_map_.find(key);
  if(itr != integration_values_map_.end())
    return *(itr->second);

  if(not setup_ and lazy_version){
    // Manually constructed worksets cannot build lazy values, so fall back to
    // any precomputed value registered under the descriptor key.
    const auto precomputed_itr = integration_values_map_.find(description.getKey());
    if(precomputed_itr != integration_values_map_.end())
      return *(precomputed_itr->second);
  }

  TEUCHOS_TEST_FOR_EXCEPTION(not setup_,
                             std::logic_error,
                             "WorksetDetails::getIntegrationValues : Could not find an integration rule for integration order '"
                             << description.getOrder() << "'.");

  // Since it doesn't exist, we need to create it
  const unsigned int subcell_dimension = numDimensions()-1;
  int num_faces = -1;
  if(hasSubcellConnectivity(subcell_dimension))
    num_faces = getSubcellConnectivity(subcell_dimension).numSubcells();

  // For now, we need to make sure the descriptor lines up with the workset
  if(options_.side_assembly_){
    TEUCHOS_TEST_FOR_EXCEPT_MSG(description.getSide() != getSubcellIndex(),
                                "Workset::getIntegrationValues : Attempted to build integration values for side '"<<description.getSide()<<"', but workset is constructed for side '"<<getSubcellIndex()<<"'");
  }
  auto ir = Teuchos::rcp(new IntegrationRule(description, cell_topology_, numCells(), num_faces));

  // Create the integration values object
  Teuchos::RCP<IntegrationValues2<double>> iv;
  if(lazy_version){
    iv = Teuchos::rcp(new IntegrationValues2<double>());

    iv->setup(ir,getCellNodes(),numCells());

    // Surface integration schemes need to properly "permute" their entries to line up the surface points between cells
    if(description.getType() == panzer::IntegrationDescriptor::SURFACE)
      iv->setupPermutations(face_connectivity_, numVirtualCells());

  } else {

    iv = Teuchos::rcp(new IntegrationValues2<double>("",true));
    iv->setupArrays(ir);
    iv->evaluateValues(getCellNodes(), numCells(), face_connectivity_, numVirtualCells());

    // This is an advanced feature that requires changes to the workset construction
    // Basically there needs to be a way to grab the side assembly for both "details" belonging to the same workset, which requires a refactor
    // Alternatively, we can do this using a face connectivity object, but the refactor is more important atm.
    TEUCHOS_ASSERT(not (options_.side_assembly_ and options_.align_side_points_));

  }

  integration_values_map_[key] = iv;

  return *iv;

}

const panzer::BasisValues2<double> &
WorksetDetails::
getBasisValues(const panzer::BasisDescriptor & description,
               const bool lazy_version) const
{
  // Check if one exists (can be of any integration order)
  const auto itr = basis_integration_values_map_.find(description.getKey());
  if(itr != basis_integration_values_map_.end()){
    for(const auto & pr : itr->second)
      return *pr.second;
  }

  TEUCHOS_TEST_FOR_EXCEPTION(not setup_,
                             std::logic_error,
                             "WorksetDetails::getBasisValues : Could not find a basis for basis '"
                             << description.getType() << ":" << description.getOrder() << "'.");

  // TODO: We currently overlap BasisIntegrationValues and BasisValues
  // To counter this we create a fake integration rule at this point to ensure the basis values exist

  IntegrationDescriptor id(2*description.getOrder(), IntegrationDescriptor::VOLUME);

  // We have to have the right integrator if this is a side workset
  if(options_.side_assembly_){
    TEUCHOS_ASSERT(getSubcellIndex() >= 0);
    id = IntegrationDescriptor(2*description.getOrder(), IntegrationDescriptor::SIDE, getSubcellIndex());
  }

  // Now just use the other call
  return getBasisValues(description, id, lazy_version);

}


panzer::BasisValues2<double> &
WorksetDetails::
getBasisValues(const panzer::BasisDescriptor & basis_description,
               const panzer::IntegrationDescriptor & integration_description,
               const bool lazy_version) const
{
  // Lazy values are stored separately from precomputed values, which use the
  // descriptor key directly.
  size_t basis_key = basis_description.getKey();
  if(lazy_version)
    panzer::hash_combine<int>(basis_key, lazy_workset_key_salt);

  // Keep the integration-rule dimension of the lazy key in the same key space
  // as the lazy basis key.
  size_t integration_key = integration_description.getKey();
  if(lazy_version)
    panzer::hash_combine<int>(integration_key, lazy_workset_key_salt);

  // Check if exists
  const auto itr = basis_integration_values_map_.find(basis_key);
  if(itr != basis_integration_values_map_.end()){
    const auto & submap = itr->second;
    const auto itr2 = submap.find(integration_key);
    if(itr2 != submap.end())
      return *(itr2->second);

  }

  if(not setup_ and lazy_version){
    // Manually constructed worksets cannot build lazy values, so fall back to
    // any precomputed value registered under the descriptor keys.
    const auto precomputed_basis_itr = basis_integration_values_map_.find(basis_description.getKey());
    if(precomputed_basis_itr != basis_integration_values_map_.end()){
      const auto & submap = precomputed_basis_itr->second;
      const auto precomputed_integration_itr = submap.find(integration_description.getKey());
      if(precomputed_integration_itr != submap.end())
        return *(precomputed_integration_itr->second);
    }
  }

  TEUCHOS_TEST_FOR_EXCEPTION(not setup_,
                             std::logic_error,
                             "WorksetDetails::getBasisValues : Could not find a basis for basis '"
                             << basis_description.getType() << ":" << basis_description.getOrder()
                             << "' and integration order '" << integration_description.getOrder() << "'.");

  // Get the integration values for this description
  const auto & iv = getIntegrationValues(integration_description,lazy_version);
  auto bir = Teuchos::rcp(new BasisIRLayout(basis_description.getType(), basis_description.getOrder(), *iv.getIntegrationRule()));

  Teuchos::RCP<BasisValues2<double>> biv;

  if(lazy_version){

    // Initialized for lazy evaluation

    biv = Teuchos::rcp(new BasisValues2<double>());

    if(integration_description.getType() == IntegrationDescriptor::VOLUME)
      biv->setupUniform(bir, iv.getUniformCubaturePointsRef(), iv.getJacobian(), iv.getJacobianDeterminant(), iv.getJacobianInverse());
    else
      biv->setup(bir, iv.getCubaturePointsRef(), iv.getJacobian(), iv.getJacobianDeterminant(), iv.getJacobianInverse());

    if(not options_.orientations_.is_null()){
      std::vector<Intrepid2::Orientation> workset_orientations;
      buildLocalOrientations(numOwnedCells()+numGhostCells(),getLocalCellIDs(),options_.orientations_, workset_orientations);
      biv->setOrientations(workset_orientations, numOwnedCells()+numGhostCells());
    }

    const bool is_cv = (integration_description.getType() == IntegrationDescriptor::CV_BOUNDARY) or
                       (integration_description.getType() == IntegrationDescriptor::CV_SIDE) or
                       (integration_description.getType() == IntegrationDescriptor::CV_VOLUME);
    if(not is_cv)
      biv->setWeightedMeasure(iv.getWeightedMeasure(CacheValues::Yes, ForceRecompute::No));
    biv->setCellNodeCoordinates(cell_node_coordinates);

  } else {

    // Standard, fully allocated version of BasisValues2

    biv = Teuchos::rcp(new BasisValues2<double>("", true, true));
    biv->setupArrays(bir);
    if((integration_description.getType() == IntegrationDescriptor::CV_BOUNDARY) or
       (integration_description.getType() == IntegrationDescriptor::CV_SIDE) or
       (integration_description.getType() == IntegrationDescriptor::CV_VOLUME)){

      biv->evaluateValuesCV(iv.getCubaturePointsRef(),
                            iv.getJacobian(),
                            iv.getJacobianDeterminant(),
                            iv.getJacobianInverse(),
                            getCellNodes(),
                            true,
                            numCells());
    } else {

      if(integration_description.getType() == IntegrationDescriptor::VOLUME){

        // TODO: Eventually we will use the other call, however, that will be part of the BasisValues2 refactor
        // The reason we don't do it now is that there are small differences (machine precision) that break EMPIRE testing
        biv->evaluateValues(iv.getUniformCubaturePointsRef(),
                            iv.getJacobian(),
                            iv.getJacobianDeterminant(),
                            iv.getJacobianInverse(),
                            iv.getWeightedMeasure(),
                            getCellNodes(),
                            true,
                            numCells());

      } else {

        biv->evaluateValues(iv.getCubaturePointsRef(),
                            iv.getJacobian(),
                            iv.getJacobianDeterminant(),
                            iv.getJacobianInverse(),
                            iv.getWeightedMeasure(),
                            getCellNodes(),
                            true,
                            numCells());
      }
    }

    applyBV2Orientations(numOwnedCells()+numGhostCells(),*biv,getLocalCellIDs(),options_.orientations_);

  }

  basis_integration_values_map_[basis_key][integration_key] = biv;

  return *biv;

}


panzer::PointValues2<double> &
WorksetDetails::
getPointValues(const panzer::PointDescriptor & description) const
{
  TEUCHOS_ASSERT(setup_);


  // Check if exists
  const auto itr = point_values_map_.find(description.getKey());
  if(itr != point_values_map_.end())
    return *(itr->second);

  TEUCHOS_TEST_FOR_EXCEPT_MSG(not description.hasGenerator(),
                              "Point Descriptor of type '"<<description.getType()<<"' does not have associated generator.");

  auto pr = Teuchos::rcp(new PointRule(description, cell_topology_, numCells()));

  auto pv = Teuchos::rcp(new PointValues2<double>("",true));

  pv->setupArrays(pr);

  // Point values are not necessarily set at the workset level, but can be set by evaluators
  if(description.hasGenerator())
    if(description.getGenerator().hasPoints(*cell_topology_))
      pv->evaluateValues(getCellNodes(), description.getGenerator().getPoints(*cell_topology_),false, numCells());

  point_values_map_[description.getKey()] = pv;

  return *pv;

}

const panzer::BasisValues2<double> &
WorksetDetails::
getBasisValues(const panzer::BasisDescriptor & basis_description,
               const panzer::PointDescriptor & point_description,
               const bool lazy_version) const
{
  TEUCHOS_ASSERT(setup_);

  // Lazy values are stored separately from precomputed values, which use the
  // descriptor key directly.
  size_t basis_key = basis_description.getKey();
  if(lazy_version)
    panzer::hash_combine<int>(basis_key, lazy_workset_key_salt);

  // Check if exists
  const auto itr = basis_point_values_map_.find(basis_key);
  if(itr != basis_point_values_map_.end()){
    const auto & submap = itr->second;
    const auto itr2 = submap.find(point_description.getKey());
    if(itr2 != submap.end())
      return *(itr2->second);

  }

  // Get the integration values for this description
  const auto & pv = getPointValues(point_description);

  auto bir = Teuchos::rcp(new BasisIRLayout(basis_description.getType(), basis_description.getOrder(), *pv.point_rule));

  Teuchos::RCP<BasisValues2<double>> bpv;

  if(lazy_version){

    // Initialized for lazy evaluation

    bpv = Teuchos::rcp(new BasisValues2<double>());

    bpv->setupUniform(bir, pv.coords_ref, pv.jac, pv.jac_det, pv.jac_inv);

    if(not options_.orientations_.is_null()){
      std::vector<Intrepid2::Orientation> workset_orientations;
      buildLocalOrientations(numOwnedCells()+numGhostCells(),getLocalCellIDs(),options_.orientations_, workset_orientations);
      bpv->setOrientations(workset_orientations, numOwnedCells()+numGhostCells());
    }

    bpv->setCellNodeCoordinates(cell_node_coordinates);

  } else {

    // Standard fully allocated version

    bpv = Teuchos::rcp(new BasisValues2<double>("", true, false));
    bpv->setupArrays(bir);
    bpv->evaluateValues(pv.coords_ref,
                        pv.jac,
                        pv.jac_det,
                        pv.jac_inv,
                        numCells());

    // TODO: We call this separately due to how BasisValues2 is structured - needs to be streamlined
    bpv->evaluateBasisCoordinates(getCellNodes(),numCells());

    applyBV2Orientations(numOwnedCells()+numGhostCells(),*bpv, getLocalCellIDs(), options_.orientations_);

  }

  basis_point_values_map_[basis_key][point_description.getKey()] = bpv;

  return *bpv;

}

const panzer::IntegrationRule &
WorksetDetails::
getIntegrationRule(const panzer::IntegrationDescriptor & description) const
{
  const auto itr = _integration_rule_map.find(description.getKey());
  if(itr == _integration_rule_map.end()){

    // Must run setup or cell topology wont be set properly
    TEUCHOS_ASSERT(setup_);

    // Since it doesn't exist, we need to create it
    const unsigned int subcell_dimension = numDimensions()-1;
    int num_faces = -1;
    if(hasSubcellConnectivity(subcell_dimension))
      num_faces = getSubcellConnectivity(subcell_dimension).numSubcells();

    // For now, we need to make sure the descriptor lines up with the workset
    if(options_.side_assembly_){
      TEUCHOS_TEST_FOR_EXCEPT_MSG(description.getSide() != getSubcellIndex(),
                                  "Workset::getIntegrationValues : Attempted to build integration values for side '"<<description.getSide()<<"', but workset is constructed for side '"<<getSubcellIndex()<<"'");
    }

    auto ir = Teuchos::rcp(new IntegrationRule(description, cell_topology_, numCells(), num_faces));

    _integration_rule_map[description.getKey()] = ir;

    return *ir;
  }
  return *(itr->second);
}

const panzer::PureBasis &
WorksetDetails::
getBasis(const panzer::BasisDescriptor & description) const
{
  const auto itr = _pure_basis_map.find(description.getKey());
  if(itr == _pure_basis_map.end()){

    // Must run setup or cell topology wont be set properly
    TEUCHOS_ASSERT(setup_);

    // Create and store the pure basis
    Teuchos::RCP<panzer::PureBasis> basis = Teuchos::rcp(new panzer::PureBasis(description, cell_topology_, numCells()));
    _pure_basis_map[description.getKey()] = basis;
    return *basis;
  }
  return *(itr->second);
}


void
WorksetDetails::
setNumberOfCells(const int o_cells,
                 const int g_cells,
                 const int v_cells)
{
  num_owned_cells_ = o_cells;
  num_ghost_cells_ = g_cells;
  num_virtual_cells_ = v_cells;
  num_cells = o_cells + g_cells + v_cells;
}

std::ostream&
operator<<(std::ostream& os,
           const panzer::Workset& w)
{
  using std::endl;

  os << "Workset" << endl;
  os << "  block_id=" << w.getElementBlock() << endl;
  os << "  num_cells:" << w.num_cells << endl;
  os << "  num_owned_cells:" << w.numOwnedCells() << endl;
  os << "  num_ghost_cells:" << w.numGhostCells() << endl;
  os << "  num_virtual_cells:" << w.numVirtualCells() << endl;
  os << "  cell_local_ids (size=" << w.getLocalCellIDs().size() << ")" << endl;
  os << "  subcell_dim = " << w.getSubcellDimension() << endl;
  os << "  subcell_index = " << w.getSubcellIndex() << endl;

  os << "  integration_values: " << endl;
  for(const auto & integration_entry : w.integration_values_map_) {
    const auto & integration_values = integration_entry.second;
    const auto integration_rule = integration_values->getIntegrationRule();
    const int integration_degree = integration_rule == Teuchos::null ? -1 : integration_rule->cubature_degree;

    os << "  IR Values (Degree=" << integration_degree << "):" << endl;

    os << "    ref_ip_coordinates:" << endl;
    os << integration_values->getCubaturePointsRef() << endl;

    os << "    ip_coordinates:" << endl;
    os << integration_values->getCubaturePoints() << endl;

    os << "    node_coordinates:" << endl;
    os << integration_values->getNodeCoordinates() << endl;

    os << "    jac:" << endl;
    os << integration_values->getJacobian() << endl;

    os << "    jac_inv:" << endl;
    os << integration_values->getJacobianInverse() << endl;

    os << "    jac_det:" << endl;
    os << integration_values->getJacobianDeterminant() << endl;

    os << "    weighted_measure:" << endl;
    os << integration_values->getWeightedMeasure() << endl;

    os << "    covarient:" << endl;
    os << integration_values->getCovarientMatrix() << endl;

    os << "    contravarient:" << endl;
    os << integration_values->getContravarientMatrix() << endl;

    os << "    norm_contravarient:" << endl;
    os << integration_values->getNormContravarientMatrix() << endl;

    if(integration_rule != Teuchos::null)
      os << "    int_rule->getName():" << integration_rule->getName() << endl;
  }


  os << "  basis_values: " << endl;
  for(const auto & basis_entry : w.basis_integration_values_map_) {
    for(const auto & integration_entry : basis_entry.second) {
      const auto & basis_values = integration_entry.second;
      const auto basis_layout = basis_values->getBasisIRLayout();
      const std::string basis_name = basis_layout == Teuchos::null ? std::string("<null>") : basis_layout->name();

      os << "  Basis Values (basis_name=" << basis_name << "):" << endl;

/*
    os << "    basis_ref:" << endl;
    os << (*bv)->basis_ref << endl;

    os << "    basis:" << endl;
    os << (*bv)->getBasisValuesForPhalanxEvaluatorRegistration() << endl;

    os << "    grad_basis_ref:" << endl;
    os << (*bv)->getGradBasisValuesRefForPhalanxEvaluatorRegistration() << endl;

    os << "    grad_basis:" << endl;
    os << (*bv)->getGradBasisValuesForPhalanxEvaluatorRegistration() << endl;

    os << "    curl_basis_ref:" << endl;
    os << (*bv)->getCurlVectorBasisValuesRefForPhalanxEvaluatorRegistration() << endl;

    os << "    curl_basis:" << endl;
    os << (*bv)->getCurlVectorBasisValuesForPhalanxEvaluatorRegistration() << endl;

    os << "    basis_coordinates_ref:" << endl;
    os << (*bv)->getBasisCoordinatesRefForPhalanxEvaluatorRegistration() << endl;

    os << "    basis_coordinates:" << endl;
    os << (*bv)->getBasisCoordinatesForPhalanxEvaluatorRegistration() << endl;
*/

      if(basis_layout != Teuchos::null)
        os << "    basis_layout->name():" << basis_layout->name() << endl;
    }
  }



  return os;
}

}
