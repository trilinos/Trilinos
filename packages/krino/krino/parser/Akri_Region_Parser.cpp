// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_Region_Parser.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>

#include <Akri_CDFEM_Options_Parser.hpp>
#include <Akri_CSG_Surface.hpp>
#include <Akri_FeatureCapture_Parser.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_IC_Alg.hpp>
#include <Akri_IO_Helpers.hpp>
#include <Akri_LevelSet.hpp>
#include <Akri_LevelSet_Parser.hpp>
#include <Akri_MeshInputOptions.hpp>
#include <Akri_PhaseInput.hpp>
#include <Akri_Phase_Parser.hpp>
#include <Akri_Phase_Support.hpp>
#include <Akri_RefinementSupport.hpp>
#include <Akri_Region.hpp>
#include <Akri_ResultsOutput_Parser.hpp>
#include <Akri_Surface_Manager.hpp>
#include <Akri_Parser.hpp>

#include <stk_util/environment/RuntimeDoomed.hpp>

#include <string>
#include <vector>

namespace krino {

static void parse_postprocessors(const Parser::Node & regionNode, PostProcessors & postprocessors)
{
  const Parser::Node ppNodes = regionNode.get_sequence_if_present("postprocessors");
  if ( ppNodes )
  {
    for ( auto && ppNode : ppNodes )
    {
      std::string fieldName;
      ppNode.get_if_present("field", fieldName);
      if (fieldName.empty())
      {
        stk::RuntimeDoomedAdHoc() << "Blank or missing field name in postprocessor.\n";
      }
      std::string analyticalExpr;
      ppNode.get_if_present("expression", analyticalExpr);
      if (analyticalExpr.empty())
      {
        stk::RuntimeDoomedAdHoc() << "Blank or missing expression in postprocessor.\n";
      }
      postprocessors.add_scalar_postprocesor(fieldName, analyticalExpr);
    }
  }
}

// When a generated mesh has an explicit domain and a faceted IC surface has the watertight
// check enabled without its own watertight bounding box, restrict the check to the meshed
// domain: non-watertight edges outside it cannot affect the computed distance field.
// Names of the level sets and bounding surfaces of a region, from its input, before they are parsed.
static std::vector<std::string> get_level_set_and_bounding_surface_names(const Parser::Node & region_node)
{
  std::vector<std::string> names;
  for (const auto surfacesKey : {"level_set_interfaces", "bounding_surfaces"})
  {
    const auto surfaceNodes = region_node.get_sequence_if_present(surfacesKey);
    if (!surfaceNodes)
      continue;
    for (auto && surfaceNode : surfaceNodes)
    {
      const auto name = parse_level_set_or_bounding_surface_name(surfaceNode);
      if (!name.empty())
        names.push_back(name);
    }
  }
  return names;
}

static void default_watertight_bounding_boxes_from_explicit_domain(const std::string & fem_model_name, stk::mesh::MetaData & meta)
{
  const MeshInputOptions * options = MeshInputOptions::get(fem_model_name);
  if (!options || options->get_generated_mesh_domain_type() != MeshInputOptions::GENERATED_MESH_FOR_SPECIFIED_DOMAIN)
    return;

  const std::vector<double> & domain = options->get_generated_mesh_domain();
  BoundingBox domainBox;
  if (domain.size() == 6)
    domainBox = BoundingBox(stk::math::Vector3d(domain[0],domain[1],domain[2]), stk::math::Vector3d(domain[3],domain[4],domain[5]));
  else if (domain.size() == 4)
    domainBox = BoundingBox(stk::math::Vector3d(domain[0],domain[1],0.), stk::math::Vector3d(domain[2],domain[3],0.));
  else
    return;

  const Surface_Manager & surfaceManager = Surface_Manager::get(meta);
  for (auto && ls : surfaceManager.get_levelsets())
    if (ls->has_IC_surfaces())
      default_watertight_bounding_box_from_domain(ls->get_IC_alg().get_initialization_surface().get_subsurfaces(), domainBox);
}

InitialMeshSmoothing Region_Parser::parse_initial_mesh_smoothing(const Parser::Node & regionNode)
{
  return parse_initial_mesh_smoothing(regionNode, FeatureCapture_Parser::parse(regionNode).featureAngleInDegrees);
}

InitialMeshSmoothing Region_Parser::parse_initial_mesh_smoothing(const Parser::Node & regionNode,
    const std::optional<double> & sharpFeatureAngleInDegrees)
{
  InitialMeshSmoothing smoothing;
  const Parser::Node smoothNode = regionNode.get_if_present("smooth_initial_mesh");
  if (!smoothNode) return smoothing;

  if (smoothNode.is_scalar() && !smoothNode.is_empty_scalar())
  {
    smoothing.smooth = smoothNode.as<bool>();
    return smoothing;
  }

  smoothing.smooth = true;
  const Parser::Node options = regionNode.get_options_if_present("smooth_initial_mesh");

  std::string boundaryNodes;
  if (options.get_if_present("boundary_nodes", boundaryNodes))
  {
    std::transform(boundaryNodes.begin(), boundaryNodes.end(), boundaryNodes.begin(), ::tolower);
    if (boundaryNodes == "fixed")
      smoothing.boundaryNodesSlide = false;
    else if (boundaryNodes == "slide_respecting_domain_junctions_and_sharp_features")
      smoothing.sharpFeatureAngleInDegrees = sharpFeatureAngleInDegrees;
    else if (boundaryNodes != "slide_respecting_domain_junctions")
      stk::RuntimeDoomedAdHoc() << "boundary_nodes for smooth_initial_mesh must be fixed, slide_respecting_domain_junctions "
                                   "or slide_respecting_domain_junctions_and_sharp_features, not "
                                << boundaryNodes << ". " << options.info() << "\n";
  }
  return smoothing;
}

namespace {

// DEPRECATED 2026-12-09: cdfem_options' refinement keywords (cdfem_interface_minimum_refinement_level,
// cdfem_interface_maximum_refinement_level, cdfem_nonconformal_adaptivity_levels,
// nonconformal_adaptivity_target_element_count, perform_initial_refinement_near_interfaces,
// post_adaptivity_uniform_refinement_levels), replaced by the region's; remove this and its uses with their reference
// entries.  A region refinement keyword's value, or else its deprecated spelling's in cdfem_options; an error if both
// are given.
template <typename T>
bool get_region_or_deprecated_cdfem_option_if_present(const Parser::Node & regionNode,
    const std::string & keyword,
    const std::string & deprecatedCdfemKeyword,
    T & value)
{
  const bool isGiven = regionNode.get_if_present(keyword, value);
  const Parser::Node cdfemNode = regionNode.get_map_if_present("cdfem_options");
  T deprecatedValue{};
  if (!cdfemNode || !cdfemNode.get_if_present(deprecatedCdfemKeyword, deprecatedValue)) return isGiven;
  if (isGiven)
    stk::RuntimeDoomedAdHoc() << "Give only the region's " << keyword << ", not also cdfem_options' "
                              << deprecatedCdfemKeyword << " (deprecated). " << cdfemNode.info() << "\n";
  else
    value = deprecatedValue;
  return true;
}

template <typename T>
bool get_refinement_option_if_present(const Parser::Node & regionNode, const std::string & keyword, T & value)
{
  return get_region_or_deprecated_cdfem_option_if_present(regionNode, keyword, keyword, value);
}

}

void Region_Parser::parse_refinement(const Parser::Node & regionNode, RefinementSupport & refinementSupport)
{
  int initialRefinementLevels{};
  if (regionNode.get_if_present("initial_uniform_refinement_levels", initialRefinementLevels))
    refinementSupport.set_initial_refinement_levels(initialRefinementLevels);

  std::vector<double> refinementIntervalData;
  if (regionNode.get_if_present("level_set_refinement_interval", refinementIntervalData))
  {
    if (refinementIntervalData.size() != 2)
    {
      stk::RuntimeDoomedAdHoc() << "level_set_refinement_interval must be a vector of length 2 (lo,hi).\n";
    }
    const std::array<double,2> refinementInterval{refinementIntervalData[0], refinementIntervalData[1]};
    if (!refinementSupport.is_valid_interval(refinementInterval))
    {
      stk::RuntimeDoomedAdHoc() << "level_set_refinement_interval must be a vector of length 2 (lo,hi) with lo <= hi.\n";
    }
    refinementSupport.set_refinement_interval(refinementInterval);
  }

  double interfaceRefinementCurvatureTol{};
  if (regionNode.get_if_present("interface_refinement_curvature_tolerance", interfaceRefinementCurvatureTol))
    refinementSupport.set_interface_refinement_curvature_tolerance(interfaceRefinementCurvatureTol);

  double interfaceRefinementCurvatureAngleTol{};
  if (regionNode.get_if_present("interface_refinement_curvature_angle_tolerance", interfaceRefinementCurvatureAngleTol))
    refinementSupport.set_interface_refinement_curvature_angle_tolerance(interfaceRefinementCurvatureAngleTol);

  double interfaceRefinementChordalErrorTol{}; // dimensional, units of length
  if (regionNode.get_if_present("interface_refinement_chordal_error_tolerance", interfaceRefinementChordalErrorTol))
    refinementSupport.set_interface_refinement_chordal_error_tolerance(interfaceRefinementChordalErrorTol);

  int interfaceMinimumRefinementLevel{};
  const bool isInterfaceMinimumGiven = get_region_or_deprecated_cdfem_option_if_present(regionNode,
      "interface_minimum_refinement_level", "cdfem_interface_minimum_refinement_level", interfaceMinimumRefinementLevel);
  int interfaceMaximumRefinementLevel{};
  const bool isInterfaceMaximumGiven = get_region_or_deprecated_cdfem_option_if_present(regionNode,
      "interface_maximum_refinement_level", "cdfem_interface_maximum_refinement_level", interfaceMaximumRefinementLevel);
  const bool isInterfaceRefinementGiven = isInterfaceMinimumGiven || isInterfaceMaximumGiven;
  if (isInterfaceRefinementGiven)
  {
    if (interfaceMaximumRefinementLevel > interfaceMinimumRefinementLevel)
      refinementSupport.setup_refinement_error_indicator();
    refinementSupport.activate_interface_refinement(interfaceMinimumRefinementLevel, interfaceMaximumRefinementLevel);
  }

  // After the interface levels, so that a larger maximum wins.  Without either, activated with 0 levels, which
  // registers the refinement's node marker field.
  int levelSetRefinementLevels{};
  const bool isLevelSetRefinementGiven = get_region_or_deprecated_cdfem_option_if_present(regionNode,
      "level_set_refinement_levels", "cdfem_nonconformal_adaptivity_levels", levelSetRefinementLevels);
  if (isLevelSetRefinementGiven || !isInterfaceRefinementGiven)
    refinementSupport.activate_nonconformal_adaptivity(levelSetRefinementLevels);

  uint64_t targetElementCount{};
  if (get_refinement_option_if_present(regionNode, "nonconformal_adaptivity_target_element_count", targetElementCount))
    refinementSupport.activate_nonconformal_adapt_target_count(targetElementCount);

  int postAdaptivityUniformRefinementLevels{};
  if (get_refinement_option_if_present(
          regionNode, "post_adaptivity_uniform_refinement_levels", postAdaptivityUniformRefinementLevels))
    refinementSupport.set_post_adapt_refinement_levels(postAdaptivityUniformRefinementLevels);

  bool doNearbyRefinementBeforeInterfaceRefinement{};
  if (get_refinement_option_if_present(
          regionNode, "perform_initial_refinement_near_interfaces", doNearbyRefinementBeforeInterfaceRefinement))
    refinementSupport.do_nearby_refinement_before_interface_refinement(doNearbyRefinementBeforeInterfaceRefinement);

  int refinementRebalanceInterval{};
  if (regionNode.get_if_present("refinement_rebalance_interval", refinementRebalanceInterval))
    refinementSupport.set_rebalance_interval(refinementRebalanceInterval);
}

void
Region_Parser::parse(const Parser::Node & simulation_node, Simulation & simulation)
{
  const Parser::Node region_nodes = simulation_node.get_sequence_if_present("regions");
  if ( !region_nodes ) return;

  for ( auto && region_node : region_nodes )
  {
    std::string region_name;
    region_node.get_if_present("name", region_name);
    if (region_name.empty())
    {
      stk::RuntimeDoomedAdHoc() << "Blank or missing region name.\n";
    }
    Region * region = new Region(simulation, region_name );

    bool use_32bit_ids = false;
    region_node.get_if_present("use_32bit_ids", use_32bit_ids);

    bool force_64bit_ids = !use_32bit_ids;
    region_node.get_if_present("force_64bit_ids", force_64bit_ids);

    if (use_32bit_ids && force_64bit_ids)
    {
      stk::RuntimeDoomedAdHoc() << "Can't specify options use_32bit_ids=true and force_64bit_ids=true together in region " << region_name << "\n";
    }

    std::string fem_model_name;
    region_node.get_if_present("finite_element_model", fem_model_name);
    if (fem_model_name.empty())
    {
      stk::RuntimeDoomedAdHoc() << "Blank or missing finite element model for region " << region_name << "\n";
    }
    region->associate_input_mesh(fem_model_name, use_32bit_ids, force_64bit_ids);

    const FeatureCaptureOptions featureCapture = FeatureCapture_Parser::parse(region_node);
    region->set_initial_mesh_smoothing(parse_initial_mesh_smoothing(region_node, featureCapture.featureAngleInDegrees));

    stk::mesh::MetaData & meta = region->mesh_meta_data();
    parse_refinement(region_node, RefinementSupport::get(meta));

    parse_postprocessors(region_node, region->get_postprocessors());

    const stk::diag::Timer & regionTimer = region->getRegionTimer();
    Phase_Support & phase_support = krino::Phase_Support::get(meta);
    if (const MeshInputOptions * options = MeshInputOptions::get(fem_model_name))
    {
      // Expand a copy, so a model used by several regions is expanded for each region's surfaces.
      auto phaseInput = options->get_phase_input();
      Phase_Parser::expand_generated_subdomains(phaseInput, get_level_set_and_bounding_surface_names(region_node));
      Surface_Manager::get(meta).set_surface_names(phaseInput.surfaceNames);
      phase_support.set_phase_input(phaseInput);
    }
    phase_support.determine_block_phases();

    const Block_Surface_Connectivity block_surf_info(meta);
    phase_support.set_input_block_surface_connectivity(block_surf_info);
    phase_support.setup_phases();

    LevelSet_Parser::parse(region_node, meta, regionTimer);
    default_watertight_bounding_boxes_from_explicit_domain(fem_model_name, meta);
    const FacetedBoundingSurfaceFeatures facetedFeatures =
        BoundingSurface_Parser::parse(region_node, meta, regionTimer, featureCapture);
    CDFEM_Options_Parser::parse(region_node, meta, featureCapture, facetedFeatures);
    ResultsOutput_Parser::parse(region_node, *region);
    ResultsSurfaceShellOutput_Parser::parse(region_node, *region);
  }
}

} // namespace krino
