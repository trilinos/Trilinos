// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CDFEM_Options_Parser.hpp>

#include <algorithm>
#include <cctype>
#include <optional>
#include <sstream>
#include <string>

#include <Akri_FeatureCapture_Parser.hpp>

#include <Akri_DiagWriter.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_Parser.hpp>
#include <Akri_Phase_Support.hpp>

#include <stk_util/environment/RuntimeDoomed.hpp>
#include <stk_util/environment/RuntimeWarning.hpp>

namespace krino {

namespace {

// Enumerated values are read without regard to case, as the input check reads them.
std::string lower_case_of(std::string value)
{
  std::transform(value.begin(), value.end(), value.begin(), [](const unsigned char c) { return std::tolower(c); });
  return value;
}

// unresolved_feature_handling, a setting of the multiple-crossing dials (and merging, for max_capture) given instead of
// them (CDFEM_Support::apply_unresolved_feature_handling; check_options has the rules).
void parse_unresolved_feature_handling(const Parser::Node & cdfemNode, CDFEM_Support & cdfemSupport)
{
  std::string value;
  if (!cdfemNode.get_if_present("unresolved_feature_handling", value)) return;
  value = lower_case_of(value);
  if (value == "max_quality")
    cdfemSupport.apply_unresolved_feature_handling(UnresolvedFeatureHandling::MAX_QUALITY);
  else if (value == "balanced")
    cdfemSupport.apply_unresolved_feature_handling(UnresolvedFeatureHandling::BALANCED);
  else if (value == "max_capture")
    cdfemSupport.apply_unresolved_feature_handling(UnresolvedFeatureHandling::MAX_CAPTURE);
  else
    stk::RuntimeDoomedAdHoc() << "Invalid unresolved_feature_handling (max_quality, balanced or max_capture): "
                              << cdfemNode.info() << "\n";
}

// The length in the value, if it is a number and nothing else.
std::optional<double> capture_length_of_value(const std::string & value)
{
  std::istringstream in(value);
  double length = 0.;
  if (!(in >> length)) return std::nullopt;
  in >> std::ws;
  if (!in.eof()) return std::nullopt;
  return length;
}

}

static void append_parsed_phase_cluster_conversions(const Parser::Node & clusterSeq, const unsigned numClusterElems, std::vector<std::tuple<std::string,std::string,unsigned>> & smallClusterFromPhaseToPhaseClusterSize)
{
  for (auto && clusterNode : clusterSeq)
  {
    const std::vector<std::string> clusterPhaseFromTo = clusterNode.as<std::vector<std::string>>();
    if (clusterPhaseFromTo.size() == 2)
      smallClusterFromPhaseToPhaseClusterSize.emplace_back(clusterPhaseFromTo[0], clusterPhaseFromTo[1], numClusterElems);
    else
      stk::RuntimeDoomedAdHoc() << "Expecting 2 string values for cluster phases [from_phase, to_phase].\n";
  }
}

std::vector<std::tuple<std::string,std::string,unsigned>>
parse_small_cluster_cleanup(const Parser::Node & cdfemNode)
{
  std::vector<std::tuple<std::string,std::string,unsigned>> smallClusterFromPhaseToPhaseClusterSize;
  const Parser::Node cleanupNode = cdfemNode.get_if_present("small_cluster_cleanup");

  if (cleanupNode)
  {
    if (cleanupNode.is_map())
    {
      const Parser::Node allButLargestClusterSeq = cleanupNode.get_sequence_if_present("convert_all_but_the_largest_cluster_of_phase_from_to");
      if (allButLargestClusterSeq)
      {
        const unsigned clusterSizeIndicatingAllButLargest = 0;
        append_parsed_phase_cluster_conversions(allButLargestClusterSeq, clusterSizeIndicatingAllButLargest, smallClusterFromPhaseToPhaseClusterSize);
      }

      unsigned globalNumClusterElems = 0;
      cleanupNode.get_if_present("element_count_for_small_clusters", globalNumClusterElems);

      const Parser::Node clusterSeq = cleanupNode.get_sequence_if_present("convert_small_clusters_of_phase_from_to");
      if (clusterSeq)
      {
        append_parsed_phase_cluster_conversions(clusterSeq, globalNumClusterElems, smallClusterFromPhaseToPhaseClusterSize);
      }
    }
    else if (cleanupNode.is_sequence())
    {
      for (auto && clusterNode : cleanupNode)
      {

        std::string fromPhase;
        if (!clusterNode.get_if_present("find_small_clusters_in_phase", fromPhase))
        {
          stk::RuntimeDoomedAdHoc() << "Blank or missing from phase name (find_small_clusters_in_phase).\n";
        }
        std::string toPhase;
        if (!clusterNode.get_if_present("convert_small_clusters_to_phase", toPhase))
        {
          stk::RuntimeDoomedAdHoc() << "Blank or missing to phase name (convert_small_clusters_to_phase).\n";
        }
        unsigned smallClusterSize = 0;
        if (!clusterNode.get_if_present("element_count_for_small_clusters", smallClusterSize))
        {
          stk::RuntimeDoomedAdHoc() << "Blank or missing cluster size (element_count_for_small_clusters).\n";
        }
        smallClusterFromPhaseToPhaseClusterSize.emplace_back(fromPhase, toPhase, smallClusterSize);
      }
    }
    else
    {
      stk::RuntimeDoomedAdHoc() << "Expecting small_cluster_cleanup to be specified as either map or sequence.\n";
    }
  }

  return smallClusterFromPhaseToPhaseClusterSize;
}

// The sharp features of the background mesh that snapping preserves (and the level set shape sensitivities use):
// with preserve_background_mesh_sharp_features_during_snapping, those at the region's sharp_feature_angle (an
// input error if it is off).  The deprecated sharp_feature_angle_when_snapping gives its own angle, with a warning,
// and cannot be combined with the option that replaces it.
static void parse_preservation_of_background_mesh_sharp_features(const Parser::Node & cdfem_node,
    const FeatureCaptureOptions & featureCapture,
    CDFEM_Support & cdfem_support)
{
  bool preserves = false;
  const bool isPreservationGiven =
      cdfem_node.get_if_present("preserve_background_mesh_sharp_features_during_snapping", preserves);
  // DEPRECATED 2026-11-23: sharp_feature_angle_when_snapping, replaced by
  // preserve_background_mesh_sharp_features_during_snapping; remove this block with its reference entry.
  double deprecatedAngleInDegrees = 0.;
  if (cdfem_node.get_if_present("sharp_feature_angle_when_snapping", deprecatedAngleInDegrees))
  {
    if (isPreservationGiven)
    {
      stk::RuntimeDoomedAdHoc() << "sharp_feature_angle_when_snapping (deprecated) cannot be combined with "
                                   "preserve_background_mesh_sharp_features_during_snapping. "
                                << cdfem_node.info() << "\n";
      return;
    }
    stk::RuntimeWarningAdHoc() << "sharp_feature_angle_when_snapping is deprecated: use "
                                  "preserve_background_mesh_sharp_features_during_snapping: on, with the region's "
                                  "sharp_feature_angle.\n";
    cdfem_support.set_snapping_sharp_feature_angle_in_degrees(deprecatedAngleInDegrees);
    return;
  }
  if (!preserves) return;
  if (!featureCapture.featureAngleInDegrees)
  {
    stk::RuntimeDoomedAdHoc() << "preserve_background_mesh_sharp_features_during_snapping needs a sharp_feature_angle, "
                                 "not off. "
                              << cdfem_node.info() << "\n";
    return;
  }
  cdfem_support.set_snapping_sharp_feature_angle_in_degrees(*featureCapture.featureAngleInDegrees);
}

void
CDFEM_Options_Parser::parse(const Parser::Node & region_node, stk::mesh::MetaData & meta)
{
  parse(region_node, meta, FeatureCapture_Parser::parse(region_node), FacetedBoundingSurfaceFeatures{});
}

void
CDFEM_Options_Parser::parse(const Parser::Node & region_node,
    stk::mesh::MetaData & meta,
    const FeatureCaptureOptions & featureCapture,
    const FacetedBoundingSurfaceFeatures & facetedFeatures)
{
  const Parser::Node cdfem_node = region_node.get_map_if_present("cdfem_options");
  if ( cdfem_node )
  {
    CDFEM_Support & cdfem_support = CDFEM_Support::get(meta);

    std::string cdfem_edge_degeneracy_handling_string;
    if (cdfem_node.get_if_present("cdfem_edge_degeneracy_handling", cdfem_edge_degeneracy_handling_string))
    {
      std::transform(cdfem_edge_degeneracy_handling_string.begin(), cdfem_edge_degeneracy_handling_string.end(), cdfem_edge_degeneracy_handling_string.begin(), ::toupper);
      static std::map<std::string, Edge_Degeneracy_Handling> valid_entries =
        { {"SNAP_TO_NODE", SNAP_TO_NODE}, {"SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS", SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE} };
      auto it = valid_entries.find(cdfem_edge_degeneracy_handling_string);
      if (it == valid_entries.end())
      {
        stk::RuntimeDoomedAdHoc() << "Invalid cdfem_edge_degeneracy_handling type: " << cdfem_node.info();
      }
      else
      {
        cdfem_support.set_cdfem_edge_degeneracy_handling( it->second );
        if (it->second == SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE)
          cdfem_support.use_snapping_capture_tolerance_unless_given();
      }
    }


    bool doUseFacetsInsteadOfLevelSets{};
    if (cdfem_node.get_if_present("use_facets_to_perform_decomposition", doUseFacetsInsteadOfLevelSets))
      cdfem_support.set_use_facets_instead_of_levelset_fields(doUseFacetsInsteadOfLevelSets);

    double cdfem_edge_tol = 0.0;
    if (cdfem_node.get_if_present("cdfem_edge_tolerance", cdfem_edge_tol))
    {
      const double minimum_edge_tol = 1.e-12;
      if (cdfem_edge_tol < minimum_edge_tol)
      {
        krinolog << "Using minimum edge tolerance of  " << minimum_edge_tol << " instead of specified tolerance of " << cdfem_edge_tol << stk::diag::dendl;
        cdfem_edge_tol = minimum_edge_tol;
      }
      cdfem_support.set_capture_tolerance(CaptureTolerance::relative(cdfem_edge_tol));
    }

    const Parser::Node lengthScaleNode = cdfem_node.get_scalar_if_present("capture_length_scale");
    if (lengthScaleNode)
    {
      const std::string value = lengthScaleNode.as<std::string>();
      const std::optional<double> length = capture_length_of_value(value);
      if (lower_case_of(value) == "edge_rms")
        cdfem_support.set_nodal_capture_length_scale();
      else if (length)
        cdfem_support.set_capture_length_scale(*length);
      else
        stk::RuntimeDoomedAdHoc() << "capture_length_scale must be a length or edge_rms, not " << value
                                  << ". " << lengthScaleNode.info() << "\n";
    }

    bool doMergeThinFeatures{};
    if (cdfem_node.get_if_present("merge_thin_features", doMergeThinFeatures))
      cdfem_support.set_merge_thin_features(doMergeThinFeatures);

    std::string multipleCrossingEndTolerance;
    if (cdfem_node.get_if_present("multiple_crossing_end_tolerance", multipleCrossingEndTolerance))
    {
      multipleCrossingEndTolerance = lower_case_of(multipleCrossingEndTolerance);
      if (multipleCrossingEndTolerance == "capture_tolerance")
        cdfem_support.set_multiple_crossing_end_tolerance(MultipleCrossingEndTolerance::CAPTURE_TOLERANCE);
      else if (multipleCrossingEndTolerance == "third_of_edge")
        cdfem_support.set_multiple_crossing_end_tolerance(MultipleCrossingEndTolerance::THIRD_OF_EDGE);
      else if (multipleCrossingEndTolerance == "nearest_end")
        cdfem_support.set_multiple_crossing_end_tolerance(MultipleCrossingEndTolerance::NEAREST_END);
      else
        stk::RuntimeDoomedAdHoc() << "Invalid multiple_crossing_end_tolerance (third_of_edge, capture_tolerance or "
                                     "nearest_end): "
                                  << cdfem_node.info() << "\n";
    }

    bool doSnapToMultipleCrossings{};
    if (cdfem_node.get_if_present("snap_to_multiple_crossings", doSnapToMultipleCrossings))
      cdfem_support.set_snap_to_multiple_crossings(doSnapToMultipleCrossings);

    parse_unresolved_feature_handling(cdfem_node, cdfem_support);
    for (const std::string & error : cdfem_support.check_options())
      stk::RuntimeDoomedAdHoc() << error << " " << cdfem_node.info() << "\n";

    double maxEdgeSnap{};
    if (cdfem_node.get_if_present("max_edge_snap", maxEdgeSnap))
    {
      cdfem_support.set_max_edge_snap( maxEdgeSnap );
    }

    parse_preservation_of_background_mesh_sharp_features(cdfem_node, featureCapture, cdfem_support);

    std::string cdfem_simplex_generation_method_string;
    if (cdfem_node.get_if_present("cdfem_simplex_generation_method", cdfem_simplex_generation_method_string))
    {
      std::transform(cdfem_simplex_generation_method_string.begin(), cdfem_simplex_generation_method_string.end(), cdfem_simplex_generation_method_string.begin(), ::toupper);
      static std::map<std::string, Simplex_Generation_Method> valid_entries = {
        {"CUT_QUADS_BY_GLOBAL_IDENTIFIER", CUT_QUADS_BY_GLOBAL_IDENTIFIER},
        {"CUT_QUADS_BY_LARGEST_ANGLE", CUT_QUADS_BY_LARGEST_ANGLE},
        {"CUT_QUADS_BY_NEAREST_EDGE_CUT", CUT_QUADS_BY_NEAREST_EDGE_CUT}
      };
      auto it = valid_entries.find(cdfem_simplex_generation_method_string);
      if (it == valid_entries.end())
      {
        stk::RuntimeDoomedAdHoc() << "Invalid cdfem_simplex_generation_method type: " << cdfem_node.info();
      }
      else
      {
        cdfem_support.set_simplex_generation_method( it->second );
      }
    }

    int num_init_decomp_cycles{};
    if (cdfem_node.get_if_present("number_of_initial_decomposition_cycles", num_init_decomp_cycles))
    {
      cdfem_support.set_num_initial_decomposition_cycles( num_init_decomp_cycles );
    }

    int post_cdfem_refinement_levels{};
    if (cdfem_node.get_if_present("post_cdfem_refinement_levels", post_cdfem_refinement_levels))
    {
      cdfem_support.set_post_cdfem_refinement_levels( post_cdfem_refinement_levels );
    }

    const Parser::Node post_cdfem_refinement_blocks_seq = cdfem_node.get_sequence_if_present("post_cdfem_refinement_blocks");
    if (post_cdfem_refinement_blocks_seq)
    {
      std::vector<std::string> post_cdfem_refinement_blocks;
      for ( auto && post_cdfem_refinement_block_node : post_cdfem_refinement_blocks_seq )
      {
        const std::string post_cdfem_refinement_block = post_cdfem_refinement_block_node.as<std::string>();
        post_cdfem_refinement_blocks.push_back(post_cdfem_refinement_block);
      }
      cdfem_support.set_post_cdfem_refinement_blocks( post_cdfem_refinement_blocks );
    }

    const std::vector<std::tuple<std::string,std::string,unsigned>> smallClusterCleanup = parse_small_cluster_cleanup(cdfem_node);
    if (!smallClusterCleanup.empty())
    {
      Phase_Support & phaseSupport = Phase_Support::get(meta);
      phaseSupport.set_small_cluster_cleanup(smallClusterCleanup);
    }

  }

  // The capture of the surfaces' features, whether cdfem_options are given or not.
  CDFEM_Support & cdfemSupport = CDFEM_Support::get(meta);
  const bool isSnapping =
      cdfemSupport.get_cdfem_edge_degeneracy_handling() == SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE;
  const SurfaceFeatureCapture surfaceFeatureCapture =
      FeatureCapture_Parser::surface_feature_capture_to_use(featureCapture, facetedFeatures, isSnapping);
  cdfemSupport.set_cut_sharp_features_before_surfaces(surfaceFeatureCapture != SurfaceFeatureCapture::OFF);
  cdfemSupport.set_capture_sharp_features_only_during_snapping(
      surfaceFeatureCapture == SurfaceFeatureCapture::ONLY_DURING_SNAPPING);
}

} // namespace krino
