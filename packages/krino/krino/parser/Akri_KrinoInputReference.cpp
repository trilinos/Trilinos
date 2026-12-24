// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_KrinoInputReference.hpp>

namespace krino {

// Every keyword of krino's YAML input, in the format of Akri_InputReference.hpp.  The parser reads only the
// keywords described here, and an input with any other keyword is an error.  krino --input_help prints it,
// krino --input_reference yaml gives it as data, and krino --input_reference rst writes it for the manual.
//
// Write each description for a user: what the keyword does, when to use it, its units and range, and how it
// interacts with other keywords.  Give examples where the use is not obvious; every example is parsed by the tests.
const char * krino_input_reference_yaml()
{
  return R"krino(
finite_element_models:
  type: sequence
  required: true
  description: >
    The meshes of the simulation, each named so that a region can use it (its finite_element_model), with the
    subdomains (phases) the interfaces divide it into and the parts (blocks) they apply to.
  items:
    type: map
    keywords:
      name:
        type: string
        required: true
        description: The name of the model, which a region gives as its finite_element_model.
      mesh:
        type: string
        description: >
          The Exodus file of the mesh.  Either mesh or generated_mesh is required.
      generated_mesh:
        type: map
        description: >
          A mesh krino generates instead of reading one: a box of elements of a given size, either over a given
          domain or over the bounding box of the interfaces.
        examples:
          - |
            generated_mesh:
              domain: [-1, -1, -1, 1, 1, 1]
              mesh_size: 0.1
              element_type: tet
              mesh_type: flat_walled_bcc
        keywords:
          mesh_size:
            type: real
            exclusive_minimum: 0
            required: true
            description: The size of the elements (the edge length of the lattice), in the units of the domain.
          domain:
            type: sequence
            items: {type: real}
            description: >
              The box meshed: [xmin, ymin, xmax, ymax] in 2D, or [xmin, ymin, zmin, xmax, ymax, zmax] in 3D.  Give
              either domain or interface_bounding_box_with_dimension.
          interface_bounding_box_with_dimension:
            type: integer
            minimum: 2
            maximum: 3
            description: >
              Meshes the bounding box of the interfaces' initial conditions instead of a given domain, in this
              dimension.
          element_type:
            type: enum
            values: [triangle, tri, triangle6, tri6, quadrilateral, quad, tetrahedron, tet, tetrahedron10, tet10, hexahedron, hex]
            default: tri in 2D, tet in 3D
            description: >
              The elements of the generated mesh, which must match the dimension of the domain.  The short and
              long names are the same element (tet and tetrahedron are 4-node tetrahedra, tet10 has 10 nodes).
          mesh_type:
            type: enum
            values: [cubic, bcc, flat_walled_bcc, triangular_lattice, flat_walled_triangular_lattice]
            default: cubic
            description: >
              The arrangement of the elements.  cubic splits each cube (or square) of a lattice; bcc (3D) is a
              body-centered cubic lattice of tetrahedra, of higher quality; triangular_lattice (2D) is its 2D
              counterpart.  The flat_walled variants have flat boundaries at the box's faces, where the plain ones
              are jagged.
      decomposition_method:
        type: string
        description: >
          The parallel decomposition of the mesh file across the processors (rib, rcb, ...), as the Ioss
          DECOMPOSITION_METHOD property; without it, the file is expected to be already decomposed (one file per
          processor).
      use_all_sides_for_shells:
        type: boolean
        default: "on"
        description: >
          In 3D, reads shell elements with all their sides as faces (the sides along their edges included), instead
          of edge-rank sides along their edges.  Leave on unless the mesh's sidesets need the standard shell sides.
      subdomains:
        type: sequence
        description: >
          The subdomains (phases) of the mesh: each is where its level sets have their given signs (or where its
          level set is the smallest, or inside its bounding surface).  A subdomain with none of these is the
          rest of the domain, everywhere the others are not.  Subdomains can also be generated, one for each
          level set or each pair of consecutive level sets, with between_consecutive_level_sets or
          per_smallest_level_set.
        examples:
          - |
            subdomains:
              - name: particle
                level_set_regions:
                  - negative_level_set: LS
              - name: binder
        items:
          type: map
          keywords:
            name:
              type: string
              description: The name of the subdomain, which parts refer to.  Required unless it is generated.
            material:
              type: string
              deprecated: 2026-12-03
              description: >
                It has no effect in krino and is ignored (inputs written for other codes often give each subdomain a
                material).
            level_set_regions:
              type: sequence
              description: >
                Where the subdomain is, by the signs of level sets: a node is in it where every level set listed
                has its sign.  Cannot be combined with smallest_level_set or bounding_surface.
              items:
                type: map
                keywords:
                  negative_level_set:
                    type: string
                    description: A level set that is negative in the subdomain.
                  positive_level_set:
                    type: string
                    description: A level set that is positive in the subdomain.
            smallest_level_set:
              type: string
              description: >
                The level set that is the smallest of all where the subdomain is (one level set per phase, as for
                particles in a binder).
            bounding_surface:
              type: string
              description: >
                The bounding surface the subdomain is inside (negative side of), one of the region's
                bounding_surfaces.
            between_consecutive_level_sets:
              type: map
              options: either
              description: >
                Generates one subdomain between each pair of consecutive level sets whose names start with
                level_set_prefix, named subdomain_prefix and the level set's number.
              keywords:
                subdomain_prefix:
                  type: string
                  required: true
                  description: The beginning of the names of the generated subdomains.
                level_set_prefix:
                  type: string
                  required: true
                  description: The beginning of the names of the level sets they are between.
            per_smallest_level_set:
              type: map
              options: either
              description: >
                Generates one subdomain for each level set whose name starts with level_set_prefix, where that level
                set is the smallest (as smallest_level_set does for one), named subdomain_prefix and the level set's
                number.
              keywords:
                subdomain_prefix:
                  type: string
                  required: true
                  description: The beginning of the names of the generated subdomains.
                level_set_prefix:
                  type: string
                  required: true
                  description: The beginning of the names of the level sets.
      parts:
        type: sequence
        description: >
          The parts (element blocks) of the mesh the interfaces decompose, and the subdomains each can have.  A
          block that is not listed is not decomposed.
        examples:
          - |
            parts:
              - name: block_1
                subdomains: [particle, binder]
        items:
          type: map
          keywords:
            name:
              type: string
              required: true
              description: The name of the block in the mesh.
            subdomains:
              type: sequence
              items: {type: string}
              description: The subdomains this block can be decomposed into.
            material:
              type: string
              deprecated: 2026-12-03
              description: >
                It has no effect in krino and is ignored (inputs written for other codes often give each part a
                material).
simulation:
  type: map
  required: true
  description: >
    The simulation: its times and the regions it runs.  A simulation is transient if it has a time_step and a
    stop_time after its start_time; otherwise krino initializes and decomposes the mesh once.
  keywords:
    start_time:
      type: real
      default: 0
      description: The time at the start.
    stop_time:
      type: real
      default: 0
      description: The time at which a transient simulation stops.
    time_step:
      type: real
      default: 0
      description: The step in time of a transient simulation.
    regions:
      type: sequence
      required: true
      description: >
        The regions of the simulation.  Each region has a mesh (its finite_element_model), the interfaces and
        level sets on it, and how the mesh is decomposed and refined to conform to them.
      items:
        type: map
        keywords:
          name:
            type: string
            required: true
            description: The name of the region, which the simulation's output and log use.
          finite_element_model:
            type: string
            required: true
            description: The name of the finite element model (finite_element_models) whose mesh the region uses.
          level_set_interfaces:
            type: sequence
            description: >
              The level sets of the region: fields of the signed distance to an interface (negative inside it), initialized
              from surfaces and, in transient simulations, moved by a velocity.  The phases of the mesh are defined by their
              signs (see the model's subdomains).
            examples:
              - |
                level_set_interfaces:
                  - name: LS
                    initial_conditions:
                      - sphere:
                          center: [0, 0, 0]
                          radius: 0.5
            items:
              type: map
              keywords:
                name:
                  description: >
                    The name of the level set, which the subdomains refer to.  Either the name itself, or a prefix and an index
                    from which the name is made (LS003 from prefix LS, index 3 and digits 3), which is useful when inputs are
                    generated.
                  forms:
                    - type: string
                    - type: map
                      keywords:
                        prefix:
                          type: string
                          required: true
                          description: The beginning of the name.
                        index:
                          type: integer
                          minimum: 0
                          required: true
                          description: The number at the end of the name.
                        digits:
                          type: integer
                          minimum: 1
                          description: The number of digits of the index, padded with zeros.  Give either digits or max_index.
                        max_index:
                          type: integer
                          minimum: 0
                          description: The largest index of the names, whose number of digits all the indices are padded to.
                  examples:
                    - |
                      name:
                        prefix: LS
                        index: 3
                        digits: 3
                distance_variable:
                  type: string
                  default: D_ followed by the name of the level set
                  description: The name of the nodal field that holds the level set.
                initial_conditions:
                  type: sequence
                  description: >
                    The surfaces whose signed distance initializes the level set, united (the level set is the smallest of
                    their distances, negative inside any of them), unless composition_method says otherwise.  Each item is a
                    surface, a binder between the other level sets, or a composition_method.  For other combinations of
                    surfaces, use csg_initialization instead.
                  items:
                    forms:
                      - type: enum
                        values: [random]
                        description: A random level set (see random).
                      - type: map
                        keywords:
                          sphere:
                            type: map
                            options: either
                            description: A sphere, negative inside.
                            examples:
                              - |
                                sphere:
                                  center: [0, 0, 0]
                                  radius: 0.5
                            keywords:
                              center:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The center.
                              radius:
                                type: real
                                exclusive_minimum: 0
                                required: true
                                description: The radius.
                              sign:
                                type: real
                                default: 1
                                description: 1, or -1 to make the surface negative outside instead of inside.
                              motion:
                                type: map
                                description: >
                                  A rigid motion of the surface in time: it translates and rotates about reference_point, and
                                  the level set is initialized from it again at each step.  Vectors have 3 components, or 2 in
                                  2D except for rotations.
                                examples:
                                  - |
                                    sphere:
                                      center: [0, 0, 0]
                                      radius: 0.5
                                      motion:
                                        translational_velocity: [1, 0, 0]
                                keywords:
                                  translational_velocity:
                                    type: sequence
                                    items: {type: real}
                                    description: The velocity of the translation.
                                  rotational_velocity:
                                    type: sequence
                                    length: 3
                                    items: {type: real}
                                    description: >
                                      The angular velocity, as a vector along the axis of rotation whose length is the rate in
                                      radians per unit time.
                                  reference_point:
                                    type: sequence
                                    items: {type: real}
                                    description: The point the rotation is about, which moves with the translation.
                                  initial_displacement:
                                    type: sequence
                                    items: {type: real}
                                    description: The displacement of the surface at time 0.
                                  initial_rotation:
                                    type: sequence
                                    length: 3
                                    items: {type: real}
                                    description: >
                                      The rotation of the surface at time 0, as a rotation vector (along the axis, of length
                                      the angle in radians).
                          ellipsoid:
                            type: map
                            options: either
                            description: An ellipsoid, negative inside.
                            keywords:
                              center:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The center.
                              semiaxes:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The half lengths along its axes, before the rotation.
                              rotation:
                                type: sequence
                                length: 3
                                items: {type: real}
                                description: >
                                  The rotation of its axes from x, y and z, as a rotation vector (along the axis of rotation,
                                  of length the angle in radians).
                              sign:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          cuboid:
                            type: map
                            options: either
                            description: A box, negative inside, with exact edges and corners.
                            examples:
                              - |
                                cuboid:
                                  center: [0, 0, 0]
                                  dimensions: [1, 0.5, 0.5]
                                  rotation: [0, 0, 0.3]
                            keywords:
                              center:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The center.
                              dimensions:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The lengths of its sides, along x, y and z before the rotation.
                              rotation:
                                type: sequence
                                length: 3
                                items: {type: real}
                                description: >
                                  The rotation of the box about its center, as a rotation vector (along the axis of rotation,
                                  of length the angle in radians).
                              sign:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          plane:
                            type: map
                            options: either
                            description: >
                              A plane, negative on the side opposite its normal.  Placed by exactly one of offset, point or
                              fraction_of_mesh_extent.
                            examples:
                              - |
                                plane:
                                  normal: [0, 0, 1]
                                  point: [0, 0, 0.25]
                            keywords:
                              normal:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The normal, which need not be of unit length but cannot be zero.
                              offset:
                                type: real
                                description: >
                                  The signed distance of the origin from the plane, so that the level set is
                                  normal . x + offset (for a unit normal).
                              point:
                                type: sequence
                                length: 3
                                items: {type: real}
                                description: A point on the plane.
                              fraction_of_mesh_extent:
                                type: real
                                description: >
                                  Where the plane crosses the mesh along its normal, as a fraction of the mesh's extent in that
                                  direction (0 at one side, 1 at the other).  Cannot be combined with a motion.
                              multiplier:
                                type: real
                                default: 1
                                description: A factor the level set is multiplied by.
                              sign:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          cylinder:
                            type: map
                            options: either
                            description: A finite cylinder between two points, negative inside.
                            keywords:
                              p1:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The center of one end.
                              p2:
                                type: sequence
                                length: 3
                                items: {type: real}
                                required: true
                                description: The center of the other end.
                              radius:
                                type: real
                                exclusive_minimum: 0
                                required: true
                                description: The radius.
                              sign:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          string_function:
                            type: map
                            options: either
                            description: >
                              A level set given by an expression of x, y, z and t, evaluated at the nodes.  It is not a
                              distance unless the expression is one.  An expression that uses t makes the level set be
                              initialized again at each step.
                            examples:
                              - |
                                string_function:
                                  expression: "sqrt(x*x + y*y) - 0.5"
                            keywords:
                              expression:
                                type: string
                                required: true
                                description: The expression.
                              bounding_box:
                                type: sequence
                                length: 6
                                items: {type: real}
                                description: >
                                  [xmin, ymin, zmin, xmax, ymax, zmax] of where the expression's zero can be, used to skip
                                  elements that cannot cross it.
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          facets:
                            type: map
                            options: either
                            description: >
                              A surface read from a file of facets (STL, FAC, PLY, or Exodus shells).  Its distance is signed
                              by the side of the closest facet, or by its winding number (see sign_method).  Facets are merged
                              into a connected surface, which can have sharp features (see the region's
                              faceted_surface_features).
                            examples:
                              - |
                                facets:
                                  filename: particle.stl
                                  format: stl
                            keywords:
                              filename:
                                type: string
                                required: true
                                description: The file.
                              format:
                                type: enum
                                values: [stl, fac, ply, exo]
                                required: true
                                description: The format of the file.
                              scale:
                                type: real
                                exclusive_minimum: 0
                                default: 1
                                description: A factor the coordinates are scaled by.  Cannot be combined with scaleX, scaleY, scaleZ.
                              scaleX:
                                type: real
                                exclusive_minimum: 0
                                default: 1
                                description: A factor the x coordinates are scaled by.
                              scaleY:
                                type: real
                                exclusive_minimum: 0
                                default: 1
                                description: A factor the y coordinates are scaled by.
                              scaleZ:
                                type: real
                                exclusive_minimum: 0
                                default: 1
                                description: A factor the z coordinates are scaled by.
                              sign:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                              sign_method:
                                type: enum
                                values: [pseudo_normal, winding_number]
                                default: pseudo_normal
                                description: >
                                  How the distance is signed.  pseudo_normal uses the side of the closest facets, which is
                                  right for closed, consistently oriented surfaces.  winding_number counts how much of the
                                  surface surrounds the point, which also works for surfaces with holes and for overlapping
                                  or touching solids, at more cost.
                              merge_coincident_vertices:
                                type: boolean
                                default: "on"
                                description: >
                                  Merges the facets' vertices that are at the same place, so that the facets form a connected
                                  surface.  Sharp features need a connected surface.
                              remove_coincident_facets:
                                type: boolean
                                default: "off"
                                description: >
                                  Removes pairs of facets at the same place, such as where two solids written to one file touch,
                                  so that the surface is their union's boundary.
                              check_watertight:
                                type: boolean
                                default: "off"
                                description: >
                                  Checks, over all processors, that every edge of the surface is shared by exactly two facets,
                                  and reports the edges that are not (holes and non-manifold edges).
                              watertight_bounding_box:
                                type: sequence
                                length: 6
                                items: {type: real}
                                description: >
                                  [xmin, ymin, zmin, xmax, ymax, zmax] of where check_watertight checks, such as the domain of
                                  the mesh, so that open edges outside it, which cannot matter, are not reported.
                              sharp_feature_angle:
                                removed: 2026-11-23
                                replaced_by: sharp_feature_angle
                                description: Removed; use the region's sharp_feature_angle (with faceted_surface_features).
                              open_boundary_edges_are_sharp_features:
                                removed: 2026-11-23
                                replaced_by: faceted_surface_features
                                description: Removed; use the region's faceted_surface_features with boundary_edges.
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          mesh_block_skin:
                            type: map
                            options: either
                            description: >
                              The boundary (skin) of element blocks of an Exodus mesh file, as a faceted surface: the faces
                              between the blocks given and the rest.
                            examples:
                              - |
                                mesh_block_skin:
                                  filename: particles.g
                                  blocks: [block_2, block_3]
                            keywords:
                              filename:
                                type: string
                                required: true
                                description: The mesh file.
                              block:
                                type: string
                                description: The block whose skin is the surface.  Give either block or blocks.
                              blocks:
                                type: sequence
                                items: {type: string}
                                description: The blocks whose skin is the surface.
                              sign:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                              sign_method:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/sign_method
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                              sharp_feature_angle:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/sharp_feature_angle
                              open_boundary_edges_are_sharp_features:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/open_boundary_edges_are_sharp_features
                          mesh:
                            description: >
                              A surface (sideset) of the region's own mesh, as a faceted surface.  Either its name, with its
                              options beside it, or a map with the name and the options.
                            forms:
                              - type: string
                                options: beside
                                keywords:
                                  sign:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                                  sign_method:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/sign_method
                                  remove_coincident_facets:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/remove_coincident_facets
                                  check_watertight:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/check_watertight
                                  watertight_bounding_box:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/watertight_bounding_box
                                  sharp_feature_angle:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/sharp_feature_angle
                                  open_boundary_edges_are_sharp_features:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/open_boundary_edges_are_sharp_features
                                  motion:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                              - type: map
                                keywords:
                                  name:
                                    type: string
                                    aliases: [mesh]
                                    required: true
                                    description: The name of the surface in the mesh.
                                  sign:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/sign
                                  sign_method:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/sign_method
                                  remove_coincident_facets:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/remove_coincident_facets
                                  check_watertight:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/check_watertight
                                  watertight_bounding_box:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/watertight_bounding_box
                                  sharp_feature_angle:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/sharp_feature_angle
                                  open_boundary_edges_are_sharp_features:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/facets/open_boundary_edges_are_sharp_features
                                  motion:
                                    same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                            examples:
                              - |
                                mesh: surface_1
                          implicit_neural_representation:
                            type: map
                            options: either
                            description: A level set given by a trained neural network model read from a file.
                            keywords:
                              filename:
                                type: string
                                required: true
                                description: The file of the model.
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          random:
                            type: map
                            options: either
                            description: >
                              A random level set, for testing: random values at the nodes.  Also given as the item random.
                            keywords:
                              seed:
                                type: integer
                                default: 0
                                description: The seed of the random numbers.
                              motion:
                                same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere/motion
                          binder:
                            type: map
                            options: beside
                            description: >
                              A binder between the particles of the level sets listed before this one: a level set that fills
                              the gaps between them.  Its options are beside it (binder: with no value).
                            examples:
                              - |
                                initial_conditions:
                                  - binder:
                                    type: interface
                                    interface_size: 0.01
                            keywords:
                              type:
                                type: enum
                                values: [interface, smooth_bridge]
                                required: true
                                description: >
                                  interface makes a binder that separates every two particles by interface_size;
                                  smooth_bridge connects nearby particles with smooth bridges.
                              interface_size:
                                type: real
                                description: With type interface, the distance by which the binder separates the particles.
                              smooth_bridge_size:
                                type: real
                                minimum: 0
                                default: 0
                                description: >
                                  With type smooth_bridge, how far the bridges reach: the product of two offset particle level
                                  sets is moved by this much.  0 for no bridges.
                              smooth_bridge_offset:
                                type: real
                                default: 0
                                description: >
                                  With smooth_bridge_size, the offset added to each particle's level set before the product;
                                  must be positive then.
                              other_ls_scale_factor:
                                type: real
                                default: 0
                                description: >
                                  With smooth_bridge_size, the factor the other level sets are scaled by; must be positive
                                  then, typically about 100.
                              root_smooth_bridge:
                                type: boolean
                                default: "off"
                                description: >
                                  Takes the square root of the bridges' product, to bring it back to the magnitude of a
                                  distance.
                          composition_method:
                            type: enum
                            values: [minimum_signed_distance, maximum_signed_distance]
                            default: minimum_signed_distance
                            description: >
                              How the initial conditions are combined: minimum_signed_distance unites them (negative inside any
                              of them), maximum_signed_distance intersects them (negative inside all of them).
                            examples:
                              - |
                                initial_conditions:
                                  - composition_method: maximum_signed_distance
                                  - sphere: {center: [0, 0, 0], radius: 0.5}
                                  - cuboid: {center: [0, 0, 0], dimensions: [0.8, 0.8, 0.8]}
                csg_initialization:
                  type: map
                  description: >
                    Initializes the level set from surfaces combined by constructive solid geometry: unions, intersections
                    and differences, nested to any depth.  Each operand is a surface (as in initial_conditions) or another
                    operation.  Use it instead of initial_conditions.
                  examples:
                    - |
                      csg_initialization:
                        subtract:
                          - cuboid: {center: [0, 0, 0], dimensions: [1, 1, 1]}
                          - sphere: {center: [0, 0, 0], radius: 0.6}
                  keywords:
                    unite:
                      type: sequence
                      aliases: [union]
                      description: The union of the operands (negative inside any of them).
                      items:
                        same_as: simulation/regions/level_set_interfaces/csg_initialization
                    intersect:
                      type: sequence
                      aliases: [intersection]
                      description: The intersection of the operands (negative inside all of them).
                      items:
                        same_as: simulation/regions/level_set_interfaces/csg_initialization
                    subtract:
                      type: sequence
                      aliases: [difference, subtraction]
                      length: 2
                      description: The first operand without the second.
                      items:
                        same_as: simulation/regions/level_set_interfaces/csg_initialization
                    sphere:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere
                    ellipsoid:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/ellipsoid
                    cuboid:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/cuboid
                    plane:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/plane
                    cylinder:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/cylinder
                    string_function:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/string_function
                    facets:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/facets
                    mesh_block_skin:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/mesh_block_skin
                    implicit_neural_representation:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/implicit_neural_representation
                    random:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/random
                    mesh:
                      same_as: simulation/regions/level_set_interfaces/initial_conditions/mesh
                interface_velocity:
                  type: sequence
                  items: {type: string}
                  description: >
                    In transient simulations, the velocity that moves the interface: one expression of x, y, z and t for each
                    component (as many as the dimension).  Cannot be combined with initial surfaces that change with time.
                  examples:
                    - |
                      interface_velocity: ["0", "0", "1"]
                semilagrangian_algorithm:
                  type: enum
                  values: [non_adaptive_single_step, adaptive_single_step, adaptive_predictor_corrector]
                  default: non_adaptive_single_step
                  description: How the interface is moved by interface_velocity each step.
                narrow_band_size:
                  type: real
                  minimum: 0
                  default: 0, no narrow band
                  description: >
                    The distance from the interface beyond which the level set is not computed exactly, only its sign (its
                    value is the band's size).  Saves time for large meshes.  Must be larger than the largest element.
                narrow_band_element_size_multiplier:
                  type: real
                  minimum: 0
                  description: >
                    Sets narrow_band_size to this multiple of the largest element size.  Less than 1 gives wrong distances,
                    except with some adaptive refinement near the interface.
                redistance_method:
                  type: enum
                  values: [closest_point, fast_marching, fast_iterative]
                  default: closest_point
                  description: >
                    How the level set is made a signed distance again (redistanced): from the closest point on the interface,
                    or by solving the eikonal equation by fast marching or a fast iterative method.
                perform_initial_redistance:
                  type: boolean
                  default: "off"
                  description: >
                    Redistances the level set after it is initialized, which makes initial conditions that are not distances
                    (such as a string_function) into distances.
                initial_offset_distance:
                  type: real
                  default: 0
                  description: >
                    A distance added to the level set after it is initialized: positive values shrink the negative side.
                initial_scale_factor:
                  type: real
                  default: 1
                  description: A factor the level set is multiplied by after it is initialized (and offset).
                compute_surface_distance:
                  type: sequence
                  items: {type: string}
                  description: >
                    Initializes the level set as the distance from these surfaces (sidesets) of the mesh, instead of from
                    initial conditions.
          bounding_surfaces:
            type: sequence
            description: >
              Surfaces that bound phases directly, without a level set field: a subdomain with bounding_surface is inside its
              surface.  Each is a name and one surface, as in initial_conditions.  Faceted bounding surfaces can have sharp
              features and junctions where they meet (see faceted_surface_features).
            examples:
              - |
                bounding_surfaces:
                  - name: particles
                    facets:
                      filename: particles.stl
                      format: stl
            items:
              type: map
              keywords:
                name:
                  same_as: simulation/regions/level_set_interfaces/name
                sphere:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/sphere
                ellipsoid:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/ellipsoid
                cuboid:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/cuboid
                plane:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/plane
                cylinder:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/cylinder
                string_function:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/string_function
                facets:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/facets
                mesh_block_skin:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/mesh_block_skin
                implicit_neural_representation:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/implicit_neural_representation
                random:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/random
                mesh:
                  same_as: simulation/regions/level_set_interfaces/initial_conditions/mesh
          cdfem_options:
            type: map
            description: >
              How the mesh is decomposed into elements that conform to the interfaces (CDFEM): how crossings near
              nodes are treated, how the decomposed mesh is refined, and how small pieces of a phase are cleaned up
              afterwards.  Without cdfem_options, krino cuts the mesh at the interfaces with the defaults below.  The
              refinement before the decomposition is the region's (interface_minimum_refinement_level and the
              others).
            examples:
              - |
                cdfem_options:
                  cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
                  cdfem_edge_tolerance: 0.1
            keywords:
              cdfem_edge_degeneracy_handling:
                type: enum
                values: [snap_to_node, snap_to_interface_when_quality_allows]
                default: snap_to_node
                description: >
                  What is done where an interface crosses an edge close to a node.  snap_to_node cuts every
                  element at the interface, and a crossing within the capture tolerance of a node is cut at that
                  node.  snap_to_interface_when_quality_allows first moves nodes onto the interface where that
                  keeps the elements' quality (see max_edge_snap), then cuts the rest; it gives fewer and better
                  shaped small elements, and is the usual choice for meshes used in analysis.
              cdfem_edge_tolerance:
                type: real
                minimum: 0
                exclusive_maximum: 0.5
                default: 0.001, or 0.05 with snap_to_interface_when_quality_allows
                description: >
                  The capture tolerance, as a fraction: a crossing of an interface within this fraction of the size
                  of the mesh entity it is in (an edge's length, or the diameter of a face or element) of a node,
                  an edge or a face is captured by it, instead of making a small element beside it.  Larger values
                  give fewer small elements, and move the interfaces more.  Values below 1e-12 are raised to it.
                  See capture_length_scale to make it the same distance everywhere.
              capture_length_scale:
                forms:
                  - type: real
                    exclusive_minimum: 0
                  - type: enum
                    values: [edge_rms]
                description: >
                  A length the capture tolerance is a fraction of, instead of the size of each mesh entity: a
                  crossing within cdfem_edge_tolerance times this length is captured.  Either one length, in the
                  units of the mesh coordinates, the same everywhere, for features smaller than one size to be
                  captured the same way where the elements vary in size; or edge_rms, a length at each mesh node,
                  the root mean square of the lengths of the edges at the node, interpolated between the nodes, so
                  that the tolerance follows the element size but is the same at a place whichever element decides
                  there.
                examples:
                  - |
                    cdfem_options:
                      cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
                      cdfem_edge_tolerance: 0.1
                      capture_length_scale: 0.2   # captures within 0.1 * 0.2 = 0.02 of a node, an edge or a face
                  - |
                    cdfem_options:
                      cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
                      cdfem_edge_tolerance: 0.1
                      capture_length_scale: edge_rms   # captures within 0.1 of the edge RMS there
              merge_thin_features:
                type: boolean
                default: "off"
                description: >
                  Merges geometry closer together than the capture tolerance instead of resolving it with elements: a
                  gap or a layer between surfaces thinner than the tolerance closes, keeping the side of higher
                  priority, instead of becoming slivers.  Needs a capture_length_scale (a length, or edge_rms), so that
                  the tolerance does not shrink as the mesh is cut: with a cdfem_edge_tolerance of 0.1 and the target
                  element size as the capture_length_scale, features thinner than a tenth of an element are merged.
                  Only for decomposed blocks of tetrahedra, or triangles in 2D (linear or quadratic): an error with
                  other elements.
                examples:
                  - |
                    cdfem_options:
                      cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
                      cdfem_edge_tolerance: 0.1
                      capture_length_scale: 0.1
                      merge_thin_features: on
              unresolved_feature_handling:
                type: enum
                values: [max_quality, balanced, max_capture]
                default: balanced
                description: >
                  The everyday choice for the features of the surfaces the decomposition cannot capture, such as sharp
                  edges and corners that are not identified, or folds and gaps finer than the mesh: a trade between the
                  quality of the elements and how closely the mesh follows the surfaces there.  max_quality gives the
                  best quality; the surfaces move there by up to half an edge, and features thinner than an edge are
                  misplaced or lost.  balanced moves them by up to a third of an edge.  max_capture follows the
                  surfaces to the capture tolerance and merges features thinner than it, at the cost of poor elements
                  at unresolved sharp features; it needs a capture_length_scale and decomposed blocks of tetrahedra or
                  triangles, and works best where the sharp features are captured or absent.  Identified sharp features
                  that are cut are captured with each.  It sets multiple_crossing_end_tolerance (nearest_end,
                  third_of_edge, capture_tolerance), and with max_capture merge_thin_features and, when snapping,
                  snap_to_multiple_crossings.  Give either this or multiple_crossing_end_tolerance and
                  snap_to_multiple_crossings, not both.
                examples:
                  - |
                    cdfem_options:
                      cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
                      cdfem_edge_tolerance: 0.1
                      capture_length_scale: 0.1
                      unresolved_feature_handling: max_capture
              multiple_crossing_end_tolerance:
                type: enum
                values: [third_of_edge, capture_tolerance, nearest_end]
                default: third_of_edge
                description: >
                  Where a mesh edge crosses a surface more than once, how far from an end of the edge a crossing must
                  be to be cut rather than moved to that end.  third_of_edge moves the crossings within a third of
                  the edge to its ends, which avoids slivers beside nodes but can move the captured surface by up to
                  a third of an edge; capture_tolerance cuts every crossing farther than the capture tolerance from
                  the ends, capturing thin layers to the tolerance; nearest_end moves every such crossing to the
                  nearer end and cuts none, for the best quality, moving the captured surface by up to half an edge
                  and misplacing features thinner than an edge.  Where the surface's sharp features are cut, the
                  capture tolerance is used whichever is chosen.  An advanced setting, given instead of
                  unresolved_feature_handling.
                examples:
                  - |
                    cdfem_options:
                      multiple_crossing_end_tolerance: capture_tolerance
              snap_to_multiple_crossings:
                type: boolean
                default: "off"
                description: >
                  Also snaps nodes to the multiple crossings of a surface that would otherwise be cut inside the
                  edges, so that a thin layer is bounded by mesh nodes moved onto it rather than by cuts close to
                  them.  Needs cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows and
                  multiple_crossing_end_tolerance: capture_tolerance.  An advanced setting, given instead of
                  unresolved_feature_handling.
                examples:
                  - |
                    cdfem_options:
                      cdfem_edge_degeneracy_handling: snap_to_interface_when_quality_allows
                      multiple_crossing_end_tolerance: capture_tolerance
                      snap_to_multiple_crossings: on
              max_edge_snap:
                type: real
                minimum: 0
                maximum: 1
                default: 1.0
                description: >
                  With snap_to_interface_when_quality_allows, the largest distance a node may move when snapped to
                  an interface, as a fraction of the length of the edge along which it moves.  Smaller values keep
                  nodes closer to where they are, at the cost of more cutting.
              surface_feature_capture:
                type: enum
                values: ["on", "off", only_during_snapping]
                default: >
                  on, or only_during_snapping when snapping and the faceted surfaces' only features are
                  topological (domain junctions or open boundary edges)
                description: >
                  How the features of the surfaces are captured: the sharp edges and corners of faceted and
                  analytic surfaces, and the curves and points where three or more phases meet.  on cuts the
                  features into the mesh before the surfaces, which is the most accurate.  only_during_snapping
                  makes them candidates for snapping only, and needs snap_to_interface_when_quality_allows.  off
                  does not capture them.  Which features the faceted surfaces have is set by the region's
                  faceted_surface_features and sharp_feature_angle.
              preserve_background_mesh_sharp_features_during_snapping:
                type: boolean
                default: "off"
                description: >
                  With snap_to_interface_when_quality_allows, keeps snapping from moving nodes off the sharp edges
                  and corners of the background mesh itself (its boundary, where it bends by more than the region's
                  sharp_feature_angle), so the decomposed mesh keeps the shape of the original.  Needs a
                  sharp_feature_angle that is not off.
              sharp_feature_angle_when_snapping:
                type: real
                deprecated: 2026-11-23
                replaced_by: preserve_background_mesh_sharp_features_during_snapping
                description: >
                  The angle, in degrees, of the background mesh's sharp features that snapping preserves.  Use
                  preserve_background_mesh_sharp_features_during_snapping with the region's sharp_feature_angle
                  instead; the two cannot be combined.
              use_facets_to_perform_decomposition:
                type: boolean
                default: "off"
                description: >
                  Decomposes the mesh with the facets of the level sets' zero contours (the interface surfaces
                  krino builds from the level set fields) instead of with the level set fields at the nodes.
              cdfem_simplex_generation_method:
                type: enum
                values: [cut_quads_by_global_identifier, cut_quads_by_largest_angle, cut_quads_by_nearest_edge_cut]
                default: a method chosen for each element
                description: >
                  How the quadrilaterals made by cutting an element are split into triangles: by the global ids of
                  their nodes, across their largest angle, or (3D only) by the edge cut nearest a node.  The default
                  chooses for each element, and rarely needs changing.
              number_of_initial_decomposition_cycles:
                type: integer
                minimum: 1
                default: 1
                description: >
                  How many times the initial decomposition is done, each time initializing the level sets again on
                  the mesh decomposed the time before.  More than 1 is useful when the level sets' initial values
                  depend on the decomposed mesh.
              cdfem_interface_minimum_refinement_level:
                type: integer
                deprecated: 2026-12-09
                replaced_by: simulation/regions/interface_minimum_refinement_level
                description: The same as the region's interface_minimum_refinement_level, which replaces it.
              cdfem_interface_maximum_refinement_level:
                type: integer
                deprecated: 2026-12-09
                replaced_by: simulation/regions/interface_maximum_refinement_level
                description: The same as the region's interface_maximum_refinement_level, which replaces it.
              cdfem_nonconformal_adaptivity_levels:
                type: integer
                deprecated: 2026-12-09
                replaced_by: simulation/regions/level_set_refinement_levels
                description: The same as the region's level_set_refinement_levels, which replaces it.
              nonconformal_adaptivity_target_element_count:
                type: integer
                deprecated: 2026-12-09
                replaced_by: simulation/regions/nonconformal_adaptivity_target_element_count
                description: The same as the region's nonconformal_adaptivity_target_element_count, which replaces it.
              perform_initial_refinement_near_interfaces:
                type: boolean
                deprecated: 2026-12-09
                replaced_by: simulation/regions/perform_initial_refinement_near_interfaces
                description: The same as the region's perform_initial_refinement_near_interfaces, which replaces it.
              post_adaptivity_uniform_refinement_levels:
                type: integer
                deprecated: 2026-12-09
                replaced_by: simulation/regions/post_adaptivity_uniform_refinement_levels
                description: The same as the region's post_adaptivity_uniform_refinement_levels, which replaces it.
              post_cdfem_refinement_levels:
                type: integer
                minimum: 0
                default: 0
                description: >
                  Refines the decomposed mesh this many levels, in the blocks of post_cdfem_refinement_blocks (or
                  everywhere without it).  Not done in transient simulations.
              post_cdfem_refinement_blocks:
                type: sequence
                items: {type: string}
                description: >
                  The blocks post_cdfem_refinement_levels refines.
              cut_sharp_features_before_surfaces:
                removed: 2026-11-23
                replaced_by: surface_feature_capture
                description: Removed; use surface_feature_capture, on or off.
              capture_sharp_features_only_during_snapping:
                removed: 2026-11-23
                replaced_by: surface_feature_capture
                description: "Removed; use surface_feature_capture: only_during_snapping."
              small_cluster_cleanup:
                description: >
                  Converts small clusters of elements of one phase into another phase after the decomposition: a
                  cluster is a set of elements of the phase connected through their faces.  Use it to remove
                  slivers and specks of a phase that the interfaces cut off.  Give either a map of conversions, all
                  with the same size, or a sequence of conversions, each with its own size.
                forms:
                  - type: map
                    keywords:
                      convert_small_clusters_of_phase_from_to:
                        type: sequence
                        items:
                          type: sequence
                          length: 2
                          items: {type: string}
                        description: >
                          The conversions, each [from_phase, to_phase]: clusters of from_phase with no more than
                          element_count_for_small_clusters elements become to_phase.
                      convert_all_but_the_largest_cluster_of_phase_from_to:
                        type: sequence
                        items:
                          type: sequence
                          length: 2
                          items: {type: string}
                        description: >
                          The conversions, each [from_phase, to_phase]: every cluster of from_phase but its largest
                          becomes to_phase.
                      element_count_for_small_clusters:
                        type: integer
                        minimum: 0
                        description: >
                          The largest number of elements in a cluster convert_small_clusters_of_phase_from_to
                          converts.
                    examples:
                      - |
                        cdfem_options:
                          small_cluster_cleanup:
                            element_count_for_small_clusters: 10
                            convert_small_clusters_of_phase_from_to: [[particle, binder], [binder, particle]]
                  - type: sequence
                    items:
                      type: map
                      keywords:
                        find_small_clusters_in_phase:
                          type: string
                          required: true
                          description: The phase whose small clusters are converted.
                        convert_small_clusters_to_phase:
                          type: string
                          required: true
                          description: The phase they become.
                        element_count_for_small_clusters:
                          type: integer
                          minimum: 0
                          required: true
                          description: The largest number of elements in a cluster that is converted.
                    examples:
                      - |
                        cdfem_options:
                          small_cluster_cleanup:
                            - find_small_clusters_in_phase: particle
                              convert_small_clusters_to_phase: binder
                              element_count_for_small_clusters: 10
          sharp_feature_angle:
            default: 135
            forms:
              - type: real
                minimum: 0
                exclusive_maximum: 180
              - type: enum
                values: ["off"]
            description: >
              The interior angle, in degrees, below which a surface is sharp, wherever sharp features are asked for: the
              faceted bounding surfaces' sharp_features, smoothing that respects sharp features, and snapping that
              preserves the background mesh's sharp features.  180 is flat, so a cube's edges (90 degrees) are sharp at the
              default.  The angle alone does not ask for sharp features.  0 or off turns off every feature found by angle,
              even where one is asked for; features from the topology, such as domain junctions, are kept.
          faceted_surface_features:
            description: >
              Which features the faceted bounding surfaces (facets, mesh_block_skin and mesh surfaces) have, to be captured
              as the cdfem_options' surface_feature_capture says.  on gives domain junctions and sharp features, off (the
              default) none; a map gives each, with those not given off.  A surface's facets must be connected
              (merge_coincident_vertices) to have features.
            forms:
              - type: boolean
              - type: map
                keywords:
                  domain_junctions:
                    type: boolean
                    default: "off"
                    description: >
                      The curves where two faceted bounding surfaces meet, and the corners where those curves meet, such as
                      where two labels of a microstructure mate.  The topology alone defines them, so they need no angle;
                      they need two or more connected faceted bounding surfaces that do not move.
                  sharp_features:
                    type: boolean
                    default: "off"
                    description: The edges and corners sharper than the region's sharp_feature_angle.
                  boundary_edges:
                    type: boolean
                    default: "off"
                    description: The open boundary edges of a surface that is not closed.
            examples:
              - |
                faceted_surface_features:
                  domain_junctions: on
                  sharp_features: on
          respect_sharp_features_where_faceted_domains_meet:
            removed: 2026-11-23
            replaced_by: faceted_surface_features
            description: Removed; use faceted_surface_features with domain_junctions.
          smooth_initial_mesh:
            description: >
              Smooths the mesh after the initial decomposition, to improve the quality of its worst elements: on for the
              defaults, or its options.  Interior nodes move freely; boundary_nodes says how the others move.
            forms:
              - type: boolean
              - type: map
                options: either
                keywords:
                  boundary_nodes:
                    type: enum
                    values: [fixed, slide_respecting_domain_junctions, slide_respecting_domain_junctions_and_sharp_features]
                    default: slide_respecting_domain_junctions
                    description: >
                      How the nodes on boundaries, sidesets, nodesets and interfaces move.  fixed: they do not move.
                      slide_respecting_domain_junctions: they slide within their surfaces and along their curves (from the
                      mesh's topology: the boundary, the sidesets, the interfaces, the curves where they meet, the open
                      edges), and corners do not move.  slide_respecting_domain_junctions_and_sharp_features: also respecting
                      the curves and corners sharper than the region's sharp_feature_angle.  Sliding nodes are not projected
                      back onto curved surfaces, which can change the phases' volumes slightly.
                  sharp_feature_angle:
                    removed: 2026-11-23
                    replaced_by: boundary_nodes
                    description: >
                      Removed; use the region's sharp_feature_angle with boundary_nodes:
                      slide_respecting_domain_junctions_and_sharp_features.
            examples:
              - |
                smooth_initial_mesh:
                  boundary_nodes: slide_respecting_domain_junctions_and_sharp_features
          initial_uniform_refinement_levels:
            type: integer
            minimum: 0
            default: 0
            description: Refines the whole mesh uniformly this many levels before anything else.
          level_set_refinement_levels:
            type: integer
            minimum: 0
            default: 0
            description: >
              Refines the elements crossed by an interface (or, with level_set_refinement_interval, the elements within that
              interval of distances of it) exactly this many levels before the mesh is decomposed: the same as giving
              interface_minimum_refinement_level and interface_maximum_refinement_level this value; ignored if a larger maximum
              is given.
          level_set_refinement_interval:
            type: sequence
            length: 2
            items: {type: real}
            description: >
              [lo, hi], with lo <= hi: refines the elements where a level set's value is between lo and hi (within that band of
              distances of its interface) instead of only those crossed by it, to level_set_refinement_levels levels.
            examples:
              - |
                level_set_refinement_interval: [-0.02, 0.05]
          interface_minimum_refinement_level:
            type: integer
            minimum: 0
            default: 0
            description: >
              Refines the elements crossed by an interface at least this many levels before the mesh is decomposed.  With
              interface_maximum_refinement_level, the elements are refined between the two levels, more where the interface
              curves more; without it, exactly this many levels.
          interface_maximum_refinement_level:
            type: integer
            minimum: 0
            default: the minimum level
            description: >
              Refines the elements crossed by an interface at most this many levels before the mesh is decomposed, at least
              interface_minimum_refinement_level.  Between the minimum and maximum levels, an element crossed by an interface
              is refined where the interface's error estimate is above its tolerance: interface_refinement_chordal_error_tolerance
              if given, else interface_refinement_curvature_tolerance if given, else
              interface_refinement_curvature_angle_tolerance.
            examples:
              - |
                regions:
                  - name: region1
                    finite_element_model: model1
                    interface_minimum_refinement_level: 1
                    interface_maximum_refinement_level: 3
          interface_refinement_curvature_angle_tolerance:
            type: real
            exclusive_minimum: 0
            default: 10
            description: >
              In degrees: refines an element crossed by an interface where the angle between the interface's normals across
              it is larger.  Smaller values refine more where the interface curves.  The default estimate.
          interface_refinement_curvature_tolerance:
            type: real
            minimum: 0
            default: 0, not used
            description: >
              Refines an element crossed by an interface where the interface's curvature times the element's size is
              larger.  Only for analytic surfaces (not level set fields or facets), and possibly expensive.
          interface_refinement_chordal_error_tolerance:
            type: real
            minimum: 0
            default: 0, not used
            description: >
              Refines an element crossed by an interface where the estimated distance between the interface and its facets
              (their chordal error, from the jump of the gradient) is larger.  A length, in the units of the mesh.
          perform_initial_refinement_near_interfaces:
            type: boolean
            default: "off"
            description: >
              Before refining the elements crossed by the interfaces, first refines the elements near them, so the refinement of
              the elements crossed by an interface finishes in fewer steps.
          nonconformal_adaptivity_target_element_count:
            type: integer
            minimum: 0
            description: >
              Refines toward this many elements in all, instead of refining every element crossed by an interface.  The elements
              refined first are those where the level sets' initial conditions are resolved worst (where, at the middle of an
              edge, the interpolated level set differs most from the exact signed distance), up to
              interface_maximum_refinement_level levels.
          post_adaptivity_uniform_refinement_levels:
            type: integer
            minimum: 0
            default: 0
            description: >
              Refines the whole mesh uniformly this many levels after the interface refinement and before the mesh is
              decomposed.  Not done in transient simulations.
          refinement_rebalance_interval:
            type: integer
            default: 2
            description: >
              Rebalances the mesh across the processors every this many steps of refinement, which keeps the work even when
              the refinement is concentrated.  0 or less never rebalances.
          postprocessors:
            type: sequence
            description: >
              Compares nodal fields with expressions of x, y, z and t, and reports the errors, as for verification against
              exact solutions.
            items:
              type: map
              keywords:
                field:
                  type: string
                  required: true
                  description: The name of the nodal field.
                expression:
                  type: string
                  required: true
                  description: The expected value, as an expression of x, y, z and t.
          output:
            type: map
            description: The results file of the region.
            examples:
              - |
                output:
                  database_name: results.e
                  nodal_variables: [D_LS]
            keywords:
              database_name:
                type: string
                required: true
                description: The name of the Exodus results file.
              title:
                type: string
                description: The title written to the file.
              compose_results:
                type: boolean
                default: "off"
                description: Writes one file for all processors instead of one per processor (needs parallel IO).
              output_frequency:
                type: integer
                minimum: 1
                default: at the stop time only
                description: Writes the results every this many steps.
              nodal_variables:
                type: sequence
                items: {type: string}
                description: The nodal fields written.
              element_variables:
                type: sequence
                items: {type: string}
                description: The element fields written.
          surface_shell_output:
            type: map
            description: >
              Writes the interfaces as shell elements to a file of their own, for viewing the surfaces themselves.
            keywords:
              database_name:
                type: string
                required: true
                description: The name of the Exodus file.
              output_frequency:
                type: integer
                minimum: 1
                default: 1
                description: Writes the shells every this many steps.
              surface_names:
                type: sequence
                items: {type: string}
                description: The surfaces written.
          use_32bit_ids:
            type: boolean
            default: "off"
            description: Uses 32-bit ids for the mesh's entities instead of 64-bit ones.  Cannot be combined with force_64bit_ids.
          force_64bit_ids:
            type: boolean
            default: on, unless use_32bit_ids
            description: Uses 64-bit ids for the mesh's entities.
)krino";
}

const InputReference & krino_input_reference()
{
  static const InputReference reference = InputReference::from_yaml(krino_input_reference_yaml());
  return reference;
}

}
