# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_subdirectory(cellcentered)
add_subdirectory(facecentered)
add_subdirectory(box)
add_subdirectory(pq1bubble)
add_subdirectory(pq2)
add_subdirectory(pq3)
add_subdirectory(projection)
add_subdirectory(rotationsymmetry)
dune_symlink_to_source_files(FILES "params_walldistance.input")

dumux_add_test(NAME test_scvfnormal_surface
               LABELS unit discretization
               SOURCES test_scvfnormal_surface.cc
               CMAKE_GUARD dune-foamgrid_FOUND)

dumux_add_test(NAME test_facequadrature_closure
               LABELS unit discretization
               SOURCES test_facequadrature_closure.cc
               CMAKE_GUARD dune-uggrid_FOUND)

dumux_add_test(NAME test_hybridcvfe_line
               LABELS unit discretization
               SOURCES test_hybridcvfe_line.cc
               CMAKE_GUARD dune-foamgrid_FOUND)

dumux_add_test(NAME test_interpolate
               LABELS unit discretization
               SOURCES test_interpolate.cc)

dumux_add_test(NAME test_defaultgridvariables
               LABELS unit discretization
               SOURCES test_defaultgridvariables.cc)

dumux_add_test(NAME test_elementvariables_ipdatacache
               LABELS unit discretization
               SOURCES test_elementvariables_ipdatacache.cc)

dumux_add_test(NAME test_dirichletconstraints
               LABELS unit discretization
               SOURCES test_dirichletconstraints.cc)

dumux_add_test(NAME test_periodicdofmap
               LABELS unit discretization
               SOURCES test_periodicdofmap.cc
               CMAKE_GUARD dune-spgrid_FOUND)

dumux_add_test(NAME test_facetgridmapper
               LABELS unit
               SOURCES test_facetgridmapper.cc
               CMAKE_GUARD "( dune-foamgrid_FOUND AND dune-alugrid_FOUND AND dune-alugrid_VERSION VERSION_GREATER 2.10 )")

dumux_add_test_target(NAME test_walldistance
                      SOURCES test_walldistance.cc)

dumux_add_test(NAME test_walldistance_2dcube
               TARGET test_walldistance
               LABELS unit
               COMMAND ${DUMUX_RUNTEST}
               CMD_ARGS --script fuzzy --ignore "wallElementIndex"
                        --command "${CMAKE_CURRENT_BINARY_DIR}/test_walldistance params_walldistance.input -TestCase 2DCube"
                        --files ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_2dcube_box_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_2dcube_box_element.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_2dcube_box_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_2dcube_box_vertex.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_2dcube_cctpfa_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_2dcube_cctpfa_element.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_2dcube_cctpfa_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_2dcube_cctpfa_vertex.vtu
                        --relative 1e-6)

dumux_add_test(NAME test_walldistance_3dcube
               TARGET test_walldistance
               LABELS unit
               COMMAND ${DUMUX_RUNTEST}
               CMD_ARGS --script fuzzy --ignore "wallElementIndex"
                        --command "${CMAKE_CURRENT_BINARY_DIR}/test_walldistance params_walldistance.input -TestCase 3DCube"
                        --files ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_box_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dcube_box_element.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_box_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dcube_box_vertex.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_cctpfa_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dcube_cctpfa_element.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_cctpfa_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dcube_cctpfa_vertex.vtu
                        --relative 1e-6)

dumux_add_test(NAME test_walldistance_3dcube_parallel
               TARGET test_walldistance
               LABELS unit
               CMAKE_GUARD MPI_FOUND
               MPI_RANKS 2
               TIMEOUT 1200
               COMMAND ${DUMUX_RUNTEST}
               CMD_ARGS --script fuzzy --ignore "wallElementIndex"
                        --command "${CMAKE_CURRENT_BINARY_DIR}/test_walldistance params_walldistance.input -TestCase 3DCube"
                        --files ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_box_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/s0002-result_aabb_tree_3dcube_box_element.pvtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_box_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/s0002-result_aabb_tree_3dcube_box_vertex.pvtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_cctpfa_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/s0002-result_aabb_tree_3dcube_cctpfa_element.pvtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dcube_cctpfa_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/s0002-result_aabb_tree_3dcube_cctpfa_vertex.pvtu
                        --relative 1e-6)

dune_symlink_to_source_files(FILES heart.msh) # grid file
dumux_add_test(NAME test_walldistance_3dheart
               TARGET test_walldistance
               LABELS unit
               CMAKE_GUARD dune-alugrid_FOUND
               COMMAND ${DUMUX_RUNTEST}
               CMD_ARGS --script fuzzy --ignore "wallElementIndex"
                        --command "${CMAKE_CURRENT_BINARY_DIR}/test_walldistance params_walldistance.input -TestCase 3DMesh"
                        --files ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dmesh_box_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dmesh_box_element.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dmesh_box_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dmesh_box_vertex.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dmesh_cctpfa_element-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dmesh_cctpfa_element.vtu
                                ${CMAKE_SOURCE_DIR}/test/references/test_walldistance_3dmesh_cctpfa_vertex-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/result_aabb_tree_3dmesh_cctpfa_vertex.vtu
                        --relative 1e-6)
