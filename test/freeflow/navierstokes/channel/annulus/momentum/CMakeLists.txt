# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input)
dumux_add_test(NAME test_ff_stokes_channel_annulus_momentum_diamond
               LABELS freeflow navierstokes
               SOURCES main.cc
               COMPILE_DEFINITIONS TYPETAG=AnnulusFlowDiamond
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_ff_stokes_channel_annulus_momentum_diamond params.input -Problem.Name test_ff_stokes_channel_annulus_momentum_diamond"
                        --levels 0 1 2
                        --level-args "-Grid.Refinement {}"
                        --errors test_ff_stokes_channel_annulus_momentum_diamond-errors.csv
                        --check "L2Abs(vx) mean 1.9"
                        --check "L2Abs(vy) mean 1.9")

dumux_add_test(NAME test_ff_stokes_channel_annulus_momentum_pq1bubble
               LABELS freeflow navierstokes
               SOURCES main.cc
               COMPILE_DEFINITIONS TYPETAG=AnnulusFlowPQ1Bubble
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_ff_stokes_channel_annulus_momentum_pq1bubble params.input -Problem.Name test_ff_stokes_channel_annulus_momentum_pq1bubble"
                        --levels 0 1 2
                        --level-args "-Grid.Refinement {}"
                        --errors test_ff_stokes_channel_annulus_momentum_pq1bubble-errors.csv
                        --check "L2Abs(vx) mean 1.9"
                        --check "L2Abs(vy) mean 1.9")

dumux_add_test(NAME test_ff_stokes_channel_annulus_momentum_diamond_unsymmetrized
               TARGET test_ff_stokes_channel_annulus_momentum_diamond
               LABELS freeflow navierstokes
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_ff_stokes_channel_annulus_momentum_diamond params.input -Problem.Name test_ff_stokes_channel_annulus_momentum_diamond_unsymmetrized -FreeFlow.EnableUnsymmetrizedVelocityGradient true"
                        --levels 0 1 2
                        --level-args "-Grid.Refinement {}"
                        --errors test_ff_stokes_channel_annulus_momentum_diamond_unsymmetrized-errors.csv
                        --check "L2Abs(vx) mean 1.9"
                        --check "L2Abs(vy) mean 1.9")

dumux_add_test(NAME test_ff_stokes_channel_annulus_momentum_pq1bubble_unsymmetrized
               TARGET test_ff_stokes_channel_annulus_momentum_pq1bubble
               LABELS freeflow navierstokes
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_ff_stokes_channel_annulus_momentum_pq1bubble params.input -Problem.Name test_ff_stokes_channel_annulus_momentum_pq1bubble_unsymmetrized -FreeFlow.EnableUnsymmetrizedVelocityGradient true"
                        --levels 0 1 2
                        --level-args "-Grid.Refinement {}"
                        --errors test_ff_stokes_channel_annulus_momentum_pq1bubble_unsymmetrized-errors.csv
                        --check "L2Abs(vx) mean 1.9"
                        --check "L2Abs(vy) mean 1.9")

dumux_add_test(NAME test_ff_stokes_channel_annulus_momentum_diamond_dilatation
               TARGET test_ff_stokes_channel_annulus_momentum_diamond
               LABELS freeflow navierstokes
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_ff_stokes_channel_annulus_momentum_diamond params.input -Problem.Name test_ff_stokes_channel_annulus_momentum_diamond_dilatation -Problem.ExpansionRate 1000 -FreeFlow.EnableDilatationTerm true"
                        --levels 0 1 2
                        --level-args "-Grid.Refinement {}"
                        --errors test_ff_stokes_channel_annulus_momentum_diamond_dilatation-errors.csv
                        --check "L2Abs(vx) mean 1.9"
                        --check "L2Abs(vy) mean 1.9")

dumux_add_test(NAME test_ff_stokes_channel_annulus_momentum_pq1bubble_dilatation
               TARGET test_ff_stokes_channel_annulus_momentum_pq1bubble
               LABELS freeflow navierstokes
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_ff_stokes_channel_annulus_momentum_pq1bubble params.input -Problem.Name test_ff_stokes_channel_annulus_momentum_pq1bubble_dilatation -Problem.ExpansionRate 1000 -FreeFlow.EnableDilatationTerm true"
                        --levels 0 1 2
                        --level-args "-Grid.Refinement {}"
                        --errors test_ff_stokes_channel_annulus_momentum_pq1bubble_dilatation-errors.csv
                        --check "L2Abs(vx) mean 1.9"
                        --check "L2Abs(vy) mean 1.9")

function(add_annulus_momentum_newinterface_test _name _typetag _l2order _h1order)
    set(_test test_ff_stokes_channel_annulus_momentum_newinterface_${_name})
    dumux_add_test(NAME ${_test}
                   LABELS freeflow navierstokes
                   SOURCES main_newinterface.cc
                   COMPILE_DEFINITIONS TYPETAG=${_typetag}
                   CMAKE_GUARD HAVE_UMFPACK
                   COMMAND ${DUMUX_CONVERGENCETEST}
                   CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/${_test} params.input -Problem.Name ${_test}"
                            --levels 0 1 2
                            --level-args "-Grid.Refinement {}"
                            --errors ${_test}-errors.csv
                            --check "L2(v) mean ${_l2order}"
                            --check "H1(v) mean ${_h1order}")

    dumux_add_test(NAME ${_test}_unsymmetrized
                   TARGET ${_test}
                   LABELS freeflow navierstokes
                   CMAKE_GUARD HAVE_UMFPACK
                   COMMAND ${DUMUX_CONVERGENCETEST}
                   CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/${_test} params.input -Problem.Name ${_test}_unsymmetrized -FreeFlow.EnableUnsymmetrizedVelocityGradient true"
                            --levels 0 1 2
                            --level-args "-Grid.Refinement {}"
                            --errors ${_test}_unsymmetrized-errors.csv
                            --check "L2(v) mean ${_l2order}"
                            --check "H1(v) mean ${_h1order}")
endfunction()

add_annulus_momentum_newinterface_test(pq1bubble AnnulusFlowPQ1Bubble 1.9 0.95)
# the momentum balance of the vertex control volumes limits the L2 error of the hybrid scheme to second order
add_annulus_momentum_newinterface_test(pq2hybrid AnnulusFlowPQ2Hybrid 1.9 1.9)
add_annulus_momentum_newinterface_test(pq2fe AnnulusFlowPQ2FE 2.9 1.9)
