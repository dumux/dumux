# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES "params.input")

function(add_axisymmetric_momentum_test _name _typetag _l2order _h1order)
    set(_test test_ff_stokes_axisymmetric_momentum_${_name})
    dumux_add_test(NAME ${_test}
                   LABELS freeflow navierstokes
                   SOURCES main.cc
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

    dumux_add_test(NAME ${_test}_dilatation
                   TARGET ${_test}
                   LABELS freeflow navierstokes
                   CMAKE_GUARD HAVE_UMFPACK
                   COMMAND ${DUMUX_CONVERGENCETEST}
                   CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/${_test} params.input -Problem.Name ${_test}_dilatation -FreeFlow.EnableDilatationTerm true"
                            --levels 0 1 2
                            --level-args "-Grid.Refinement {}"
                            --errors ${_test}_dilatation-errors.csv
                            --check "L2(v) mean ${_l2order}"
                            --check "H1(v) mean ${_h1order}")
endfunction()

add_axisymmetric_momentum_test(pq1bubble AxisymmetricStokesPQ1Bubble 1.9 0.95)
add_axisymmetric_momentum_test(pq1bubblehybrid AxisymmetricStokesPQ1BubbleHybrid 1.9 0.95)
# the momentum balance of the vertex control volumes limits the L2 error of the hybrid scheme to second order
add_axisymmetric_momentum_test(pq2hybrid AxisymmetricStokesPQ2Hybrid 1.9 1.9)
add_axisymmetric_momentum_test(pq2fe AxisymmetricStokesPQ2FE 2.9 1.9)
