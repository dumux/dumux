# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES "params.input")

dumux_add_test(NAME test_1p_convergence_idealgas_pq1bubble
               SOURCES main.cc
               CMAKE_GUARD dune-uggrid_FOUND
               COMPILE_DEFINITIONS TYPETAG=OnePIdealGasPQ1Bubble
               LABELS porousmediumflow 1p
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_1p_convergence_idealgas_pq1bubble params.input -Problem.Name test_1p_convergence_idealgas_pq1bubble"
                        --levels 16 32 64 128
                        --level-args "-Grid.Cells {}"
                        --errors test_1p_convergence_idealgas_pq1bubble-errors.csv
                        --check "L2(p) mean 1.8"
                        --check "L2(p_b) mean 1.8")

dumux_add_test(NAME test_1p_convergence_idealgas_pq1bubble_variables
               SOURCES main.cc
               CMAKE_GUARD dune-uggrid_FOUND
               COMPILE_DEFINITIONS TYPETAG=OnePIdealGasPQ1BubbleNewInterface
               LABELS porousmediumflow 1p
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_1p_convergence_idealgas_pq1bubble_variables params.input -Problem.Name test_1p_convergence_idealgas_pq1bubble_variables"
                        --levels 16 32 64 128
                        --level-args "-Grid.Cells {}"
                        --errors test_1p_convergence_idealgas_pq1bubble_variables-errors.csv
                        --check "L2(p) mean 1.8"
                        --check "L2(p_b) mean 1.8")
