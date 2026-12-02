# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES "params.input")

dumux_add_test(NAME test_tracer_convergence_pq1bubble_central
               SOURCES main.cc
               CMAKE_GUARD dune-uggrid_FOUND
               COMPILE_DEFINITIONS TYPETAG=TracerConvergencePQ1Bubble
               LABELS porousmediumflow tracer
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_tracer_convergence_pq1bubble_central params.input -Flux.UpwindWeight 0.5 -Problem.Name test_tracer_convergence_pq1bubble_central"
                        --levels 16 32 64 128
                        --level-args "-Grid.Cells {}"
                        --errors test_tracer_convergence_pq1bubble_central-errors.csv
                        --check "L2(x) mean 0.9"
                        --check "L2(x_b) mean 0.9")

dumux_add_test(NAME test_tracer_convergence_pq1bubble_upwind
               TARGET test_tracer_convergence_pq1bubble_central
               CMAKE_GUARD dune-uggrid_FOUND
               LABELS porousmediumflow tracer
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_tracer_convergence_pq1bubble_central params.input -Flux.UpwindWeight 1.0 -Problem.Name test_tracer_convergence_pq1bubble_upwind"
                        --levels 16 32 64 128
                        --level-args "-Grid.Cells {}"
                        --errors test_tracer_convergence_pq1bubble_upwind-errors.csv
                        --check "L2(x) mean 0.7"
                        --check "L2(x_b) mean 0.7")
