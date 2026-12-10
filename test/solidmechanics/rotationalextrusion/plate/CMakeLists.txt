# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input)

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_plate_box
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_plate_box
               CMD_ARGS params.input -Problem.Name test_hyperelastic_rotationalextrusion_plate_box -Grid.Cells "320 16")

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_plate_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2HybridModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_plate_pq2
               CMD_ARGS params.input -Problem.Name test_hyperelastic_rotationalextrusion_plate_pq2 -Grid.Cells "160 16")

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_plate_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_plate_pq2fe params.input -Problem.Name test_hyperelastic_rotationalextrusion_plate_pq2fe"
                        --levels "0.1 6.4" "0.05 0.8" "0.025 0.1" "0.0125 0.0125"
                        --level-args "-Grid.LowerLeft '0 -{0}' -Grid.UpperRight '1 {0}' -Problem.Force {1}"
                        --errors test_hyperelastic_rotationalextrusion_plate_pq2fe-errors.csv
                        --check "w0_deviation all 0.9 1.1"
                        --check "profile_error all 0.9 1.2")

dumux_add_test(NAME test_elastic_rotationalextrusion_plate_box
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_plate_box
               CMD_ARGS params.input -Problem.Name test_elastic_rotationalextrusion_plate_box -Grid.Cells "320 16")

dumux_add_test(NAME test_elastic_rotationalextrusion_plate_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2HybridModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_plate_pq2
               CMD_ARGS params.input -Problem.Name test_elastic_rotationalextrusion_plate_pq2 -Grid.Cells "160 16")

dumux_add_test(NAME test_elastic_rotationalextrusion_plate_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_plate_pq2fe params.input -Problem.Name test_elastic_rotationalextrusion_plate_pq2fe"
                        --levels "0.1 6.4" "0.05 0.8" "0.025 0.1" "0.0125 0.0125"
                        --level-args "-Grid.LowerLeft '0 -{0}' -Grid.UpperRight '1 {0}' -Problem.Force {1}"
                        --errors test_elastic_rotationalextrusion_plate_pq2fe-errors.csv
                        --check "w0_deviation all 0.9 1.1"
                        --check "profile_error all 0.9 1.2")
