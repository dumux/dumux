# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input)

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_annulus_box
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_annulus_box params.input -Problem.Name test_hyperelastic_rotationalextrusion_annulus_box"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_hyperelastic_rotationalextrusion_annulus_box-errors.csv
                        --check "L2(u) mean 1.8")

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_annulus_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2HybridModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_annulus_pq2 params.input -Problem.Name test_hyperelastic_rotationalextrusion_annulus_pq2"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_hyperelastic_rotationalextrusion_annulus_pq2-errors.csv
                        --check "L2(u) mean 1.8")

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_annulus_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_annulus_pq2fe params.input -Problem.Name test_hyperelastic_rotationalextrusion_annulus_pq2fe"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_hyperelastic_rotationalextrusion_annulus_pq2fe-errors.csv
                        --check "L2(u) mean 2.8")

dumux_add_test(NAME test_elastic_rotationalextrusion_annulus_box
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_annulus_box params.input -Problem.Name test_elastic_rotationalextrusion_annulus_box"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_elastic_rotationalextrusion_annulus_box-errors.csv
                        --check "L2(u) mean 1.8")

dumux_add_test(NAME test_elastic_rotationalextrusion_annulus_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2HybridModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_annulus_pq2 params.input -Problem.Name test_elastic_rotationalextrusion_annulus_pq2"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_elastic_rotationalextrusion_annulus_pq2-errors.csv
                        --check "L2(u) mean 1.8")

dumux_add_test(NAME test_elastic_rotationalextrusion_annulus_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_annulus_pq2fe params.input -Problem.Name test_elastic_rotationalextrusion_annulus_pq2fe"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_elastic_rotationalextrusion_annulus_pq2fe-errors.csv
                        --check "L2(u) mean 2.8")

dumux_add_test(NAME test_hyperelastic_voliso_rotationalextrusion_annulus_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main_voliso.cc
               COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=PQ2HybridModel
               COMPILE_DEFINITIONS PRESSURE_DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_voliso_rotationalextrusion_annulus_pq2 params.input -Problem.Name test_hyperelastic_voliso_rotationalextrusion_annulus_pq2 -SpatialParams.PoissonRatio 0.49 -Problem.Pressure 0.1"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_hyperelastic_voliso_rotationalextrusion_annulus_pq2-errors.csv
                        --check "L2(u) mean 1.8"
                        --check "L2(p) mean 1.8")

dumux_add_test(NAME test_hyperelastic_voliso_rotationalextrusion_annulus_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main_voliso.cc
               COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=PQ2FEModel
               COMPILE_DEFINITIONS PRESSURE_DISCRETIZATION_MODEL=PQ1FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${DUMUX_CONVERGENCETEST}
               CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_voliso_rotationalextrusion_annulus_pq2fe params.input -Problem.Name test_hyperelastic_voliso_rotationalextrusion_annulus_pq2fe -SpatialParams.PoissonRatio 0.49 -Problem.Pressure 0.1"
                        --levels 2 4 8 16
                        --level-args "-Grid.Cells '{0} {0}'"
                        --errors test_hyperelastic_voliso_rotationalextrusion_annulus_pq2fe-errors.csv
                        --check "L2(u) mean 2.8"
                        --check "L2(p) mean 1.8")
