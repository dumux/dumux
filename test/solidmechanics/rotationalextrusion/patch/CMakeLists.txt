# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input)

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_patch_box
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_patch_box
               CMD_ARGS params.input -Problem.Name test_hyperelastic_rotationalextrusion_patch_box)

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_patch_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2HybridModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_patch_pq2
               CMD_ARGS params.input -Problem.Name test_hyperelastic_rotationalextrusion_patch_pq2)

dumux_add_test(NAME test_hyperelastic_rotationalextrusion_patch_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Hyperelastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_rotationalextrusion_patch_pq2fe
               CMD_ARGS params.input -Problem.Name test_hyperelastic_rotationalextrusion_patch_pq2fe)

dumux_add_test(NAME test_elastic_rotationalextrusion_patch_box
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_patch_box
               CMD_ARGS params.input -Problem.Name test_elastic_rotationalextrusion_patch_box)

dumux_add_test(NAME test_elastic_rotationalextrusion_patch_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2HybridModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_patch_pq2
               CMD_ARGS params.input -Problem.Name test_elastic_rotationalextrusion_patch_pq2)

dumux_add_test(NAME test_elastic_rotationalextrusion_patch_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main.cc
               COMPILE_DEFINITIONS SOLID_MODEL=Elastic
               COMPILE_DEFINITIONS DISCRETIZATION_MODEL=PQ2FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_elastic_rotationalextrusion_patch_pq2fe
               CMD_ARGS params.input -Problem.Name test_elastic_rotationalextrusion_patch_pq2fe)

dumux_add_test(NAME test_hyperelastic_voliso_rotationalextrusion_patch_pq2
               LABELS solidmechanics rotationalextrusion
               SOURCES main_voliso.cc
               COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=PQ2HybridModel
               COMPILE_DEFINITIONS PRESSURE_DISCRETIZATION_MODEL=BoxModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_voliso_rotationalextrusion_patch_pq2
               CMD_ARGS params.input -Problem.Name test_hyperelastic_voliso_rotationalextrusion_patch_pq2)

dumux_add_test(NAME test_hyperelastic_voliso_rotationalextrusion_patch_pq2fe
               LABELS solidmechanics rotationalextrusion
               SOURCES main_voliso.cc
               COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=PQ2FEModel
               COMPILE_DEFINITIONS PRESSURE_DISCRETIZATION_MODEL=PQ1FEModel
               CMAKE_GUARD HAVE_UMFPACK
               COMMAND ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_voliso_rotationalextrusion_patch_pq2fe
               CMD_ARGS params.input -Problem.Name test_hyperelastic_voliso_rotationalextrusion_patch_pq2fe)
