# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES "params.input")
dumux_add_test(
    NAME test_hyperelastic_box
    LABELS solidmechanics elastic
    SOURCES main.cc
    COMMAND ${DUMUX_RUNTEST}
    CMD_ARGS  --script fuzzy
              --files ${CMAKE_SOURCE_DIR}/test/references/test_hyperelastic_box-reference.vtu
                      ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_box-00001.vtu
              --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_box params.input"
)
dumux_add_test(
    NAME test_hyperelastic_box_gridformat_io
    LABELS solidmechanics elastic
    CMAKE_GUARD DUMUX_HAVE_GRIDFORMAT
    COMPILE_DEFINITIONS USE_GRIDFORMAT=1
    SOURCES main.cc
    COMMAND ${DUMUX_RUNTEST}
    CMD_ARGS  --script fuzzy
              --files ${CMAKE_SOURCE_DIR}/test/references/test_hyperelastic_box-reference.vtu
                      ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_box_gridformat_io-00001.vtu
              --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_box_gridformat_io params.input -Problem.Name test_hyperelastic_box_gridformat_io"
)

dumux_add_test(
    NAME test_hyperelastic_box_jacobianreuse
    TARGET test_hyperelastic_box
    LABELS solidmechanics elastic
    COMMAND ${DUMUX_RUNTEST}
    CMD_ARGS  --script fuzzy
              --files ${CMAKE_SOURCE_DIR}/test/references/test_hyperelastic_box-reference.vtu
                      ${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_box_jacobianreuse-00001.vtu
              --command "${CMAKE_CURRENT_BINARY_DIR}/test_hyperelastic_box params.input -Problem.Name test_hyperelastic_box_jacobianreuse -Newton.EnableJacobianReuse true"
)

add_subdirectory(dynamic_manufactured_solution)

dumux_add_test(
    NAME test_hyperelastic_inertia_box
    LABELS geomechanics elastic timestepping
    SOURCES main_inertia.cc
    CMD_ARGS params.input -Grid.Cells "6 4 4" -SpatialParams.SolidDensity 2.0
)

dumux_add_test(
    NAME test_hyperelastic_inertia_firstorderstepper_fails
    LABELS geomechanics elastic timestepping
    SOURCES main_inertia.cc
    COMPILE_DEFINITIONS CHECK_FIRST_ORDER_STEPPER_REJECTION=1
    EXPECT_COMPILE_FAIL
)
