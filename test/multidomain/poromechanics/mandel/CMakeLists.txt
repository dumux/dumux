# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input plot_results.py)

dumux_add_test(NAME test_md_mandel
              LABELS multidomain poromechanics 1p poroelastic
              SOURCES main.cc
              CMAKE_GUARD HAVE_UMFPACK
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/test/references/test_md_mandel_flow-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_flow-00002.vtu
                               ${CMAKE_SOURCE_DIR}/test/references/test_md_mandel_mech-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_mech-00002.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel params.input
                                  -TimeLoop.TEnd 50 -Vtk.OutputName test_md_mandel")

dumux_add_test(NAME test_md_mandel_compressible_grains
              LABELS multidomain poromechanics 1p poroelastic
              TARGET test_md_mandel
              CMAKE_GUARD HAVE_UMFPACK
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/test/references/test_md_mandel_compressible_grains_flow-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_compressible_grains_flow-00002.vtu
                               ${CMAKE_SOURCE_DIR}/test/references/test_md_mandel_compressible_grains_mech-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_compressible_grains_mech-00002.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel params.input
                                  -TimeLoop.TEnd 50 -Problem.BiotCoefficient 0.7 -Problem.FluidBulkModulus 2.2e9
                                  -Vtk.OutputName test_md_mandel_compressible_grains")

dumux_add_test(NAME test_md_mandel_inertia
              LABELS multidomain poromechanics 1p poroelastic
              SOURCES main.cc
              COMPILE_DEFINITIONS MANDEL_ENABLE_INERTIA=1
              CMAKE_GUARD HAVE_UMFPACK
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/test/references/test_md_mandel_inertia_flow-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_inertia_flow-00002.vtu
                               ${CMAKE_SOURCE_DIR}/test/references/test_md_mandel_inertia_mech-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_inertia_mech-00002.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel_inertia params.input
                                  -TimeLoop.TEnd 50 -TimeLoop.SpectralRadius 0.5 -Vtk.OutputName test_md_mandel_inertia")

dumux_add_test(NAME test_md_mandel_convergence
              LABELS multidomain poromechanics 1p poroelastic
              TARGET test_md_mandel
              CMAKE_GUARD HAVE_UMFPACK
              COMMAND ${DUMUX_CONVERGENCETEST}
              CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_md_mandel params.input -Grid.Cells '20 2' -TimeLoop.Scheme DIRK3 -TimeLoop.TEnd 1000 -TimeLoop.CheckPoints 1000 -Vtk.OutputName test_md_mandel_convergence"
                       --levels 0 1 2
                       --level-args "-Grid.Refinement {}"
                       --errors test_md_mandel_convergence-errors.csv
                       --check "L2(p) mean 1.9"
                       --check "L2(ux) mean 1.9")

dumux_add_test(NAME test_md_mandel_analytical_solution
              LABELS multidomain poromechanics 1p poroelastic
              SOURCES test_analyticalsolution.cc
              CMD_ARGS ${CMAKE_CURRENT_SOURCE_DIR}/params.input)
