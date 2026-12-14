# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

# link the mesh and the parameter file
dune_symlink_to_source_files(FILES params.input dap8_rootsys.dgf dap8_twoplants.dgf)

# Test corresponding to benchmark C1.2a (constant root params) from Schnepf et al (2020) https://doi.org/10.3389/fpls.2020.00316
# using the numerical method described in Koch et al (2022) https://doi.org/10.1016/j.jcp.2021.110823
dumux_add_test(NAME test_root_soil_benchmark_kernel_c12a
               SOURCES main.cc
               LABELS multidomain multidomain_embedded 1p richards
               TIMEOUT 1500
               CMAKE_GUARD dune-foamgrid_FOUND
               COMMAND ${DUMUX_RUNTEST}
               CMD_ARGS --script fuzzyData
                        --delimiter " "
                        --files ${CMAKE_SOURCE_DIR}/test/references/test_root_soil_benchmark_kernel_c12a-reference.dat
                                ${CMAKE_CURRENT_BINARY_DIR}/c12a_actualtranspiration.out
                        --command "${CMAKE_CURRENT_BINARY_DIR}/test_root_soil_benchmark_kernel_c12a -Root.SpatialParams.Scenario C12a -Output.GnuplotOutputFilenamePrefix c12a_"
)

# Test corresponding to benchmark C1.2b (age-dependent root params) from Schnepf et al (2020) https://doi.org/10.3389/fpls.2020.00316
# using the numerical method described in Koch et al (2022) https://doi.org/10.1016/j.jcp.2021.110823
dumux_add_test(NAME test_root_soil_benchmark_kernel_c12b
               TARGET test_root_soil_benchmark_kernel_c12a
               LABELS multidomain multidomain_embedded 1p richards
               TIMEOUT 1500
               CMAKE_GUARD dune-foamgrid_FOUND
               COMMAND ${DUMUX_RUNTEST}
               CMD_ARGS --script fuzzyData
                        --delimiter " "
                        --files ${CMAKE_SOURCE_DIR}/test/references/test_root_soil_benchmark_kernel_c12b-reference.dat
                                ${CMAKE_CURRENT_BINARY_DIR}/c12b_actualtranspiration.out
                        --command "${CMAKE_CURRENT_BINARY_DIR}/test_root_soil_benchmark_kernel_c12a -Root.SpatialParams.Scenario C12b -Output.GnuplotOutputFilenamePrefix c12b_"
)

dumux_add_test(NAME test_root_soil_benchmark_kernel_parallel
               SOURCES main_parallel.cc
               LABELS multidomain multidomain_embedded 1p richards parallel
               COMPILE_DEFINITIONS LOWDIMTYPETAG=LowDimCCDistributed
               CMAKE_GUARD "( dune-foamgrid_FOUND AND MPI_FOUND )"
               MPI_RANKS 1 2 4
               TIMEOUT 1200
               CMD_ARGS params.input -Root.Grid.Refinement 0 -Test.RootRefinement 1 -Root.Partition Soil)

dumux_add_test(NAME test_root_soil_benchmark_kernel_parallel_bisection
               TARGET test_root_soil_benchmark_kernel_parallel
               LABELS multidomain multidomain_embedded 1p richards parallel
               CMAKE_GUARD "( dune-foamgrid_FOUND AND MPI_FOUND )"
               MPI_RANKS 2 4
               TIMEOUT 1200
               CMD_ARGS params.input -Root.Grid.Refinement 0 -Test.RootRefinement 1 -Root.Partition Bisection)

dumux_add_test(NAME test_root_soil_benchmark_kernel_parallel_twoplants
               TARGET test_root_soil_benchmark_kernel_parallel
               LABELS multidomain multidomain_embedded 1p richards parallel
               CMAKE_GUARD "( dune-foamgrid_FOUND AND MPI_FOUND )"
               MPI_RANKS 1 2 4
               TIMEOUT 1200
               CMD_ARGS params.input -Root.Grid.File dap8_twoplants.dgf -Root.Grid.Refinement 0 -Test.RootRefinement 1
                        -Root.Partition Soil -Soil.Grid.UpperRight "0.12 0.04 0" -Soil.Grid.Cells "32 16 30"
                        -Test.PlantSplitX 0.04 -Test.NumPlants 2)
