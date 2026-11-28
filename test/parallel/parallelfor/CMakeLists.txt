# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dumux_add_test(NAME test_parallelfor_serial
               SOURCES test_parallelfor.cc
               COMPILE_DEFINITIONS DUMUX_MULTITHREADING_BACKEND=Serial
               LABELS unit parallel)

dumux_add_test(NAME test_parallelfor_tbb
               SOURCES test_parallelfor.cc
               COMPILE_DEFINITIONS DUMUX_MULTITHREADING_BACKEND=TBB
               CMAKE_GUARD TBB_FOUND
               LABELS unit parallel)

dumux_add_test(NAME test_parallelfor_openmp
               SOURCES test_parallelfor.cc
               COMPILE_DEFINITIONS DUMUX_MULTITHREADING_BACKEND=OpenMP
               CMAKE_GUARD OpenMP_FOUND
               LABELS unit parallel)

dumux_add_test(NAME test_parallelfor_kokkos
               SOURCES test_parallelfor.cc
               COMPILE_DEFINITIONS DUMUX_MULTITHREADING_BACKEND=Kokkos
               CMAKE_GUARD Kokkos_FOUND
               LABELS unit parallel)

dumux_add_test(NAME test_parallelfor_cpp
               SOURCES test_parallelfor.cc
               COMPILE_DEFINITIONS DUMUX_MULTITHREADING_BACKEND=Cpp
               CMAKE_GUARD DUMUX_HAVE_CPP_PARALLEL_ALGORITHMS
               LABELS unit parallel)
