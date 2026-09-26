# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input params_submanager.input)

dumux_add_test(NAME test_kirchhoff_love_plate
              THREADS 4
              LABELS solidmechanics plate
              SOURCES main.cc
              CMAKE_GUARD "( dune-foamgrid_FOUND AND Gmsh_FOUND )"
              COMMAND ${DUMUX_CONVERGENCETEST}
              CMD_ARGS --command "${CMAKE_CURRENT_BINARY_DIR}/test_kirchhoff_love_plate params.input"
                       --levels 0.25 0.125 0.0625
                       --level-args "-Grid.File ../disk_{}.msh"
                       --errors test_kirchhoff_love_plate-errors.csv
                       --check "L2Rel(w) mean 1.8 2.2")

if(Gmsh_FOUND)
  add_dependencies(test_kirchhoff_love_plate test_plate_disk_meshes)
endif()

dumux_add_test(NAME test_kirchhoff_love_plate_submanager
              LABELS solidmechanics plate
              SOURCES test_submanager.cc
              CMAKE_GUARD dune-foamgrid_FOUND)

dumux_add_test(NAME test_kirchhoff_love_plate_quadrature
              LABELS solidmechanics plate
              SOURCES main.cc
              COMPILE_DEFINITIONS SCVF_QUADRATURE_ORDER=3
              CMAKE_GUARD "( dune-foamgrid_FOUND AND Gmsh_FOUND )"
              COMMAND ../convergencetest.py
              CMD_ARGS test_kirchhoff_love_plate_quadrature)

set_tests_properties(test_kirchhoff_love_plate test_kirchhoff_love_plate_quadrature
                     PROPERTIES RESOURCE_LOCK kirchhoff_love_plate_mesh)

add_subdirectory(annulus)
add_subdirectory(annulus_clamped)
add_subdirectory(free_corner)
add_subdirectory(navier_square)
