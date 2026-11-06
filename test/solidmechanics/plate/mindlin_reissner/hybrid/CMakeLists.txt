# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input run_hybrid_plate.py)

dumux_add_test(NAME test_mindlin_reissner_hybrid_plate_p1
              LABELS solidmechanics plate
              SOURCES main.cc
              COMPILE_DEFINITIONS MR_HYBRID_ORDER=1
              CMAKE_GUARD "( dune-foamgrid_FOUND AND HAVE_UMFPACK )"
              COMMAND ${CMAKE_CURRENT_BINARY_DIR}/run_hybrid_plate.py
              CMD_ARGS test_mindlin_reissner_hybrid_plate_p1 manufactured --min-order 1.9
                       --cells 8 16 32 --thickness 0.1 1e-6 --max-spread 1.05)

dumux_add_test(NAME test_mindlin_reissner_hybrid_plate_p3
              LABELS solidmechanics plate
              SOURCES main.cc
              COMPILE_DEFINITIONS MR_HYBRID_ORDER=3
              CMAKE_GUARD "( dune-foamgrid_FOUND AND HAVE_UMFPACK )"
              COMMAND ${CMAKE_CURRENT_BINARY_DIR}/run_hybrid_plate.py
              CMD_ARGS test_mindlin_reissner_hybrid_plate_p3 manufactured --min-order 3.5
                       --cells 4 8 16 --thickness 0.1 1e-6 --max-spread 1.05)

dumux_add_test(NAME test_kirchhoff_love_hybrid_plate_p3_square
              TARGET test_mindlin_reissner_hybrid_plate_p3
              LABELS solidmechanics plate
              CMAKE_GUARD "( dune-foamgrid_FOUND AND HAVE_UMFPACK )"
              COMMAND ${CMAKE_CURRENT_BINARY_DIR}/run_hybrid_plate.py
              CMD_ARGS test_mindlin_reissner_hybrid_plate_p3 square --min-order 3.5
                       --cells 4 8 16 --thickness 0.05 --kirchhoff-love)

dumux_add_test(NAME test_mindlin_reissner_hybrid_plate_p1_potentials
              TARGET test_mindlin_reissner_hybrid_plate_p1
              LABELS solidmechanics plate
              CMAKE_GUARD "( dune-foamgrid_FOUND AND HAVE_UMFPACK )"
              COMMAND ${CMAKE_CURRENT_BINARY_DIR}/run_hybrid_plate.py
              CMD_ARGS test_mindlin_reissner_hybrid_plate_p1 potentials --min-order 1.9
                       --cells 8 16 32 --thickness 0.3 1e-6)

dumux_add_test(NAME test_mindlin_reissner_hybrid_plate_p3_potentials
              TARGET test_mindlin_reissner_hybrid_plate_p3
              LABELS solidmechanics plate
              CMAKE_GUARD "( dune-foamgrid_FOUND AND HAVE_UMFPACK )"
              COMMAND ${CMAKE_CURRENT_BINARY_DIR}/run_hybrid_plate.py
              CMD_ARGS test_mindlin_reissner_hybrid_plate_p3 potentials --min-order 3.5
                       --cells 4 8 16 --thickness 0.3 1e-6)
