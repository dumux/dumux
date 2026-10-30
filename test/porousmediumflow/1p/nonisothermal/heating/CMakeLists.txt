# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input)

foreach(_scheme box pq1bubble pq2 pq3)
    if(_scheme STREQUAL "box")
        set(_typeTag OnePNIHeatingBox)
        set(_grid "Dune::YaspGrid<2>")
        set(_guard "")
    elseif(_scheme STREQUAL "pq1bubble")
        set(_typeTag OnePNIHeatingPQ1Bubble)
        set(_grid "Dune::ALUGrid<2,2,Dune::simplex,Dune::nonconforming>")
        set(_guard dune-alugrid_FOUND)
    elseif(_scheme STREQUAL "pq2")
        set(_typeTag OnePNIHeatingPQ2)
        set(_grid "Dune::YaspGrid<2>")
        set(_guard "")
    else()
        set(_typeTag OnePNIHeatingPQ3)
        set(_grid "Dune::YaspGrid<2>")
        set(_guard "")
    endif()

    dumux_add_test(NAME test_1pni_heating_${_scheme}
                   SOURCES main.cc
                   COMPILE_DEFINITIONS TYPETAG=${_typeTag} GRIDTYPE=${_grid}
                   CMAKE_GUARD ${_guard}
                   LABELS porousmediumflow 1p 1pni
                   COMMAND ./test_1pni_heating_${_scheme}
                   CMD_ARGS params.input)
endforeach()
