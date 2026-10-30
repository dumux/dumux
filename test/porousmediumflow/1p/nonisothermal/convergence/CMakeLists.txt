# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES params.input convergencetest.py)

foreach(_scheme box pq1bubble pq2 pq3)
    if(_scheme STREQUAL "box")
        set(_typeTag OnePNIConvergenceBox)
        set(_grid "Dune::YaspGrid<2>")
        set(_rate 2)
        set(_guard HAVE_UMFPACK)
    elseif(_scheme STREQUAL "pq1bubble")
        set(_typeTag OnePNIConvergencePQ1Bubble)
        set(_grid "Dune::ALUGrid<2,2,Dune::simplex,Dune::nonconforming>")
        set(_rate 2)
        set(_guard "( HAVE_UMFPACK AND dune-alugrid_FOUND )")
    elseif(_scheme STREQUAL "pq2")
        set(_typeTag OnePNIConvergencePQ2)
        set(_grid "Dune::YaspGrid<2>")
        set(_rate 2)
        set(_guard HAVE_UMFPACK)
    else()
        set(_typeTag OnePNIConvergencePQ3)
        set(_grid "Dune::YaspGrid<2>")
        set(_rate 4)
        set(_guard HAVE_UMFPACK)
    endif()

    dumux_add_test(NAME test_1pni_convergence_${_scheme}
                   SOURCES main.cc
                   COMPILE_DEFINITIONS TYPETAG=${_typeTag} GRIDTYPE=${_grid}
                   CMAKE_GUARD ${_guard}
                   COMPILE_ONLY)

    dumux_add_test(NAME test_1pni_convergence_conduction_${_scheme}
                   TARGET test_1pni_convergence_${_scheme}
                   CMAKE_GUARD ${_guard}
                   LABELS porousmediumflow 1p 1pni
                   COMMAND ./convergencetest.py
                   CMD_ARGS test_1pni_convergence_${_scheme} test_1pni_convergence_conduction_${_scheme}
                            --expected-rate ${_rate}
                            params.input -Problem.PotentialGradient "0.0 0.0")

    dumux_add_test(NAME test_1pni_convergence_convection_${_scheme}
                   TARGET test_1pni_convergence_${_scheme}
                   CMAKE_GUARD ${_guard}
                   LABELS porousmediumflow 1p 1pni
                   COMMAND ./convergencetest.py
                   CMD_ARGS test_1pni_convergence_${_scheme} test_1pni_convergence_convection_${_scheme}
                            --expected-rate 2
                            params.input -Problem.PotentialGradient "-1.0 -0.5")

    dumux_add_test(NAME test_1pni_convergence_gravity_${_scheme}
                   TARGET test_1pni_convergence_${_scheme}
                   CMAKE_GUARD ${_guard}
                   LABELS porousmediumflow 1p 1pni
                   COMMAND ./convergencetest.py
                   CMD_ARGS test_1pni_convergence_${_scheme} test_1pni_convergence_gravity_${_scheme}
                            --expected-rate 2 --same-errors-without-gravity
                            params.input -Problem.EnableGravity true -Problem.PotentialGradient "-1.0 -0.5")
endforeach()
