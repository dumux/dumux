# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

# additional macros
include(AddInputFileLinks)
include(DumuxDoxygen)
include(DumuxTestMacros)

find_package(Gnuplot QUIET)
set(DUMUX_HAVE_GNUPLOT ${GNUPLOT_FOUND})
find_package(Gstat QUIET)
find_package(Gmsh QUIET)
find_package(PTScotch QUIET)
# CGAL's configuration resets the policies and looks for Boost with the module that CMP0167 removes
set(CMAKE_POLICY_DEFAULT_CMP0167 NEW)
# CGAL requires GMP and MPFR through the first matching find module in CMAKE_MODULE_PATH, which would be
# the one of DUNE, and DUNE's FindMPFR also requires the C++ bindings mpreal that CGAL does not use
set(_dumux_module_path ${CMAKE_MODULE_PATH})
set(CMAKE_MODULE_PATH "")
find_package(CGAL QUIET)
set(CMAKE_MODULE_PATH ${_dumux_module_path})
unset(_dumux_module_path)
unset(CMAKE_POLICY_DEFAULT_CMP0167)
include(AddPTScotchFlags)
