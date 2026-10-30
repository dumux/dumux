# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

# main.cc and spatialparams.hh in this folder are shared by the conduction and convection tests
add_subdirectory(conduction)
add_subdirectory(convection)
add_subdirectory(convergence)
add_subdirectory(heating)
add_subdirectory(layered)
add_subdirectory(simple)
