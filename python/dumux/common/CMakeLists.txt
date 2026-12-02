# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_python_targets(common
  __init__
  boundarytypes
  fvproblem
  fvspatialparams
  properties
  validation
)

# currently the Python bindings only work with
# serial dumux code
dune_add_pybind11_module(
  NAME _common
  COMPILE_DEFINITIONS DUMUX_MULTITHREADING_BACKEND=Serial
)

target_link_libraries(_common PUBLIC Dune::Common Dune::Grid Dumux::Dumux)

if(SKBUILD)
  install(TARGETS _common LIBRARY DESTINATION ${DUMUX_PYTHON_PACKAGE_INSTALL_DIR}/common)
endif()

# libdumux is installed into the lib directory of the environment, which contains site-packages
if(DEFINED SKBUILD_PLATLIB_DIR)
  if(APPLE)
    set_target_properties(_common PROPERTIES INSTALL_RPATH "@loader_path/../../../..")
  else()
    set_target_properties(_common PROPERTIES INSTALL_RPATH "$ORIGIN/../../../..")
  endif()
endif()
