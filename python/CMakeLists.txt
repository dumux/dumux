# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

# scikit-build-core installs the package into the platlib directory of the wheel, classic
# scikit-build maps python/ to it
if(DEFINED SKBUILD_PLATLIB_DIR)
  set(DUMUX_PYTHON_PACKAGE_INSTALL_DIR ${SKBUILD_PLATLIB_DIR}/dumux)
else()
  set(DUMUX_PYTHON_PACKAGE_INSTALL_DIR python/dumux)
endif()

add_subdirectory(dumux)

# link properties.hh needed by the Python bindings
# to determine the list of properties
# create copy for Windows and symlink otherwise
if(${CMAKE_SYSTEM_NAME} STREQUAL "Windows")
  execute_process(COMMAND ${CMAKE_COMMAND} "-E" "copy" "${CMAKE_SOURCE_DIR}/dumux/common/properties.hh" "${CMAKE_CURRENT_BINARY_DIR}/properties.hh")
else()
  execute_process(COMMAND ${CMAKE_COMMAND} "-E" "create_symlink" "${CMAKE_SOURCE_DIR}/dumux/common/properties.hh" "${CMAKE_CURRENT_BINARY_DIR}/properties.hh")
endif()

dune_python_configure_bindings(
  PATH "."
  PACKAGENAME dumux
  CMAKE_METADATA_FLAGS DUNE_OPTS_FILE
)

if(DEFINED SKBUILD_PLATLIB_DIR)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/dumux/data/dumux.cmake
                ${PROJECT_SOURCE_DIR}/dumux/common/properties.hh
          DESTINATION ${DUMUX_PYTHON_PACKAGE_INSTALL_DIR}/data)
endif()
