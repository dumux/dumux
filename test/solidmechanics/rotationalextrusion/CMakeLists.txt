# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES visualize.py sketch.py)

add_subdirectory(patch)
add_subdirectory(annulus)
add_subdirectory(plate)
