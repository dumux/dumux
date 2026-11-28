# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dumux_add_test(SOURCES test_fluidsystems.cc
              LABELS unit material)

dumux_add_test(SOURCES test_fluidsystems_molardensity.cc
              LABELS unit material)

dumux_add_test(SOURCES test_fluidsystems_gasenthalpy.cc
              LABELS unit material)
