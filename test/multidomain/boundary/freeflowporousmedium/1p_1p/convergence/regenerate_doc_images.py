#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regenerate the coupled free-flow and porous-medium flow benchmark images for the Doxygen documentation.

Builds the staggered grid, control-volume finite element and finite element tests, runs them through
plot_results.py, draws the setup with plot_setup.py and copies the images into doc/doxygen/images/.

Usage:
  python3 regenerate_doc_images.py <build_dir>
"""

import os
import shutil
import subprocess
import sys

if len(sys.argv) < 2:
    sys.stderr.write(__doc__)
    sys.exit(1)

build_dir = os.path.abspath(sys.argv[1])
script_dir = os.path.dirname(os.path.abspath(__file__))
doc_images = os.path.normpath(os.path.join(script_dir, "..", "..", "..", "..", "..", "..", "doc", "doxygen", "images"))
test_build_dir = os.path.join(build_dir, "test", "multidomain", "boundary", "freeflowporousmedium", "1p_1p",
                              "convergence")
targets = ["", "pq1bubble_box", "pq1bubble_hybrid_box", "pq2_hybrid_box", "pq2fe_box", "taylorhood_fe",
           "pq3_pq3_hybrid", "pq3_pq3_fe"]
executables = ["test_md_boundary_ff1p_pm1p_convtest" + (f"_{target}" if target else "") for target in targets]

subprocess.check_call(["make", *executables], cwd=test_build_dir)
subprocess.check_call([sys.executable, os.path.join(script_dir, "plot_results.py")], cwd=test_build_dir)
subprocess.check_call([sys.executable, os.path.join(script_dir, "plot_setup.py")], cwd=test_build_dir)

cases = ["shiue1", "shiue2", "rybak", "rybak_bj", "navierstokes"]
images = (["ffpm_convergence_setup.svg", "beaversjoseph_profile.svg"]
          + [f"ffpm_{case}_convergence.svg" for case in cases])
for image in images:
    shutil.copy(os.path.join(test_build_dir, image), os.path.join(doc_images, image))
    print(f"Copied {image} to {os.path.join(doc_images, image)}")
