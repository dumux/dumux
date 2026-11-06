#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a clamped plate on refined meshes at several thicknesses and check the convergence.

The bending stiffness is held at D = 1, so the exact solution does not depend on the thickness
and the thin limit is the Kirchhoff-Love plate. For every thickness the errors must converge at
the given order, and the errors at the thinnest plate must stay within the given factor of
those at the thickest on every mesh.

Usage:
  run_hybrid_plate.py <executable> <case> --min-order <p> --thickness <t> [<t> ...]
                      (--cells <n> [<n> ...] | --clmax <c> [<c> ...]) [--max-spread <s>]
                      [--kirchhoff-love] [--args <extra arguments>]
"""
import argparse
import math
import os
import re
import subprocess
import sys

parser = argparse.ArgumentParser()
parser.add_argument("executable")
parser.add_argument("case", choices=["disk", "manufactured", "potentials", "square"])
parser.add_argument("--min-order", type=float, required=True)
parser.add_argument("--thickness", type=float, nargs="+", required=True)
parser.add_argument("--cells", type=int, nargs="+")
parser.add_argument("--clmax", type=float, nargs="+")
parser.add_argument("--max-spread", type=float, default=0.0)
parser.add_argument("--kirchhoff-love", action="store_true")
parser.add_argument("--poisson-ratio", type=float, default=0.3)
parser.add_argument("--geo", default="../../disk.geo")
parser.add_argument("--args", nargs=argparse.REMAINDER, default=[])
args = parser.parse_args()

if args.case == "disk":
    if not args.clmax:
        sys.exit("the disk needs --clmax")
    levels = args.clmax
else:
    if not args.cells:
        sys.exit("the square cases need --cells")
    levels = args.cells

# quantity name -> order offset below the minimum order (moments are one derivative down)
if args.case == "square":
    GATED = {"Centre deflection": 0, "Centre potential phi": 0, "Edge mean moment M11": 1}
else:
    GATED = {"Relative L2-error deformation w": 0, "Relative L2-error rotation theta": 0,
             "Relative L2-error shear gradient potential phi": 0, "Relative L2-error shear curl potential psi": 1}

exe = args.executable if os.path.isabs(args.executable) else "./" + args.executable
failed = False
errors = {}
for t in args.thickness:
    E = 12.0*(1.0 - args.poisson_ratio**2)/t**3
    for level in levels:
        cmd = [exe, "params.input", "-Problem.Case", args.case, "-Problem.Thickness", repr(t),
               "-Problem.E", repr(E), "-Problem.PoissonRatio", repr(args.poisson_ratio),
               "-Problem.KirchhoffLove", "true" if args.kirchhoff_love else "false"]
        if args.case == "disk":
            mesh = f"disk_{level}.msh"
            if not os.path.exists(mesh):
                subprocess.run(["gmsh", "-2", "-format", "msh2", "-clmax", str(level), args.geo, "-o", mesh],
                               check=True, capture_output=True)
            cmd += ["-Grid.File", mesh]
        else:
            cmd += ["-Grid.Cells", str(level)]
        out = subprocess.run(cmd + args.args, capture_output=True, text=True)
        if out.returncode != 0:
            print(out.stdout[-2000:], out.stderr[-2000:])
            sys.exit(f"{' '.join(cmd)} exited with {out.returncode}")
        h = float(re.search(r"^Max element diameter: (\S+)$", out.stdout, re.MULTILINE).group(1))
        unknowns = int(re.search(r"^Unknowns: (\S+)$", out.stdout, re.MULTILINE).group(1))
        values = {}
        for name, value in re.findall(r"^(Relative L2-error [^:]+): (\S+)$", out.stdout, re.MULTILINE):
            values[name] = float(value)
        for name, value in re.findall(r"^(.+): \S+ reference \S+ relative deviation (\S+)$", out.stdout, re.MULTILINE):
            values[name] = float(value)
        if not values or not all(math.isfinite(v) for v in values.values()):
            sys.exit(f"no finite errors from {' '.join(cmd)}")
        errors[(t, level)] = (h, unknowns, values)

for t in args.thickness:
    rows = [errors[(t, level)] for level in levels]
    print(f"t = {t:g}")
    for name in rows[0][2]:
        hs = [r[0] for r in rows]
        es = [r[2][name] for r in rows]
        orders = [math.log(es[i]/es[i + 1])/math.log(hs[i]/hs[i + 1]) for i in range(len(es) - 1)]
        print(f"  {name}: " + " ".join(f"{e:.4e}" for e in es)
              + "  orders " + " ".join(f"{o:.2f}" for o in orders)
              + "  unknowns " + " ".join(str(r[1]) for r in rows))
        if name in GATED and orders and orders[-1] < args.min_order - GATED[name]:
            print(f"  {name} converges at order {orders[-1]:.2f} < {args.min_order - GATED[name]}")
            failed = True

if args.max_spread > 0.0 and len(args.thickness) > 1:
    thick, thin = args.thickness[0], args.thickness[-1]
    for name in errors[(thick, levels[0])][2]:
        if name not in GATED:
            continue
        ratios = [errors[(thin, level)][2][name]/errors[(thick, level)][2][name] for level in levels]
        print(f"{name} at t = {thin:g} over t = {thick:g}: " + " ".join(f"{r:.4f}" for r in ratios))
        if any(r > args.max_spread or r < 1.0/args.max_spread for r in ratios):
            print(f"  {name} depends on the thickness by more than a factor {args.max_spread}")
            failed = True

sys.exit(1 if failed else 0)
