#!/usr/bin/env python3

# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Runs the built axisymmetric solid tests (executables in the case folders) and writes one figure
for the annulus and the plate into results/ next to this script (the patch errors are printed):
- annulus_results.svg: the L2 error under uniform refinement,
- plate_results.svg: the midplane deflection w(R) at t/R_p = 0.05 for every model and scheme with
  the Mindlin-Reissner and Kirchhoff-Love solutions and the deviation from Mindlin-Reissner, and
  the deviation of w(0) for decreasing thickness (PQ2FE).
The level runs use runLevels and convergenceRates of bin/testing/dumux_convergencetest.py.
Usage (from the build folder of this test, or with --build-dir):
    python3 visualize.py [--build-dir <build>/test/solidmechanics/rotationalextrusion]
                         [--output-dir <source>/results]
"""

import argparse
import contextlib
import csv
import importlib.util
import os
import subprocess
from pathlib import Path

import numpy as np

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker

matplotlib.use("Agg")
plt.rcParams["svg.hashsalt"] = "dumux-solidmechanics-rotationalextrusion"


def loadConvergenceTest():
    """The module bin/testing/dumux_convergencetest.py of DuMux"""
    path = Path(__file__).resolve().parents[3] / "bin" / "testing" / "dumux_convergencetest.py"
    spec = importlib.util.spec_from_file_location("dumux_convergencetest", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CONVERGENCE_TEST = loadConvergenceTest()
convergenceRates, runLevels = CONVERGENCE_TEST.convergenceRates, CONVERGENCE_TEST.runLevels

MODELS = {"hyperelastic": "Neo-Hookean", "elastic": "linear elastic"}
SCHEMES = {"box": "Box", "pq2": "PQ2 hybrid", "pq2fe": "PQ2FE"}
SCHEME_COLORS = {"box": "C0", "pq2": "C2", "pq2fe": "C3"}
SCHEME_MARKERS = {"box": "s", "pq2": "^", "pq2fe": "o"}
PLATE_CELLS = {"box": "320 16", "pq2": "160 16", "pq2fe": "320 4"}
THICKNESS_LEVELS = ["0.1 6.4", "0.05 0.8", "0.025 0.1", "0.0125 0.0125"]
THICKNESS_ARGS = "-Grid.LowerLeft '0 -{0}' -Grid.UpperRight '1 {0}' -Problem.Force {1}"
ANNULUS_LEVELS = ["2", "4", "8", "16"]
YOUNGS_MODULUS, POISSON_RATIO, THICKNESS, RADIUS, LOAD = 1e6, 0.3, 0.05, 1.0, 1.0


@contextlib.contextmanager
def workingDirectory(path):
    """Runs the enclosed code in the given directory"""
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def readCsv(path):
    """The columns of a csv file with a header row as numpy arrays"""
    with open(path, newline="", encoding="utf-8") as file:
        rows = list(csv.reader(file))
    return {name: np.array([float(row[i]) for row in rows[1:]]) for i, name in enumerate(rows[0])}


def runPlate(executable, name, cells):
    """Runs the plate at the default thickness and returns its midplane and error values"""
    command = [f"./{executable.name}", "params.input", "-Problem.Name", name]
    command += ["-Grid.Cells", cells, "-Newton.Verbosity", "0"]
    with workingDirectory(executable.parent):
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(f"{' '.join(command)} failed:\n{result.stderr[-2000:]}")
        midplane = {k: v.tolist() for k, v in readCsv(f"{name}-midplane.csv").items()}
        errors = {k: float(v[0]) for k, v in readCsv(f"{name}-errors.csv").items()}
    return midplane, errors


def runPatch(executable, name):
    """Runs the patch and returns the largest nodal error relative to the strain"""
    command = [f"./{executable.name}", "params.input", "-Problem.Name", name]
    command += ["-Newton.Verbosity", "0"]
    with workingDirectory(executable.parent):
        result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"{' '.join(command)} failed:\n{result.stderr[-2000:]}")
    line = next(t for t in result.stdout.splitlines() if t.startswith("Patch test:"))
    return float(line.split("=")[-1])


def runConvergence(executable, name, levels, levelArgs, extraArgs=""):
    """Runs the levels of a convergence study and returns their error values"""
    command = f"./{executable.name} params.input -Problem.Name {name} -Newton.Verbosity 0"
    command += f" {extraArgs}"
    with workingDirectory(executable.parent):
        return runLevels(command, levels, levelArgs, f"{name}-errors.csv")


def runAll(buildDir):
    """Runs all built executables of the three cases"""
    data = {}
    for model in MODELS:
        for scheme in SCHEMES:
            key = f"{model}_{scheme}"
            patch, annulus, plate = (
                buildDir / case / f"test_{model}_rotationalextrusion_{case}_{scheme}"
                for case in ("patch", "annulus", "plate")
            )
            if not patch.exists() or not plate.exists() or not annulus.exists():
                print(f"Skipping {key} (not built)")
                continue
            print(f"Running {key}")
            midplane, plateErrors = runPlate(plate, f"{key}_plate", PLATE_CELLS[scheme])
            entry = {"midplane": midplane, "plate": plateErrors, "plateCells": PLATE_CELLS[scheme]}
            entry["patch"] = runPatch(patch, f"{key}_patch")
            entry["annulus"] = runConvergence(
                annulus, f"{key}_annulus", ANNULUS_LEVELS, "-Grid.Cells '{0} {0}'"
            )
            entry["annulusRates"] = convergenceRates(
                [level["h"] for level in entry["annulus"]],
                [level["L2(u)"] for level in entry["annulus"]],
            )
            if scheme == "pq2fe":
                entry["thickness"] = runConvergence(
                    plate,
                    f"{key}_thickness",
                    THICKNESS_LEVELS,
                    THICKNESS_ARGS,
                    f"-Grid.Cells '{PLATE_CELLS[scheme]}'",
                )
            data[key] = entry
    return data


def label(key):
    """The legend label of a run"""
    model, scheme = key.split("_")
    return f"{SCHEMES[scheme]}, {MODELS[model]}"


def style(key):
    """
    The style of a run: color and marker by scheme; the linear elastic model with filled small
    markers and solid lines, the Neo-Hookean model with large open markers and dashed lines, so
    that coinciding results of both models stay visible
    """
    model, scheme = key.split("_")
    common = {"color": SCHEME_COLORS[scheme], "marker": SCHEME_MARKERS[scheme]}
    if model == "elastic":
        return {**common, "ls": "-", "markersize": 5}
    return {
        **common,
        "ls": "--",
        "markersize": 11,
        "markerfacecolor": "none",
        "markeredgewidth": 1.3,
    }


def kirchhoffLove(radius):
    """The Kirchhoff-Love deflection of the clamped plate at the given radius"""
    stiffness = YOUNGS_MODULUS * THICKNESS**3 / (12.0 * (1.0 - POISSON_RATIO**2))
    return -LOAD * RADIUS**4 / (64.0 * stiffness) * (1.0 - (radius / RADIUS) ** 2) ** 2


def plotDeflection(data, top, bottom):
    """
    The midplane deflection of the plate (references and one run, since all runs coincide at
    this scale) and the deviation of every run from Mindlin-Reissner
    """
    for key, entry in data.items():
        midplane = entry["midplane"]
        radius, w = np.array(midplane["R"]), np.array(midplane["w"])
        reference = np.array(midplane["w_mindlin_reissner"])
        bottom.plot(
            radius,
            (w - reference) / abs(reference[0]) * 100,
            lw=1.2,
            markevery=0.1,
            label=f"{label(key)} ({entry['plateCells'].replace(' ', 'x')})",
            **style(key),
        )
        if key == "elastic_pq2fe":
            top.plot(radius, reference * 1e3, color="0.6", lw=3.0, label="Mindlin-Reissner")
            top.plot(
                radius, w * 1e3, markevery=0.05, label=label(key), **{**style(key), "ls": "none"}
            )
    radii = np.linspace(0.0, RADIUS, 201)
    top.plot(radii, kirchhoffLove(radii) * 1e3, color="k", lw=0.8, ls=":", label="Kirchhoff-Love")
    top.set_ylabel("midplane deflection $w$ [mm]")
    top.legend(fontsize=8, loc="lower right")
    top.grid(alpha=0.3)
    top.set_title("midplane deflection, $t/R_p = 0.05$", fontsize=10)
    bottom.axhline(0.0, color="k", lw=0.8)
    bottom.set_xlabel("$R$ [m]")
    bottom.set_ylabel(r"$(w - w_\mathrm{MR}) / |w_\mathrm{MR}(0)|$ [%]")
    bottom.set_title("deviation from Mindlin-Reissner (positive: stiffer)", fontsize=10)
    bottom.set_ylim(-0.05, 1.1)
    bottom.legend(fontsize=7, ncol=2, loc="upper right")
    bottom.grid(alpha=0.3)


def slopeMarker(ax, slope, h0, e0, factor):
    """A reference line with the given slope on log-log axes, labelled below its middle"""
    h = np.array([h0, h0 / factor])
    ax.loglog(h, e0 * (h / h0) ** slope, color="k", lw=0.8)
    middle = np.sqrt(h[0] * h[1])
    ax.text(middle, 0.6 * e0 * (middle / h0) ** slope, f"slope {slope}", fontsize=9, ha="left")


def plainTicks(axis, ticks):
    """Fixed tick positions written as plain numbers on a logarithmic axis"""
    axis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
    axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def plotThickness(data, ax):
    """The deviation of the plate from Mindlin-Reissner for decreasing thickness"""
    for key, entry in data.items():
        if "thickness" in entry:
            t = [level["h"] for level in entry["thickness"]]
            deviation = [level["w0_deviation"] * 100 for level in entry["thickness"]]
            ax.loglog(t, deviation, label=label(key), **style(key))
    slopeMarker(ax, 1, 0.2, 0.6, 4)
    plainTicks(ax.xaxis, [0.025, 0.05, 0.1, 0.2])
    plainTicks(ax.yaxis, [0.1, 0.2, 0.5, 1.0])
    ax.set_xlabel("$t / R_p$")
    ax.set_ylabel(r"$|w(0) / w_\mathrm{MR}(0) - 1|$ [%]")
    ax.set_title("deviation from Mindlin-Reissner vs. thickness", fontsize=10)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)


def plotPlate(data, fileName):
    """The plate: deflection at t/R_p = 0.05 and the thickness study"""
    fig = plt.figure(figsize=(12, 7.5))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.4], width_ratios=[1.25, 1])
    top = fig.add_subplot(grid[0, 0])
    bottom = fig.add_subplot(grid[1, 0], sharex=top)
    plotDeflection(data, top, bottom)
    plotThickness(data, fig.add_subplot(grid[:, 1]))
    fig.tight_layout()
    fig.savefig(fileName, metadata={"Date": None})
    plt.close(fig)


def plotAnnulus(data, fileName):
    """The annulus errors under uniform refinement"""
    fig, ax = plt.subplots(figsize=(6, 4.5))
    for key, entry in data.items():
        h = [level["h"] for level in entry["annulus"]]
        ax.loglog(h, [level["L2(u)"] for level in entry["annulus"]], label=label(key), **style(key))
    slopeMarker(ax, 2, 0.3, 2e-11, 3)
    slopeMarker(ax, 3, 0.3, 1.5e-12, 3)
    plainTicks(ax.xaxis, [0.07, 0.14, 0.28, 0.56])
    ax.set_xlabel("$h$")
    ax.set_ylabel(r"$\|\mathbf{u}_h - \mathbf{u}\|_{L^2}$")
    ax.set_title("annulus: uniform refinement", fontsize=10)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fileName, metadata={"Date": None})
    plt.close(fig)


def printSummary(data):
    """Prints the plate values and the rates of each run"""
    header = f"{'run':28s} {'patch':>9s} {'w(0) [mm]':>10s} {'dev. MR':>8s} {'profile':>8s}"
    print(f"\n{header}  annulus rates")
    for key, entry in data.items():
        plate = entry["plate"]
        rates = " ".join(f"{r:.2f}" for r in entry["annulusRates"])
        values = f"{entry['patch']:9.1e} {plate['w0'] * 1e3:10.5f}"
        values += f" {plate['w0_deviation'] * 100:7.2f}% {plate['profile_error'] * 100:7.2f}%"
        print(f"{label(key):28s} {values}  {rates}")
    for key, entry in data.items():
        if "thickness" in entry:
            t = [level["h"] for level in entry["thickness"]]
            deviation = [level["w0_deviation"] for level in entry["thickness"]]
            rates = " ".join(f"{r:.2f}" for r in convergenceRates(t, deviation))
            print(f"plate thickness rates, {label(key)}: {rates}")


def main():
    """Runs the tests and writes one figure per case"""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--build-dir", type=Path, default=Path.cwd())
    parser.add_argument(
        "--output-dir", type=Path, default=Path(__file__).resolve().parent / "results"
    )
    args = parser.parse_args()

    outputDir = args.output_dir.resolve()
    outputDir.mkdir(parents=True, exist_ok=True)
    data = runAll(args.build_dir.resolve())
    if not data:
        raise SystemExit(f"No built executables of the three cases in {args.build_dir}")

    plotAnnulus(data, outputDir / "annulus_results.svg")
    plotPlate(data, outputDir / "plate_results.svg")
    printSummary(data)
    print(f"\nWrote annulus_results.svg and plate_results.svg to {outputDir}")


if __name__ == "__main__":
    main()
