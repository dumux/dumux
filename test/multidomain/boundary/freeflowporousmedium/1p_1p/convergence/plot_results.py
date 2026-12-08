#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the coupled free-flow and porous-medium flow benchmarks for the staggered grid, control-volume finite
element and finite element discretizations.

Usage (run from the test directory in the build tree):
  python3 plot_results.py [--outdir <directory>] [--cases <case> ...] [--plot-only]

The cases are beaversjoseph, shiue1, shiue2, rybak, rybak_bj and navierstokes (default: all). Unless --plot-only
is given, runs the simulations and prints the errors and convergence rates of each discretization as Markdown tables.
For the Beavers-Joseph channel, writes beaversjoseph_profile.svg/.pdf (velocity profiles of selected discretizations
on their coarsest grids and their relative deviation from the analytical solution, per slip condition), and for the
other cases ffpm_<case>_convergence.svg/.pdf (the errors of the discretizations that do not reproduce the solution
exactly, the staggered grid scheme in its discrete norm). The images are written to the output directory (default:
current directory), together with the errors and profiles in <case>-results.json, from which --plot-only redraws
the images without running the simulations. Requires numpy, matplotlib and pyvista.
"""

import argparse
import json
import math
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "../../../../../../bin/testing"))
from dumux_convergencetest import convergenceRates, runLevels

LEVELS = [0, 1, 2, 3]
PERMEABILITY = 1e-2
ALPHA = 1.0

# the executable suffix, the label, the coarsest grid and the slip conditions of each discretization,
# where the staggered grid scheme implements the slip condition only without the tangential Darcy velocity
DISCRETIZATIONS = [
    ("", "staggered / TPFA", 40, ["BJS"]),
    ("pq1bubble_box", r"$\mathbb{P}^\text{fv}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$",
     40, ["BJ", "BJS"]),
    ("pq1bubble_hybrid_box", r"$\mathbb{P}^\text{hy}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$",
     40, ["BJ", "BJS"]),
    ("pq2_hybrid_box", r"$\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$",
     20, ["BJ", "BJS"]),
    ("pq2fe_box", r"$\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$",
     20, ["BJ", "BJS"]),
    ("taylorhood_fe", r"$\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fe}_{1} / \mathbb{P}^\text{fe}_{1}$",
     20, ["BJ", "BJS"]),
    ("pq3_pq3_hybrid", r"$\mathbb{P}^\text{hy}_{3}\times\mathbb{P}^\text{hy}_{2} / \mathbb{P}^\text{hy}_{3}$",
     10, ["BJ", "BJS"]),
    ("pq3_pq3_fe", r"$\mathbb{P}^\text{fe}_{3}\times\mathbb{P}^\text{fe}_{2} / \mathbb{P}^\text{fe}_{3}$",
     10, ["BJ", "BJS"]),
]
SLIP_CONDITIONS = ["BJ", "BJS"]
# the errors of the discrete solutions, and the errors at the degrees of freedom of the schemes that
# provide no other errors; the velocity of the hybrid schemes lacks the duality argument of the finite
# element method, so the velocity is measured in the H1 norm only
ERRORS = ["H1(v)", "L2(p_ff)", "H1(p_ff)", "L2(p_pm)", "H1(p_pm)"]
DOF_ERRORS = ["L2dof(v)", "L2dof(p_ff)", "L2dof(p_pm)"]
# the discretizations shown in the profiles, the inexact ones and one of the exact ones
PROFILE_TARGETS = ["", "pq1bubble_box", "pq1bubble_hybrid_box", "pq2_hybrid_box"]
# the smallest relative deviation in percent shown in the profiles, the resolution of the six significant digits of
# the output; smaller deviations are drawn at this value
DEVIATION_FLOOR = 1e-4
# errors below this value are round-off errors of a discretization that contains the solution; the smallest error of
# the other discretizations in the plotted norms is above 1e-10
ROUND_OFF = 1e-10
# the plot titles of the errors
ERROR_TITLES = {"H1(v)": r"$\|\boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff}\|_{H^1(\Omega^\text{ff})}$",
                "L2(p_ff)": r"$\|p^\text{ff}_h - p^\text{ff}\|_{L^2(\Omega^\text{ff})}$",
                "H1(p_ff)": r"$\|p^\text{ff}_h - p^\text{ff}\|_{H^1(\Omega^\text{ff})}$",
                "L2(p_pm)": r"$\|p^\text{pm}_h - p^\text{pm}\|_{L^2(\Omega^\text{pm})}$",
                "H1(p_pm)": r"$\|p^\text{pm}_h - p^\text{pm}\|_{H^1(\Omega^\text{pm})}$"}
# the font sizes of the figures, large enough to read them at the width of the documentation
FIGURE_STYLE = {"xtick.labelsize": 18, "ytick.labelsize": 18, "axes.labelsize": 20, "axes.titlesize": 20,
                "legend.fontsize": 19}

# the title and the runtime arguments of the convergence studies of the other cases, and whether the
# staggered grid scheme supports their slip condition
CASES = {
    "shiue1": ("Shiue example 1", "-Problem.TestCase ShiueExampleOne"
               " -Darcy.Problem.BoundaryConditions Dirichlet -FreeFlow.Problem.BoundaryConditions Dirichlet", True),
    "shiue2": ("Shiue example 2", "-Problem.TestCase ShiueExampleTwo"
               " -Darcy.Problem.BoundaryConditions Mixed -FreeFlow.Problem.BoundaryConditions Mixed", True),
    "rybak": ("Rybak, BJS", "-Problem.TestCase Rybak"
              " -Darcy.Problem.BoundaryConditions Neumann -FreeFlow.Problem.BoundaryConditions Stress", True),
    "rybak_bj": ("Rybak, BJ", "-Problem.TestCase Rybak -FreeFlow.Problem.SlipCondition BJ"
                 " -Darcy.Problem.BoundaryConditions Dirichlet -FreeFlow.Problem.BoundaryConditions Dirichlet", False),
    "navierstokes": ("Navier-Stokes", "-Problem.TestCase Schneider -FreeFlow.Problem.EnableInertiaTerms true"
                     " -FreeFlow.EnableUnsymmetrizedVelocityGradientForBeaversJoseph true"
                     " -FreeFlow.Flux.InterpolateMomentum true"
                     " -Darcy.Problem.BoundaryConditions Mixed -FreeFlow.Problem.BoundaryConditions Mixed", True),
}


def analyticalVelocity(y, slipCondition):
    """The analytical velocity of the free flow, u(y) = u_slip + beta (u_slip - u_pm) (y - 1) - (y - 1)^2/2."""
    import numpy as np
    beta = ALPHA/np.sqrt(PERMEABILITY)
    uPM = PERMEABILITY if slipCondition == "BJ" else 0.0
    uSlip = (0.5 + beta*uPM)/(1.0 + beta)
    eta = y - 1.0
    return uSlip + beta*(uSlip - uPM)*eta - 0.5*eta*eta


def errorNames(row):
    """The errors of a row, the errors at the degrees of freedom if it has no others."""
    return [error for error in ERRORS if error in row] or [error for error in DOF_ERRORS if error in row]


def run(target, cells, caseArgs, name, levels=LEVELS):
    """Run the levels of one discretization and return the error file rows."""
    executable = "test_md_boundary_ff1p_pm1p_convtest" + (f"_{target}" if target else "")
    command = (f"./{executable} params.input -Problem.Name {name} {caseArgs}"
               f" -Darcy.Grid.Cells '{cells} {cells}' -FreeFlow.Grid.Cells '{cells} {cells}'"
               f" -FreeFlow.Problem.Name {name} -Darcy.Problem.Name {name}_darcy")
    return runLevels(command, [str(level) for level in levels], "-Grid.Refinement {}", f"{name}-errors.csv")


def runDiscretization(target, cells, slipCondition, levels=LEVELS, name=None):
    """Run the levels of one discretization on the Beavers-Joseph channel and return the error file rows."""
    name = name or f"beaversjoseph_{target or 'staggered'}_{slipCondition}"
    caseArgs = (f"-Problem.TestCase BeaversJoseph -Darcy.SpatialParams.Permeability {PERMEABILITY}"
                f" -FreeFlow.Problem.SlipCondition {slipCondition}"
                " -Darcy.Problem.BoundaryConditions Dirichlet -FreeFlow.Problem.BoundaryConditions Dirichlet")
    return run(target, cells, caseArgs, name, levels)


def printTable(label, title, cells, rows):
    """Print the errors and rates of one discretization and case as a Markdown table."""
    meshSizes = [row["h"] for row in rows]
    errors = errorNames(rows[0])
    rates = {error: ["-"] + [f"{rate:.2f}" for rate in convergenceRates(meshSizes, [row[error] for row in rows])]
             for error in errors}
    print(f"\n{label}, {title}\n")
    print("| cells |" + "".join(f" {error} | rate |" for error in errors))
    print("|--:|" + "--:|--:|"*len(errors))
    for level, row in enumerate(rows):
        n = cells*2**LEVELS[level]
        print(f"| {n} × {n} |" + "".join(f" {row[error]:.3e} | {rates[error][level]} |" for error in errors))


def velocityProfile(vtu, exactVelocity=None):
    """The heights, the numerical and the analytical x-velocity of the column of cells closest to x = 0.5,
    the analytical velocity from the output or the given constant."""
    import numpy as np
    import pyvista as pv

    mesh = pv.read(vtu)
    centers = mesh.cell_centers().points
    column = np.flatnonzero(np.isclose(centers[:, 0], centers[np.argmin(np.abs(centers[:, 0] - 0.5)), 0]))
    column = column[np.argsort(centers[column, 1])]
    velocity = lambda name: np.asarray(mesh.cell_data[name])[column, 0]
    exact = velocity("velocityExact") if exactVelocity is None else np.full(len(column), exactVelocity)
    return centers[column, 1], velocity("velocity_liq (m/s)"), exact


def profileData():
    """Run the discretizations in PROFILE_TARGETS on their coarsest grids and return the heights, numerical
    and analytical velocities of their profiles in the porous medium and the free flow."""
    profiles = {}
    for target, label, cells, slipConditions in DISCRETIZATIONS:
        if target not in PROFILE_TARGETS:
            continue
        for slipCondition in slipConditions:
            # the levels of the convergence study share the output files, so the coarsest grid runs separately
            name = f"beaversjoseph_profile_{target or 'staggered'}_{slipCondition}"
            runDiscretization(target, cells, slipCondition, levels=[0], name=name)
            # the Darcy velocity is K/mu (-dp/dx) = K
            porousMedium = velocityProfile(f"BeaversJoseph_{name}_darcy-00001.vtu", exactVelocity=PERMEABILITY)
            freeFlow = velocityProfile(f"BeaversJoseph_{name}-00001.vtu")
            profiles[name] = [[[float(value) for value in values] for values in profile]
                              for profile in (porousMedium, freeFlow)]
    return profiles


def plotProfiles(profiles, outdir):
    """Plot the velocity profiles in the free flow and the porous medium of the discretizations in
    PROFILE_TARGETS on their coarsest grids against the analytical solution and their deviation from it,
    one column per slip condition."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update(FIGURE_STYLE)
    # the width of the convergence figures, so that both show their text at the same size
    fig, axes = plt.subplots(1, 4, figsize=(17, 6.5), sharey=True)
    y = np.linspace(1.0, 2.0, 200)
    yPorousMedium = np.array([0.0, 1.0])
    markers = ["X", "o", "s", "^"]
    discretizations = [d for d in DISCRETIZATIONS if d[0] in PROFILE_TARGETS]
    for (ax, deviationAx), slipCondition in zip(axes.reshape(2, 2), SLIP_CONDITIONS):
        ax.plot(analyticalVelocity(y, slipCondition), y, color="black", label="analytical")
        ax.plot(np.full(2, PERMEABILITY), yPorousMedium, color="black")
        for index, ((target, label, cells, slipConditions), marker) in enumerate(
            zip(discretizations, markers, strict=True)):
            if slipCondition not in slipConditions:
                continue
            name = f"beaversjoseph_profile_{target or 'staggered'}_{slipCondition}"
            # the velocity jumps at the interface, so each subdomain is drawn separately, and the hybrid
            # schemes are drawn with small markers on top since their profiles nearly coincide with the others
            markerSize, layer = (1.5, 1) if "hybrid" in target else (2.5, 0)
            for subdomain, (heights, velocity, exact) in enumerate(np.asarray(profiles[name])):
                ax.plot(velocity, heights, marker, color=f"C{index}", markersize=markerSize, zorder=2 + layer,
                        label=label if subdomain == 0 else None)
                # the cell centers keep off the no-slip wall, where the velocity vanishes
                deviation = np.maximum(100.0*np.abs(velocity - exact)/exact, DEVIATION_FLOOR)
                deviationAx.semilogx(deviation, heights, marker + "-", color=f"C{index}",
                                 markersize=markerSize, linewidth=1.2, zorder=2 + layer)
        for anAx in (ax, deviationAx):
            anAx.axhline(1.0, color="#52514e", linewidth=0.8)
            anAx.grid(True, color="0.9")
        ax.set_title(slipCondition)
        deviationAx.set_title(slipCondition)
        ax.set_xlabel("$u$ [m/s]")
        deviationAx.set_xlabel(r"$|u_h - u|/u$ [%]")
        deviationAx.set_xlim(DEVIATION_FLOOR/2, 10.0)
    axes[0].set_ylabel("$y$ [m]")
    handles, labels = axes[2].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(labels), frameon=False, markerscale=3)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    for suffix in (".svg", ".pdf"):
        fig.savefig(outdir/f"beaversjoseph_profile{suffix}")


def powerOfTen(value):
    """The value with two significant digits in the notation m 10^e."""
    exponent = math.floor(math.log10(value))
    return rf"${value/10**exponent:.2g} \cdot 10^{{{exponent}}}$"


def plotConvergence(case, results, outdir):
    """Plot the H1 velocity and the L2 pressure errors of the discretizations that do not reproduce the solution
    exactly, and the pressure errors of the staggered grid scheme in the discrete norm at its degrees of freedom,
    the only errors it provides."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    errors = ["H1(v)", "L2(p_ff)", "L2(p_pm)"]
    plt.rcParams.update(FIGURE_STYLE)
    fig, axes = plt.subplots(1, len(errors), figsize=(17, 8.5))
    markers = ["X", "o", "s", "^", "v", "D", ">", "P"]
    meshSizes = set()
    for index, ((target, label, cells, slipConditions), marker) in enumerate(
        zip(DISCRETIZATIONS, markers, strict=True)):
        rows = results.get(target)
        if rows is None or (target and all(row[error] < ROUND_OFF for row in rows for error in errors)):
            continue
        if not target:
            label = r"staggered / TPFA, $\|\cdot\|_{L^2_h}$"
        h = [row["h"] for row in rows]
        meshSizes.update(h)
        # the errors of schemes of the same order nearly coincide, so the finite element schemes are drawn
        # with large markers at the bottom and the hybrid schemes dashed with small markers on top
        layer = 2 if "hybrid" in target else 0 if target.endswith("_fe") else 1
        lineStyle = "--" if "hybrid" in target else "-"
        # diamonds look larger than the other markers of the same size
        markerSize = [6.5, 5.5, 4.5][layer]*(0.8 if marker == "D" else 1.0)
        for ax, error in zip(axes, errors):
            if not target:
                error = {"L2(p_ff)": "L2dof(p_ff)", "L2(p_pm)": "L2dof(p_pm)"}.get(error)
                if error is None:
                    continue
            ax.loglog(h, [row[error] for row in rows], marker + lineStyle, color=f"C{index}",
                      markersize=markerSize, linewidth=2, zorder=2 + layer, label=label)
    for ax, error in zip(axes, errors):
        ax.set_ylabel(ERROR_TITLES[error])
        ax.set_xlabel("$h$")
        ax.invert_xaxis()
        ax.set_xticks(sorted(meshSizes, reverse=True))
        ax.set_xticklabels([powerOfTen(h) for h in sorted(meshSizes, reverse=True)], rotation=45, ha="right",
                           rotation_mode="anchor")
        ax.minorticks_off()
        ax.grid(True, which="major", color="0.9")
    # the staggered grid scheme appears only in the pressure panels
    legend = {}
    for ax in axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            legend.setdefault(label, handle)
    fig.legend(legend.values(), legend.keys(), loc="lower center", ncol=4, frameon=False, markerscale=1.5)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    for suffix in (".svg", ".pdf"):
        fig.savefig(outdir/f"ffpm_{case}_convergence{suffix}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", type=Path, default=Path.cwd(), help="the output directory of the images")
    parser.add_argument("--cases", nargs="+", choices=["beaversjoseph", *CASES], default=["beaversjoseph", *CASES],
                        help="the cases to run")
    parser.add_argument("--plot-only", action="store_true",
                        help="redraw the images from the results files of an earlier run")
    args = parser.parse_args()
    outdir = args.outdir.resolve()

    if "beaversjoseph" in args.cases:
        resultsFile = outdir/"beaversjoseph-results.json"
        if args.plot_only:
            profiles = json.loads(resultsFile.read_text())
        else:
            for target, label, cells, slipConditions in DISCRETIZATIONS:
                for slipCondition in slipConditions:
                    rows = runDiscretization(target, cells, slipCondition)
                    printTable(label, f"Beavers-Joseph, {slipCondition}", cells, rows)
            profiles = profileData()
            resultsFile.write_text(json.dumps(profiles))
        plotProfiles(profiles, outdir)

    for case in [case for case in args.cases if case in CASES]:
        title, caseArgs, withStaggered = CASES[case]
        resultsFile = outdir/f"{case}-results.json"
        if args.plot_only:
            results = json.loads(resultsFile.read_text())
        else:
            results = {}
            for target, label, cells, slipConditions in DISCRETIZATIONS:
                if target or withStaggered:
                    results[target] = run(target, cells, caseArgs, f"{case}_{target or 'staggered'}")
                    printTable(label, title, cells, results[target])
            resultsFile.write_text(json.dumps(results))
        plotConvergence(case, results, outdir)


if __name__ == "__main__":
    main()
