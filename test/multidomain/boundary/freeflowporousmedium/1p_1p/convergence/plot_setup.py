#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later
"""Draw the setup of the coupled free-flow and porous-medium flow benchmarks: the subdomains with their equations
and the coupling conditions on the interface.

Usage:
  python3 plot_setup.py [--outdir <directory>]

Writes ffpm_convergence_setup.svg and ffpm_convergence_setup.pdf to the output directory (default: current
directory). Requires matplotlib and a LaTeX installation with amsmath, since the formulas are typeset by LaTeX.
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # pylint: disable=wrong-import-position
from matplotlib.patches import FancyArrowPatch, Rectangle  # pylint: disable=wrong-import-position

# the subdomains are drawn wider than they are, so that the equations fit into them
SIZE = 3.3
FREE_FLOW_COLOR = "#dbe9f6"
POROUS_MEDIUM_COLOR = "#e8dcc8"
INTERFACE_COLOR = "#c0392b"


def drawSetup(outdir):
    """Draw the subdomains, their equations, the interface with its normal and tangent, and the coupling
    conditions."""
    plt.rcParams.update({"font.size": 19, "text.usetex": True, "font.family": "serif",
                         "text.latex.preamble": r"\usepackage{amsmath}"})
    fig, ax = plt.subplots(figsize=(14, 7.6))
    ax.set_xlim(-0.9, 14.1)
    ax.set_ylim(-0.9, 7.3)
    ax.set_aspect("equal")
    ax.axis("off")

    ax.add_patch(Rectangle((0, 0), 2*SIZE, SIZE, facecolor=POROUS_MEDIUM_COLOR, edgecolor="black", linewidth=1.5))
    ax.add_patch(Rectangle((0, SIZE), 2*SIZE, SIZE, facecolor=FREE_FLOW_COLOR, edgecolor="black", linewidth=1.5))
    ax.plot([0, 2*SIZE], [SIZE, SIZE], color=INTERFACE_COLOR, linewidth=3.5)

    # the subdomains with their equations
    ax.text(0.15, 2*SIZE - 0.15, r"$\Omega^\text{ff}$", ha="left", va="top", fontsize=22)
    ax.text(SIZE, 1.45*SIZE,
            r"$-\nabla\cdot\left(2\mu\boldsymbol{D}(\boldsymbol{v}^\text{ff}) - p^\text{ff}\boldsymbol{I}\right)"
            r" = \boldsymbol{f}^\text{ff}$" "\n\n" r"$\nabla\cdot\boldsymbol{v}^\text{ff} = q^\text{ff}$",
            ha="center", va="center", linespacing=1.1)
    ax.text(0.15, SIZE - 0.15, r"$\Omega^\text{pm}$", ha="left", va="top", fontsize=22)
    ax.text(SIZE, 0.45*SIZE,
            r"$\boldsymbol{v}^\text{pm} = -\dfrac{\boldsymbol{K}}{\mu}\nabla p^\text{pm}$" "\n\n"
            r"$\nabla\cdot\boldsymbol{v}^\text{pm} = q^\text{pm}$",
            ha="center", va="center", linespacing=1.1)

    # the interface with its normal into the porous medium and its tangent
    ax.text(0.15, SIZE + 0.12, r"$\Gamma$", ha="left", va="bottom", color=INTERFACE_COLOR, fontsize=22)
    # the tangent is drawn slightly above the interface, so that it does not hide in the interface line
    for start, direction, label, offset in [((1.3*SIZE, SIZE), (0, -0.75), r"$\boldsymbol{n}$", (0.12, -0.55)),
                                            ((1.3*SIZE, SIZE + 0.4), (0.75, 0), r"$\boldsymbol{t}$", (0.3, 0.3))]:
        ax.add_patch(FancyArrowPatch(start, (start[0] + direction[0], start[1] + direction[1]),
                                     arrowstyle="-|>", mutation_scale=22, linewidth=2, color="black"))
        ax.text(start[0] + offset[0], start[1] + offset[1], label, ha="left", va="center")

    # the coupling conditions on the interface
    ax.add_patch(FancyArrowPatch((7.35, SIZE), (2*SIZE + 0.05, SIZE), arrowstyle="-|>", mutation_scale=22,
                                 linewidth=1.5, color="black"))
    conditions = [
        (r"\textit{conservation of mass}",
         r"$\boldsymbol{v}^\text{ff}\cdot\boldsymbol{n} = \boldsymbol{v}^\text{pm}\cdot\boldsymbol{n}$", 1.55),
        (r"\textit{conservation of normal momentum}",
         r"$-\boldsymbol{n}\cdot\left(2\mu\boldsymbol{D}(\boldsymbol{v}^\text{ff}) - p^\text{ff}\boldsymbol{I}\right)"
         r"\boldsymbol{n} = p^\text{pm}$", 0.0),
        (r"\textit{Beavers-Joseph slip condition}",
         r"$-\boldsymbol{t}\cdot 2\mu\boldsymbol{D}(\boldsymbol{v}^\text{ff})\boldsymbol{n}"
         r" = \dfrac{\alpha\mu}{\sqrt{K}}\left(\boldsymbol{v}^\text{ff} - \boldsymbol{v}^\text{pm}\right)"
         r"\cdot\boldsymbol{t}$", -1.75),
    ]
    for label, equation, offset in conditions:
        ax.text(7.5, SIZE + offset + 0.42, label, ha="left", va="bottom", fontsize=16, color="0.35")
        ax.text(7.5, SIZE + offset, equation, ha="left", va="center")

    # the coordinates of the corners
    for x, y, label, ha, va in [(0, 0, "(0, 0)", "center", "top"), (2*SIZE, 0, "(1, 0)", "center", "top"),
                                (0, SIZE, "(0, 1)", "right", "center"), (0, 2*SIZE, "(0, 2)", "center", "bottom"),
                                (2*SIZE, 2*SIZE, "(1, 2)", "center", "bottom")]:
        shiftX = -0.12 if ha == "right" else 0.0
        shiftY = -0.12 if va == "top" else 0.12 if va == "bottom" else 0.0
        ax.text(x + shiftX, y + shiftY, label, ha=ha, va=va, fontsize=16)

    for suffix in (".svg", ".pdf"):
        fig.savefig(outdir/f"ffpm_convergence_setup{suffix}", bbox_inches="tight", pad_inches=0.05)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", type=Path, default=Path.cwd(), help="the output directory of the images")
    drawSetup(parser.parse_args().outdir.resolve())


if __name__ == "__main__":
    main()
