#!/usr/bin/env python3

# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Sketches of the axisymmetric test cases in the meridian plane (x = R, y = Z, rotated about the
y-axis), written as reproducible svg files to results/<case>_sketch.svg:
- patch: the homogeneous patch with the exact displacement as Dirichlet data,
- annulus: a thick-walled cylinder under internal pressure in plane strain,
- plate: the clamped circular plate (thickness exaggerated) with the load on the top face.
Usage: python3 sketch.py [--output-dir results]
"""

import argparse
from pathlib import Path

import numpy as np

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

matplotlib.use("Agg")
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["cmr10"],
        "mathtext.fontset": "cm",
        "axes.unicode_minus": False,
        "axes.formatter.use_mathtext": True,
    }
)

SOLID, GRID, AXIS, LOAD, DIRICHLET = "#d9a066", "0.55", "0.25", "C0", "C3"


def saveSketch(fig, fileName):
    """Saves an svg without date and with a fixed hash salt (reproducible output)"""
    plt.rcParams["svg.hashsalt"] = "dumux-solidmechanics-rotationalextrusion"
    metadata = {"Date": None} if str(fileName).endswith(".svg") else {}
    fig.savefig(fileName, metadata=metadata, bbox_inches="tight", dpi=150)
    plt.close(fig)


def drawBlock(ax, lowerLeft, upperRight, cells):
    """A structured block of quadrilaterals"""
    (x0, y0), (x1, y1) = lowerLeft, upperRight
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=SOLID, edgecolor="k", lw=1.0))
    for x in np.linspace(x0, x1, cells[0] + 1)[1:-1]:
        ax.plot([x, x], [y0, y1], color=GRID, lw=0.4)
    for y in np.linspace(y0, y1, cells[1] + 1)[1:-1]:
        ax.plot([x0, x1], [y, y], color=GRID, lw=0.4)


def drawAxis(ax, y0, y1, label=True):
    """The rotation axis R = 0 with the direction of rotation"""
    ax.plot([0.0, 0.0], [y0, y1], color=AXIS, lw=1.0, ls="-.")
    top = y1 - 0.02 * (y1 - y0)
    ax.add_patch(
        FancyArrowPatch(
            (-0.06, top),
            (0.06, top),
            connectionstyle="arc3,rad=0.6",
            arrowstyle="->",
            mutation_scale=10,
            color=AXIS,
            lw=0.8,
        )
    )
    if label:
        ax.text(0.03, y1, "axis $R = 0$", fontsize=10, va="bottom")


def drawHatch(ax, x, y0, y1, width=0.03):
    """A clamped (fixed) face at R = x, hatched on its outer side"""
    ax.plot([x, x], [y0, y1], color=DIRICHLET, lw=2.0)
    for y in np.linspace(y0, y1, 6):
        ax.plot([x, x + width], [y, y + 0.4 * width], color=DIRICHLET, lw=0.8)


def drawPlate(ax):
    """The clamped circular plate with the load on the top face"""
    thickness, scale = 0.05, 4.0
    half = 0.5 * thickness * scale
    drawBlock(ax, (0.0, -half), (1.0, half), (20, 4))
    drawAxis(ax, -half - 0.04, 0.35)
    drawHatch(ax, 1.0, -half, half)
    for x in np.linspace(0.05, 0.95, 10):
        ax.annotate(
            "",
            xy=(x, half),
            xytext=(x, half + 0.12),
            arrowprops={"arrowstyle": "->", "color": LOAD},
        )
    ax.plot([0.0, 1.0], [half + 0.12] * 2, color=LOAD, lw=0.8)
    ax.text(
        0.5,
        half + 0.15,
        r"load $F = 1\,\mathrm{N/m^2}$ in $-z$",
        color=LOAD,
        fontsize=10,
        ha="center",
    )
    ax.text(
        1.05,
        0.0,
        "clamped:\n$\\mathbf{u} = \\mathbf{0}$",
        color=DIRICHLET,
        fontsize=10,
        va="center",
    )
    ax.text(-0.04, -0.03, "$u_R = 0$", color=DIRICHLET, fontsize=10, ha="right")
    ax.plot([0.0, 1.0], [0.0, 0.0], color="k", lw=0.8, ls="--")
    ax.text(0.5, -half - 0.06, "traction-free", fontsize=10, ha="center", va="top")
    ax.text(
        0.5,
        -half - 0.12,
        "midplane $Z = 0$ (dashed): $w(R)$ vs. Mindlin-Reissner",
        fontsize=10,
        ha="center",
        va="top",
    )
    ax.annotate(
        "",
        xy=(0.0, -half - 0.22),
        xytext=(1.0, -half - 0.22),
        arrowprops={"arrowstyle": "<->", "color": "k", "lw": 0.8},
    )
    ax.text(
        0.5,
        -half - 0.26,
        r"$R_p = 1\,\mathrm{m}$, $t = 0.05\,\mathrm{m}$ (drawn $4\times$)"
        "\n"
        r"$E = 10^6\,\mathrm{Pa}$, $\nu = 0.3$",
        fontsize=10,
        ha="center",
        va="top",
    )
    ax.set_xlim(-0.25, 1.35)
    ax.set_ylim(-0.56, 0.42)


def drawPatch(ax):
    """The homogeneous patch with the exact displacement as Dirichlet data"""
    drawBlock(ax, (0.0, -0.5), (1.0, 0.5), (4, 4))
    drawAxis(ax, -0.55, 0.65, label=False)
    for x0, y0, x1, y1 in ((0, 0.5, 1, 0.5), (0, -0.5, 1, -0.5), (1, -0.5, 1, 0.5)):
        ax.plot([x0, x1], [y0, y1], color=DIRICHLET, lw=2.0)
    ax.text(
        1.06,
        0.0,
        "$u_R = \\varepsilon_R R$\n$u_Z = \\varepsilon_Z Z$",
        color=DIRICHLET,
        fontsize=10,
        va="center",
    )
    ax.text(-0.04, 0.0, "$u_R = 0$", color=DIRICHLET, fontsize=10, ha="right")
    ax.text(0.5, -0.6, "exact iff the hoop term is correct", fontsize=10, ha="center", va="top")
    ax.set_xlim(-0.35, 1.55)
    ax.set_ylim(-0.75, 0.75)


def drawAnnulus(ax):
    """The annulus: thick-walled cylinder under internal pressure in plane strain"""
    drawBlock(ax, (1.0, 0.0), (2.0, 0.5), (4, 2))
    drawAxis(ax, -0.15, 0.65, label=False)
    for y in (0.0, 0.5):
        ax.plot([1.0, 2.0], [y, y], color=DIRICHLET, lw=2.0)
    ax.text(1.5, 0.56, "$u_Z = 0$, no shear", color=DIRICHLET, fontsize=10, ha="center")
    ax.text(1.5, -0.1, "$u_Z = 0$, no shear", color=DIRICHLET, fontsize=10, ha="center")
    for y in np.linspace(0.06, 0.44, 5):
        ax.annotate(
            "", xy=(1.0, y), xytext=(0.82, y), arrowprops={"arrowstyle": "->", "color": LOAD}
        )
    ax.text(0.78, 0.25, "$p$", color=LOAD, fontsize=10, ha="right", va="center")
    ax.text(2.05, 0.25, "traction-\nfree", fontsize=10, va="center")
    ax.text(
        1.5,
        -0.2,
        "$R_i = 1$, $R_o = 2$: Lam$\\acute{e}$ (plane strain)",
        fontsize=10,
        ha="center",
        va="top",
    )
    ax.set_xlim(-0.2, 2.5)
    ax.set_ylim(-0.75, 0.75)


CASES = {
    "patch": (drawPatch, "homogeneous patch", (4.2, 3.6)),
    "annulus": (drawAnnulus, "annulus (thick-walled cylinder)", (6.0, 3.6)),
    "plate": (drawPlate, "clamped circular plate", (6.5, 3.6)),
}


def main():
    """Draws each case into its own file"""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--output-dir", default=Path(__file__).resolve().parent / "results", type=Path
    )
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for name, (draw, title, size) in CASES.items():
        fig, ax = plt.subplots(figsize=size)
        draw(ax)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title, fontsize=11)
        fileName = args.output_dir / f"{name}_sketch.svg"
        saveSketch(fig, fileName)
        print(f"Wrote {fileName}")


if __name__ == "__main__":
    main()
