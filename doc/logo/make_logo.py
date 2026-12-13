"""Draw the mgu logo from a grid mgu builds.

An equilateral triangle is meshed into triangles, which are drawn with their
Voronoi cells; the logo is the mark beside the name, in white for a dark
background such as the web pages' sidebar, and the icon is the mark alone.
Writes the SVG and PNG files beside this script.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "python"))
import mgu  # noqa: E402

# the colors of the triangles, the Voronoi cells, and their fill
NAVY, TEAL, PALE = "#0b3c5d", "#2a9d8f", "#d8eef3"
# the triangle's corners and the spacing of points along its sides
CORNERS = [(0.0, 0.0), (1.0, 0.0), (0.5, 0.75**0.5)]
SPACING = 0.2
# the PNGs' resolution, dots per inch
DPI = 300
# make the SVG's text paths, so it needs no font, and its ids fixed, so a
# redraw changes only what was changed
plt.rcParams["svg.fonttype"] = "path"
plt.rcParams["svg.hashsalt"] = "mgu"


def mark(ax, scale):
    """Draw the triangles and their Voronoi cells, lines scale times the
    logo's widths."""
    geometry = mgu.Geometry()
    geometry.add_polygon(CORNERS, spacing=SPACING, marker=1)
    mesh = mgu.generate(
        geometry, maximum_area=0.02, minimum_angle=30.0, conforming_delaunay=True
    )
    for grid, face, edge, width in (
        (mgu.voronoi_grid(mesh), PALE, TEAL, 1.0),
        (mgu.triangle_grid(mesh, "centroid"), "none", NAVY, 0.8),
    ):
        ax.add_collection(
            PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                facecolors=face,
                edgecolors=edge,
                linewidths=width * scale,
                joinstyle="round",
            )
        )


def save(fig, name):
    for suffix in ("svg", "png"):
        fig.savefig(
            HERE / f"{name}.{suffix}",
            dpi=DPI,
            transparent=True,
            bbox_inches="tight",
            pad_inches=0.02,
            # no date, so a redraw of the same logo is the same file
            metadata={"Date": None},
        )
    plt.close(fig)


# the logo: the mark and the name, on light and dark backgrounds
for name, color in (("mgu-logo", NAVY), ("mgu-logo-white", "white")):
    fig = plt.figure(figsize=(4.8, 2.0))
    ax = fig.add_axes((0, 0, 1, 1))
    mark(ax, 1.0)
    ax.text(
        1.15,
        0.32,
        "mgu",
        fontsize=58,
        fontweight="bold",
        color=color,
        family="DejaVu Sans",
        va="center",
    )
    ax.set_xlim(-0.05, 2.15)
    ax.set_ylim(-0.03, 0.9)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, name)

# the icon: the mark alone, with heavier lines that hold at a small size
fig = plt.figure(figsize=(2.0, 2.0))
ax = fig.add_axes((0, 0, 1, 1))
mark(ax, 2.0)
ax.set_xlim(-0.03, 1.03)
ax.set_ylim(-0.1, 0.96)
ax.set_aspect("equal")
ax.axis("off")
save(fig, "mgu-icon")
