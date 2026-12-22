"""
Make the user guide's figures and the values its text quotes.

Takes the example valley's meshes and grid from valley.py, which the guide
prints, so its example is the code that made the figures; uses the library
`pixi run build` installs, and writes the figures to Figures/ and the quoted
values to values.tex, so the guide rebuilds from the repository alone.
"""

import ast
import dataclasses
import re
import sys
import tempfile
import warnings
from pathlib import Path

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm, to_rgba
from matplotlib.patches import Patch, Polygon, Rectangle
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "python"))

import basins  # noqa: E402
import dipping_fault  # noqa: E402
import dipping_flow  # noqa: E402
import gallery  # noqa: E402
import lloyd_square  # noqa: E402
import mgu  # noqa: E402
import uniform_flow  # noqa: E402
import valley  # noqa: E402
import valley_existing  # noqa: E402
import valley_model  # noqa: E402
import valley_split  # noqa: E402
import well_flow  # noqa: E402
from valley import (  # noqa: E402
    AQUIFER,
    BASE_EAST,
    BASE_WEST,
    BOUNDARY,
    BOUNDARY_MARKER,
    BOUNDARY_SPACING,
    CLAY_EDGE,
    CLAY_RAISE,
    CLAY_THICKNESS,
    FAULT,
    FAULT_SPACING,
    HYBRID_DISTANCE,
    IMPROVE_ANGLE,
    LAKE,
    LAKE_AREA,
    LAKE_DEPTH,
    LAKE_MARKER,
    LAKE_REGION,
    LAKE_SPACING,
    LLOYD_SWEEPS,
    MAXIMUM_ANGLE,
    MAXIMUM_AREA,
    MINIMUM_ANGLE,
    MINIMUM_THICKNESS,
    RIDGE_HEIGHT,
    RIDGE_Y,
    RIVER_MARKER,
    RIVER_MOUTH_ELEVATION,
    RIVER_SPACING,
    SCREEN_BOTTOM,
    SCREEN_TOP,
    TRIBUTARY,
    UPPER_BOTTOM,
    WELL_AREA,
    WELL_POINTS,
    WELL_RADIUS,
    WELL_REGION,
    WELLS,
    boundary_cells,
    connections,
    delaunay_improved,
    delaunay_refined,
    face_grid,
    face_mesh,
    features,
    ghost_nodes,
    grid,
    hfb_pairs,
    hybrid,
    hybrid_ghost_nodes,
    improved,
    lake_below,
    lake_cells,
    layers,
    mesh,
    quality,
    refined,
    revised,
    screens,
    shore_faces,
    stream_cells,
    triangle_layers,
    well_cells,
)

FIGURES = HERE / "Figures"
# the resolution of the figures' PNG copies, for the web pages
PNG_DPI = 150


# the axis limits of a valley panel: a margin around the boundary
_x, _y = np.array(BOUNDARY, dtype=float).T
MARGIN = 100.0
X_LIMITS = (_x.min() - MARGIN, _x.max() + MARGIN)
Y_LIMITS = (_y.min() - MARGIN, _y.max() + MARGIN)
# the sides of the square close-ups around a well and at the confluence, in
# meters
WELL_WINDOW = 600.0
RIVER_WINDOW = 800.0
# a window on the lake's shore at its east corner, (x, y, side) in meters
LAKE_WINDOW = (1500.0, 5400.0, 600.0)
# the window on the confluence, where the tributary joins the river
CONFLUENCE_WINDOW = (*TRIBUTARY[-1], RIVER_WINDOW)

REGION_NAMES = {AQUIFER: "Aquifer", LAKE_REGION: "Lake", WELL_REGION: "Well ring"}
REGION_COLORS = {AQUIFER: "#e8e3d3", LAKE_REGION: "#a6cee3", WELL_REGION: "#fdbf6f"}

# tick labels with thousands separators, as the text writes numbers
THOUSANDS = FuncFormatter(lambda value, _: f"{value:,.0f}")


def draw_mesh(ax, mesh, highlight=None):
    """Draw the triangles colored by region, the river, and the wells."""
    regions = mesh.attributes[:, 0].astype(int)
    colors = [REGION_COLORS[region] for region in regions]
    if highlight is not None:
        colors = [
            to_rgba("#e31a1c") if over else color
            for over, color in zip(highlight, colors, strict=True)
        ]
    triangles = PolyCollection(
        mesh.vertices[mesh.triangles],
        facecolors=colors,
        edgecolors="0.35",
        linewidths=0.15,
    )
    ax.add_collection(triangles)
    for segment, marker in zip(mesh.segments, mesh.segment_markers, strict=True):
        if marker == RIVER_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="#1f78b4", lw=1.0)
    for x, y in WELLS:
        ax.plot(x, y, marker="o", color="black", ms=2.5, ls="none")
    ax.xaxis.set_major_formatter(THOUSANDS)
    ax.yaxis.set_major_formatter(THOUSANDS)
    ax.set_aspect("equal")
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)


def centroids(mesh):
    """The centroid of each triangle."""
    return mesh.vertices[mesh.triangles].mean(axis=1)


def in_window(points, window):
    """Whether each point is inside a square window (x, y, side)."""
    x, y, side = window
    half = 0.5 * side
    return (np.abs(points[:, 0] - x) <= half) & (np.abs(points[:, 1] - y) <= half)


def choose_windows(mesh):
    """The close-up windows: the well whose window holds the most triangles
    over the maximum angle, the confluence, and the lake's shore."""
    over = centroids(mesh)[mesh.largest_angles() > MAXIMUM_ANGLE]
    wells = [(x, y, WELL_WINDOW) for x, y in WELLS]
    well = max(wells, key=lambda window: in_window(over, window).sum())
    return {"B": well, "C": CONFLUENCE_WINDOW, "D": LAKE_WINDOW}


# the excerpts the guide prints beside the text: the script, and the starts
# of the first and last statements; each runs from any comment just above
# its first statement to the end of its last
EXCERPTS = {
    "geometry": ("valley.py", "geometry = mgu.Geometry()", "geometry.add_polygon(LAKE"),
    "regions": ("valley.py", "for (x, y), attribute", "for x, y in WELLS:"),
    "generate": ("valley.py", "mesh = mgu.generate(", "mesh = mgu.generate("),
    "refine": ("valley.py", "refined = mgu.refine(", "refined = mgu.refine("),
    "improve": ("valley.py", "improved = mgu.improve(", "improved = mgu.improve("),
    "delaunay": ("valley.py", "delaunay_mesh = mgu.generate(", "delaunay_refined ="),
    "voronoi": ("valley.py", "grid = mgu.voronoi_grid(", "disv_cell2d ="),
    "lloyd": ("valley.py", "smoothed = mgu.improve(", "smoothed_grid ="),
    "connections": (
        "valley.py",
        "connections = mgu.cell_connections(",
        "connections =",
    ),
    "splitlayers": ("gallery.py", "distance = np.hypot(", "voronoi_ghost_nodes ="),
    "quadtreelayers": (
        "gallery.py",
        "quadtree_layers = mgu.stacked_layers(",
        "quadtree_ghost_nodes =",
    ),
    "mergedgrid": ("gallery.py", "columns = round(", "merged_grid ="),
    "mergedvoronoi": ("gallery.py", "outer = [", "merged_voronoi_grid ="),
    "squares": ("valley.py", "square_columns = round(", "cut_squares ="),
    "turned": ("gallery.py", "TURNED_ANGLE = ", "turned_grid = mgu.structured_grid("),
    "turnedgraded": (
        "gallery.py",
        "def in_frame(",
        "turned_graded_grid = mgu.structured_grid(",
    ),
    "graded": ("valley.py", "def spans_across(", "graded_active ="),
    "quadtree": ("valley.py", "QUADTREE_WELL_LEVEL =", "quadtree = mgu.quadtree_grid("),
    "holes": ("gallery.py", "for name, holes in HOLES", "for name, holes in HOLES"),
    "gisvtk": ("valley.py", "def write_for_gis_and_3d(", "def write_for_gis_and_3d("),
    "hybrid": ("valley.py", "delaunay_improved = mgu.improve(", "hybrid ="),
    "quality": ("valley.py", "quality = {", "quality = {"),
    "hybridghostnodes": (
        "valley.py",
        "land, clay, base = surfaces(",
        "hybrid_gncdata =",
    ),
    "features": ("valley.py", "stream_cells =", "well_cells ="),
    "faces": ("valley.py", "face_geometry = mgu.Geometry()", "lake_cells ="),
    "lake": ("valley.py", "face_land, face_clay, face_base", "lak_connectiondata ="),
    "surfaces": ("valley.py", "def surfaces(", "def surfaces("),
    "layers": ("valley.py", "land_surface, clay_base", "disu = layers.disu"),
    "revised": ("valley.py", "revised = layers.with_elevations(", "revised ="),
    "screens": ("valley.py", "screens = [", "screens = ["),
    "ghostnodes": ("valley.py", "triangles = mgu.triangle_grid(", "gncdata ="),
    "uniformgrid": ("uniform_flow.py", "geometry = mgu.Geometry()", "ghost_nodes ="),
    "uniformrun": ("uniform_flow.py", "def run(", "def run("),
    "dipgrid": ("dipping_flow.py", "rise = np.tan(", "layers = {"),
    "diprun": ("dipping_flow.py", "def run(", "def run("),
    "faultgrid": ("dipping_fault.py", "grid = mgu.structured_grid(", "faults = {"),
    "faultrun": ("dipping_fault.py", "def run(", "def run("),
    "wellgrids": ("well_flow.py", "grids = {", "grids = {"),
    "wellrun": ("well_flow.py", "def run(", "def run("),
    "fieldrefine": ("well_flow.py", "def refine_by_heads(", "def refine_by_heads("),
    "vmrun": ("valley_model.py", "def run(", "def run("),
    "vmrefine": ("valley_model.py", "def refine_by_heads(", "def refine_by_heads("),
    "vssplit": ("valley_split.py", "def far_weights(", "def splits("),
    "existing": ("valley_existing.py", "def read(", "def read("),
    "basins": ("basins.py", "def join_basins(", "grid = mgu.voronoi_grid("),
    "basinfaces": (
        "gallery.py",
        "basin_rings = rings(",
        "face_joined_grid =",
    ),
    "gis": ("valley_gis.py", "columns = {", "for well in mgu.read_features("),
    "shapefile": ("valley_gis.py", "streams = mgu.read_shapefile(", "streams ="),
}


def check_names():
    """Raise ValueError if the guide names a Python or C function that the
    module or the C header does not have."""
    text = (HERE / "modflow-grid-utils.tex").read_text().replace("\\_", "_")
    header = (HERE.parents[1] / "src" / "mgu.h").read_text()
    declared = set(re.findall(r"\b(mgu_\w+)\(", header))
    missing = [
        n for n in re.findall(r"\bmgu\.(?!h\b)(\w+)", text) if not hasattr(mgu, n)
    ]
    missing += [n for n in re.findall(r"\b(mgu_\w+)", text) if n not in declared]
    if missing:
        raise ValueError(f"the guide names functions that do not exist: {missing}")


def excerpt_lines():
    """The first and last line of each excerpt, as the guide's macros, for
    \\VerbatimInput and for the text that cites the full listings."""
    values = {}
    for name, (script, first, last) in EXCERPTS.items():
        text = (HERE / script).read_text()
        lines = text.splitlines()
        statements = ast.parse(text).body

        def find(start, statements=statements, script=script):
            found = [s for s in statements if lines[s.lineno - 1].startswith(start)]
            if len(found) != 1:
                raise ValueError(
                    f"{script} has {len(found)} statements starting {start!r}"
                )
            return found[0]

        statement = find(first)
        # a decorated function starts at its first decorator
        begin = min(
            [statement.lineno]
            + [d.lineno for d in getattr(statement, "decorator_list", [])]
        )
        while begin > 1 and lines[begin - 2].lstrip().startswith("#"):
            begin -= 1
        end = find(last).end_lineno
        if end < begin:
            raise ValueError(f"excerpt {name} ends before it starts")
        values[f"excerpt{name}first"] = begin
        values[f"excerpt{name}last"] = end
    return values


def over_in(mesh, limit, window):
    """The number of triangles over an angle whose centroids are in a
    window."""
    return int(in_window(centroids(mesh)[mesh.largest_angles() > limit], window).sum())


def show_window(ax, window, letter):
    """Outline a close-up window on a valley panel, with its letter."""
    x, y, side = window
    ax.add_patch(
        Rectangle(
            (x - 0.5 * side, y - 0.5 * side),
            side,
            side,
            fill=False,
            edgecolor="black",
            lw=0.9,
        )
    )
    ax.text(
        x + 0.5 * side + 60,
        y + 0.5 * side,
        letter,
        fontsize=8,
        fontweight="bold",
        va="top",
    )


def zoom(ax, window):
    """Limit a panel to a close-up window."""
    x, y, side = window
    ax.set_xlim(x - 0.5 * side, x + 0.5 * side)
    ax.set_ylim(y - 0.5 * side, y + 0.5 * side)


def plain_axes(fig, frame=True):
    """Leave the coordinates off the panels of a figure that shows a concept
    rather than a place, and their frames too unless frame is true."""
    for ax in fig.axes:
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("")
        ax.set_ylabel("")
        for spine in ax.spines.values():
            spine.set_visible(frame)


def explanation(fig, handles, columns=None):
    """The explanation below the panels, in one row unless the columns are
    given."""
    legend = fig.legend(
        handles=handles,
        labels=[h.get_label() for h in handles],
        loc="outside lower center",
        ncols=columns or len(handles),
        title="EXPLANATION",
        frameon=False,
    )
    legend.get_title().set_fontweight("bold")


def save(fig, name):
    """Save a figure with the axis labels of its panels aligned."""
    fig.align_labels()
    # the layout leaves no room for the panel headings, which are text above
    # the panels, so the saved figure is cropped to everything drawn
    fig.savefig(FIGURES / name, bbox_inches="tight", pad_inches=0.05)
    save_png(fig, name)


def save_png(fig, name):
    """Save a PNG copy of a figure for the guide's web pages."""
    path = (FIGURES / name).with_suffix(".png")
    fig.savefig(path, dpi=PNG_DPI, bbox_inches="tight", pad_inches=0.05)


def well_handle():
    return plt.Line2D(
        [], [], color="black", marker="o", ms=2.5, ls="none", label="Pumping well"
    )


# the height, in inches, and the width ratio at which a valley panel and
# three close-ups beside it end together
VALLEY_FIGURE_HEIGHT = 7.5
VALLEY_FIGURE_RATIO = 1.6
# the headings of the close-up windows
WINDOW_HEADINGS = {
    "B": "Around a well",
    "C": "At the confluence",
    "D": "On the lake's shore",
}


def valley_and_windows():
    """A figure with the valley in A and its three close-ups beside it."""
    fig, axd = plt.subplot_mosaic(
        [["A", "B"], ["A", "C"], ["A", "D"]],
        figsize=(6.7, VALLEY_FIGURE_HEIGHT),
        width_ratios=[VALLEY_FIGURE_RATIO, 1.0],
        layout="constrained",
    )
    # the valley keeps equal scales by widening its x range, so its panel is
    # as tall as the three close-ups
    axd["A"].set_adjustable("datalim")
    return fig, axd


def mesh_figure(mesh, windows):
    """The generated mesh of the valley, with close-ups of a well, the confluence,
    and the lake's shore."""
    with styles.USGSMap():
        fig, axd = valley_and_windows()
        draw_mesh(axd["A"], mesh)
        for letter, window in windows.items():
            show_window(axd["A"], window, letter)
        styles.heading(ax=axd["A"], letter="A", heading="Valley")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        styles.xlabel(ax=axd["A"], label="x, in meters")
        for letter, heading in WINDOW_HEADINGS.items():
            draw_mesh(axd[letter], mesh)
            zoom(axd[letter], windows[letter])
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
        styles.xlabel(ax=axd["D"], label="x, in meters")
        handles = [
            Patch(facecolor=REGION_COLORS[region], edgecolor="0.35", label=name)
            for region, name in REGION_NAMES.items()
        ]
        handles += [plt.Line2D([], [], color="#1f78b4", label="Stream"), well_handle()]
        explanation(fig, handles)
        save(fig, "generated_mesh.pdf")
        plt.close(fig)


def over_handles(limit, regions):
    """The explanation of a figure of triangles over an angle, with the
    regions its panels show."""
    return [
        Patch(facecolor="#e31a1c", label=f"Angle over {limit:g} degrees"),
        *(
            Patch(
                facecolor=REGION_COLORS[region],
                edgecolor="0.35",
                label=REGION_NAMES[region],
            )
            for region in regions
        ),
        plt.Line2D([], [], color="#1f78b4", label="Stream"),
        well_handle(),
    ]


def refine_figure(mesh, refined, windows):
    """Triangles over the maximum angle before and after refining."""
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"]], figsize=(6.7, 6.0), layout="constrained"
        )
        for letter, item, heading in (
            ("A", mesh, "Generated"),
            ("B", refined, "Refined"),
        ):
            draw_mesh(
                axd[letter], item, highlight=item.largest_angles() > MAXIMUM_ANGLE
            )
            for window_letter, window in windows.items():
                show_window(axd[letter], window, window_letter)
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
            styles.xlabel(ax=axd[letter], label="x, in meters")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        explanation(fig, over_handles(MAXIMUM_ANGLE, (LAKE_REGION,)))
        save(fig, "refined_mesh.pdf")
        plt.close(fig)


# a smallest angle below the generated mesh's, which improving may trade for
# fewer triangles over the improving angle, in degrees
TRADED_ANGLE = 25.0


def smallest_angle(mesh):
    """The smallest angle of a mesh in degrees."""
    corners = mesh.vertices[mesh.triangles]
    smallest = 180.0
    for corner in range(3):
        to_next = corners[:, (corner + 1) % 3] - corners[:, corner]
        to_previous = corners[:, (corner + 2) % 3] - corners[:, corner]
        cross = np.abs(
            to_next[:, 0] * to_previous[:, 1] - to_next[:, 1] * to_previous[:, 0]
        )
        dot = (to_next * to_previous).sum(axis=1)
        smallest = min(smallest, np.degrees(np.arctan2(cross, dot)).min())
    return smallest


def obtuse_kinds(mesh, limit):
    """The angles over the limit at a boundary point where two triangles
    meet, at another vertex that does not move (on a segment, or a well),
    and at a vertex that moves."""
    triangle_count = np.bincount(mesh.triangles.ravel(), minlength=len(mesh.vertices))
    on_boundary = np.zeros(len(mesh.vertices), dtype=bool)
    for triangle, corners in enumerate(mesh.triangles):
        for corner in range(3):
            if mesh.neighbors[triangle, corner] == -1:
                on_boundary[corners[(corner + 1) % 3]] = True
                on_boundary[corners[(corner + 2) % 3]] = True
    fixed = on_boundary.copy()
    fixed[mesh.segments.ravel()] = True
    fixed[mesh.fixed_vertices] = True
    kinds = {"boundary": 0, "fixed": 0, "free": 0}
    points = mesh.vertices[mesh.triangles]
    for triangle, corners in enumerate(mesh.triangles):
        for corner in range(3):
            at = points[triangle, corner]
            to_next = points[triangle, (corner + 1) % 3] - at
            to_previous = points[triangle, (corner + 2) % 3] - at
            angle = np.degrees(
                np.arctan2(
                    abs(to_next[0] * to_previous[1] - to_next[1] * to_previous[0]),
                    to_next @ to_previous,
                )
            )
            if angle <= limit:
                continue
            vertex = corners[corner]
            if on_boundary[vertex] and triangle_count[vertex] == 2:
                kinds["boundary"] += 1
            elif fixed[vertex]:
                kinds["fixed"] += 1
            else:
                kinds["free"] += 1
    return kinds


def improve_figure(refined, improved, traded, windows):
    """Triangles over the improving angle before and after improving, keeping
    the smallest angle and with a lower one."""
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B", "C"]], figsize=(6.7, 4.6), layout="constrained"
        )
        panels = (
            ("A", refined, "Refined"),
            ("B", improved, "Improved"),
            ("C", traded, f"Improved, {TRADED_ANGLE:g}\u00b0 minimum"),
        )
        for letter, item, heading in panels:
            draw_mesh(
                axd[letter], item, highlight=item.largest_angles() > IMPROVE_ANGLE
            )
            for window_letter in ("B", "C"):
                show_window(axd[letter], windows[window_letter], window_letter)
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
            styles.xlabel(ax=axd[letter], label="x, in meters")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        explanation(fig, over_handles(IMPROVE_ANGLE, (LAKE_REGION,)))
        save(fig, "improved_mesh.pdf")
        plt.close(fig)


# the size of a figure of the three close-ups before and after a step, in
# inches
CLOSE_UP_FIGURE_SIZE = (5.4, 8.2)


def close_up_figure(before, after, windows, limit, steps, name):
    """The close-up windows before and after a step, with the triangles over
    an angle: a row for each window."""
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"], ["C", "D"], ["E", "F"]],
            figsize=CLOSE_UP_FIGURE_SIZE,
            layout="constrained",
        )
        rows = zip(("AB", "CD", "EF"), WINDOW_HEADINGS.items(), strict=True)
        for letters, (window, place) in rows:
            for letter, item, step in zip(letters, (before, after), steps, strict=True):
                draw_mesh(axd[letter], item, highlight=item.largest_angles() > limit)
                zoom(axd[letter], windows[window])
                styles.heading(
                    ax=axd[letter], letter=letter, heading=f"{place}, {step}"
                )
            styles.ylabel(ax=axd[letters[0]], label="y, in meters")
        for letter in ("E", "F"):
            styles.xlabel(ax=axd[letter], label="x, in meters")
        explanation(fig, over_handles(limit, (WELL_REGION, LAKE_REGION)), columns=3)
        save(fig, name)
        plt.close(fig)


def draw_grid(ax, grid, mesh, centers=False):
    """Draw the cells colored by region, the river and the lake's shore, the
    wells, and the cell centers if asked."""
    regions = grid.attributes[:, 0].astype(int)
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors=[REGION_COLORS[region] for region in regions],
            edgecolors="0.35",
            linewidths=0.15,
        )
    )
    for segment, marker in zip(mesh.segments, mesh.segment_markers, strict=True):
        if marker == RIVER_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="#1f78b4", lw=1.0)
        elif marker == LAKE_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="#08306b", lw=0.6, ls="--")
    if centers:
        ax.plot(*grid.centers.T, marker=".", color="0.2", ms=1.2, ls="none")
    for x, y in WELLS:
        ax.plot(x, y, marker="o", color="black", ms=2.5, ls="none")
    ax.xaxis.set_major_formatter(THOUSANDS)
    ax.yaxis.set_major_formatter(THOUSANDS)
    ax.set_aspect("equal")
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)


def voronoi_figure(grid, mesh, windows):
    """The Voronoi grid of the valley, with close-ups of a well, the confluence,
    and the lake's shore."""
    with styles.USGSMap():
        fig, axd = valley_and_windows()
        draw_grid(axd["A"], grid, mesh)
        for letter, window in windows.items():
            show_window(axd["A"], window, letter)
        styles.heading(ax=axd["A"], letter="A", heading="Valley")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        styles.xlabel(ax=axd["A"], label="x, in meters")
        for letter, heading in WINDOW_HEADINGS.items():
            draw_grid(axd[letter], grid, mesh, centers=True)
            zoom(axd[letter], windows[letter])
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
        styles.xlabel(ax=axd["D"], label="x, in meters")
        handles = [
            Patch(facecolor=REGION_COLORS[region], edgecolor="0.35", label=name)
            for region, name in REGION_NAMES.items()
        ]
        handles += [
            plt.Line2D([], [], color="#1f78b4", label="Stream"),
            plt.Line2D([], [], color="#08306b", lw=0.6, ls="--", label="Lake shore"),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
            well_handle(),
        ]
        explanation(fig, handles, columns=4)
        save(fig, "voronoi_grid.pdf")
        plt.close(fig)


# the sweeps of Lloyd's algorithm drawn in the close-ups, and the window
LLOYD_SHOWN = (0, 1, LLOYD_SWEEPS)
LLOYD_WINDOW = "C"
# the side of the close-up of smoothing, in meters, small enough that each
# cell's center and centroid can be told apart
LLOYD_SIDE = 300.0


def cell_centroids(grid):
    """The centroid of each cell."""
    centroids = np.empty((len(grid.cells), 2))
    for index, cell in enumerate(grid.cells):
        x, y = grid.vertices[cell].T
        cross = x * np.roll(y, -1) - np.roll(x, -1) * y
        area = 0.5 * cross.sum()
        centroids[index] = (
            ((x + np.roll(x, -1)) * cross).sum() / (6.0 * area),
            ((y + np.roll(y, -1)) * cross).sum() / (6.0 * area),
        )
    return centroids


def cell_offsets(grid, mesh):
    """The distance from each cell's center to its centroid, divided by the
    square root of its area, or nan for a cell on the boundary."""
    offsets = np.full(len(grid.cells), np.nan)
    boundary = set(np.unique(mesh.segments[mesh.segment_markers == BOUNDARY_MARKER]))
    for index, cell in enumerate(grid.cells):
        if index in boundary:
            continue
        x, y = grid.vertices[cell].T
        cross = x * np.roll(y, -1) - np.roll(x, -1) * y
        area = 0.5 * cross.sum()
        cx = ((x + np.roll(x, -1)) * cross).sum() / (6.0 * area)
        cy = ((y + np.roll(y, -1)) * cross).sum() / (6.0 * area)
        center = grid.centers[index]
        offsets[index] = np.hypot(cx - center[0], cy - center[1]) / np.sqrt(abs(area))
    return offsets


def misalignment(mesh):
    """The mean angle, in degrees, between the line joining neighboring
    triangles' centroids and the normal of their shared edge."""
    report = mgu.grid_quality(mgu.triangle_grid(mesh, "centroid"))
    return report.nonorthogonal_angles.mean()


def lloyd_figure(windows):
    """Voronoi cells shaded by their centroid offsets after successive sweeps
    of Lloyd's algorithm, and the mean and largest offset by sweep."""
    sweeps = np.arange(LLOYD_SWEEPS + 1)
    offsets = [
        mgu.centroid_offsets(
            mgu.improve(
                delaunay_refined, smoothing="voronoi", iterations=n, tolerance=0.0
            )
        )
        for n in sweeps
    ]
    mean, largest = np.array(offsets).T
    # the full step of Lloyd's algorithm, for comparison
    full = np.array(
        [
            mgu.centroid_offsets(
                mgu.improve(
                    delaunay_refined,
                    smoothing="voronoi",
                    iterations=n,
                    tolerance=0.0,
                    damping=1.0,
                )
            )[0]
            for n in sweeps
        ]
    )
    window = (*windows[LLOYD_WINDOW][:2], LLOYD_SIDE)
    with styles.USGSMap():
        fig = plt.figure(figsize=(7.0, 7.4), layout="constrained")
        axd = fig.subplot_mosaic([["A", "B"], ["C", "D"]])
        limits = (0.0, 0.25)
        for letter, n in zip("ABC", LLOYD_SHOWN, strict=True):
            mesh_n = mgu.improve(
                delaunay_refined, smoothing="voronoi", iterations=n, tolerance=0.0
            )
            grid_n = mgu.voronoi_grid(mesh_n)
            ax = axd[letter]
            shading = PolyCollection(
                [grid_n.vertices[cell] for cell in grid_n.cells],
                array=cell_offsets(grid_n, mesh_n),
                cmap="YlOrBr",
                edgecolors="0.4",
                linewidths=0.2,
            )
            shading.set_clim(*limits)
            ax.add_collection(shading)
            # the centers before smoothing, from which the centers moved
            if n:
                ax.plot(
                    *delaunay_refined.vertices.T,
                    marker="o",
                    color="0.6",
                    ms=2.0,
                    ls="none",
                )
            # each center joined to its cell's centroid, which smoothing
            # moves it toward
            centroids = cell_centroids(grid_n)
            for center, centroid in zip(grid_n.centers, centroids):
                ax.plot(*np.array([center, centroid]).T, color="black", lw=0.5)
            ax.plot(
                *centroids.T,
                marker="o",
                mfc="white",
                mec="black",
                mew=0.5,
                ms=2.5,
                ls="none",
            )
            ax.plot(*grid_n.centers.T, marker="o", color="black", ms=2.0, ls="none")
            draw_streams_and_lake(ax, mesh_n)
            ax.set_aspect("equal")
            zoom(ax, window)
            ax.xaxis.set_major_formatter(THOUSANDS)
            ax.yaxis.set_major_formatter(THOUSANDS)
            heading = (
                "Not smoothed" if n == 0 else f"{n} pass" + ("es" if n > 1 else "")
            )
            styles.heading(ax=ax, letter=letter, heading=heading)
            if letter == "C":
                styles.xlabel(ax=ax, label="x, in meters")
            else:
                ax.set_xticklabels([])
            if letter == "B":
                ax.set_yticklabels([])
            else:
                styles.ylabel(ax=ax, label="y, in meters")
        bar = fig.colorbar(
            shading, ax=[axd["A"], axd["B"]], location="right", shrink=0.8
        )
        bar.set_label("Centroid offset, dimensionless")
        explanation(
            fig,
            [
                plt.Line2D(
                    [],
                    [],
                    color="black",
                    marker="o",
                    ms=3,
                    ls="none",
                    label="Cell center",
                ),
                plt.Line2D(
                    [],
                    [],
                    color="black",
                    marker="o",
                    mfc="white",
                    ms=3,
                    ls="none",
                    label="Cell centroid",
                ),
                plt.Line2D(
                    [],
                    [],
                    color="0.6",
                    marker="o",
                    ms=3,
                    ls="none",
                    label="Cell center before smoothing",
                ),
            ],
        )
    with styles.USGSPlot():
        ax = axd["D"]
        ax.plot(sweeps, mean, color="#1f78b4", label="Mean")
        ax.plot(sweeps, largest, color="#e31a1c", ls="--", label="Largest")
        ax.plot(sweeps, full, color="#1f78b4", ls=":", label="Mean, full step")
        ax.set_xlim(0, LLOYD_SWEEPS)
        ax.set_ylim(0.0, None)
        styles.heading(ax=ax, letter="D", heading="Offsets inside the valley")
        styles.xlabel(ax=ax, label="Smoothing passes")
        styles.ylabel(ax=ax, label="Centroid offset, dimensionless")
        styles.graph_legend(ax=ax, loc="center right")
    save(fig, "lloyd.pdf")
    plt.close(fig)
    return mean, largest, full


# the fill of each number of sides in the square smoothed by Lloyd's
# algorithm, with 4 or fewer and 8 or more sides drawn as 4 and 8
SIDE_COLORS = {4: "#2166ac", 5: "#92c5de", 6: "white", 7: "#f4a582", 8: "#b2182b"}
SIDE_LABELS = {
    4: "4 or fewer sides",
    5: "5 sides",
    6: "6 sides (hexagon)",
    7: "7 sides",
    8: "8 or more sides",
}


def side_counts(n):
    """The number of the square's cells off the boundary with 4 or fewer, 5,
    6, 7, and 8 or more sides after n passes."""
    grid_n = lloyd_square.grids[n]
    sides = np.clip([len(cell) for cell in grid_n.cells], 4, 8)
    sides = sides[lloyd_square.inside(lloyd_square.smoothed[n])]
    return {k: int((sides == k).sum()) for k in SIDE_COLORS}


def lloyd_square_figure():
    """The Voronoi grid of a square shaded by each cell's number of sides
    after several numbers of passes of Lloyd's algorithm."""
    fractions = {}
    offsets = {}
    with styles.USGSMap():
        fig = plt.figure(figsize=(6.5, 7.0), layout="constrained")
        axd = fig.subplot_mosaic([["A", "B"], ["C", "D"]])
        for letter, n in zip("ABCD", lloyd_square.PASSES, strict=True):
            mesh_n = lloyd_square.smoothed[n]
            grid_n = lloyd_square.grids[n]
            inside = lloyd_square.inside(mesh_n)
            sides = np.clip([len(cell) for cell in grid_n.cells], 4, 8)
            colors = [
                SIDE_COLORS[k] if keep else "0.85"
                for k, keep in zip(sides, inside, strict=True)
            ]
            ax = axd[letter]
            ax.add_collection(
                PolyCollection(
                    [grid_n.vertices[cell] for cell in grid_n.cells],
                    facecolors=colors,
                    edgecolors="0.25",
                    linewidths=0.4,
                )
            )
            ax.plot(
                *grid_n.centers[inside].T, marker=".", color="black", ms=1.5, ls="none"
            )
            ax.set_aspect("equal")
            ax.set_xlim(0.0, lloyd_square.SIDE)
            ax.set_ylim(0.0, lloyd_square.SIDE)
            fractions[n] = lloyd_square.hexagons(grid_n, mesh_n)
            offsets[n] = mgu.centroid_offsets(mesh_n)[0]
            heading = (
                "Not smoothed" if n == 0 else f"{n} pass" + ("es" if n > 1 else "")
            )
            styles.heading(
                ax=ax,
                letter=letter,
                heading=f"{heading}, {100 * fractions[n]:.0f} percent hexagons",
            )
            if letter in "CD":
                styles.xlabel(ax=ax, label="x, in meters")
            else:
                ax.set_xticklabels([])
            if letter in "AC":
                styles.ylabel(ax=ax, label="y, in meters")
            else:
                ax.set_yticklabels([])
        handles = [
            Patch(fc=SIDE_COLORS[k], ec="0.25", lw=0.4, label=SIDE_LABELS[k])
            for k in SIDE_COLORS
        ]
        handles.append(Patch(fc="0.85", ec="0.25", lw=0.4, label="On the boundary"))
        explanation(fig, handles, columns=3)
        save(fig, "lloyd_square.pdf")
        plt.close(fig)
    first, *_, last = lloyd_square.PASSES
    middle = lloyd_square.PASSES[1:-1]
    before, after = (side_counts(n) for n in (first, last))
    longer = side_counts(lloyd_square.LONG_PASSES)
    # the text says no cell has fewer than 5 or more than 7 sides at the end
    assert after[4] == after[8] == 0
    # the valley's grid smoothed as long with the full step, for comparison
    valley_hexagons = []
    for n in (first, last):
        mesh_n = mgu.improve(
            delaunay_refined,
            smoothing="voronoi",
            iterations=n,
            tolerance=0.0,
            damping=1.0,
        )
        valley_hexagons.append(lloyd_square.hexagons(mgu.voronoi_grid(mesh_n), mesh_n))
    return {
        "lsqside": f"{lloyd_square.SIDE:,.0f}",
        "lsqspacing": f"{lloyd_square.SPACING:g}",
        "lsqcells": f"{int(lloyd_square.inside(lloyd_square.smoothed[0]).sum())}",
        "lsqpasses": f"{last}",
        "lsqhexbefore": f"{100 * fractions[first]:.0f}",
        "lsqhexone": f"{100 * fractions[middle[0]]:.0f}",
        "lsqpassone": f"{middle[0]}",
        "lsqhextwo": f"{100 * fractions[middle[1]]:.0f}",
        "lsqpasstwo": f"{middle[1]}",
        "lsqhexafter": f"{100 * fractions[last]:.0f}",
        "lsqoffsetbefore": f"{offsets[first]:.3f}",
        "lsqoffsetafter": f"{offsets[last]:.4f}",
        "lsqbeforefive": f"{before[5]}",
        "lsqbeforeseven": f"{before[7]}",
        "lsqbeforeother": f"{before[4] + before[8]}",
        "lsqafterfive": f"{after[5]}",
        "lsqafterseven": f"{after[7]}",
        "lsqlongpasses": f"{lloyd_square.LONG_PASSES}",
        "lsqlongfive": f"{longer[5]}",
        "lsqlongseven": f"{longer[7]}",
        "lsqvalleybefore": f"{100 * valley_hexagons[0]:.0f}",
        "lsqvalleyafter": f"{100 * valley_hexagons[1]:.0f}",
    }


# the close-ups of the grid with the fault and the lake's shore on its faces
FACE_WINDOWS = {
    "B": (3500.0, 2300.0, 600.0),
    "C": (4000.0, 3600.0, 600.0),
    "D": (1300.0, 4700.0, 600.0),
}
FACE_HEADINGS = {
    "B": "At the fault's bend",
    "C": "At the fault's end",
    "D": "At a corner of the lake's shore",
}
FAULT_COLOR = "#e31a1c"


def chain_distance(points, line, closed):
    """The distance from each (x, y) point to a line or polygon."""
    corners = np.asarray(line, dtype=float)
    if closed:
        corners = np.vstack([corners, corners[:1]])
    xy = np.atleast_2d(points)[:, np.newaxis, :]
    starts, step = corners[:-1], np.diff(corners, axis=0)
    along = np.clip(
        np.sum((xy - starts) * step, axis=2) / np.sum(step**2, axis=1), 0, 1
    )
    nearest = starts + along[..., np.newaxis] * step
    return np.hypot(*np.moveaxis(xy - nearest, 2, 0)).min(axis=1)


def faces_on(grid, line, closed):
    """The length of the grid's faces that lie on a line or polygon, and
    the line's length."""
    edges = set()
    for cell in grid.cells:
        for a, b in zip(cell, np.roll(cell, -1), strict=True):
            edges.add((min(a, b), max(a, b)))
    edges = np.array(sorted(edges))
    a, b = grid.vertices[edges[:, 0]], grid.vertices[edges[:, 1]]
    on = (
        (chain_distance(a, line, closed) < 1e-6)
        & (chain_distance(b, line, closed) < 1e-6)
        & (chain_distance(0.5 * (a + b), line, closed) < 1e-6)
    )
    corners = np.asarray(line, dtype=float)
    if closed:
        corners = np.vstack([corners, corners[:1]])
    return np.hypot(*(b - a)[on].T).sum(), np.hypot(*np.diff(corners, axis=0).T).sum()


def draw_face_grid(ax, centers=False):
    """Draw the grid with the fault and the lake's shore on its faces: cells
    colored by region, the lake's by their centers, and the HFB's faces."""
    regions = face_grid.attributes[:, 0].astype(int)
    regions[lake_cells] = LAKE_REGION
    ax.add_collection(
        PolyCollection(
            [face_grid.vertices[cell] for cell in face_grid.cells],
            facecolors=[REGION_COLORS[region] for region in regions],
            edgecolors="0.35",
            linewidths=0.15,
        )
    )
    for segment, marker in zip(
        face_mesh.segments, face_mesh.segment_markers, strict=True
    ):
        if marker == RIVER_MARKER:
            ax.plot(*face_mesh.vertices[segment].T, color="#1f78b4", lw=1.0)
    for first, second in hfb_pairs:
        shared = sorted(set(face_grid.cells[first]) & set(face_grid.cells[second]))
        ax.plot(*face_grid.vertices[shared].T, color=FAULT_COLOR, lw=1.6, ls="--")
    if centers:
        ax.plot(*face_grid.centers.T, marker=".", color="0.2", ms=1.2, ls="none")
    for x, y in WELLS:
        ax.plot(x, y, marker="o", color="black", ms=2.5, ls="none")
    ax.xaxis.set_major_formatter(THOUSANDS)
    ax.yaxis.set_major_formatter(THOUSANDS)
    ax.set_aspect("equal")
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)


def faces_figure():
    """The Voronoi grid of the valley with the fault and the lake's shore on
    its faces, with close-ups of the fault's bend and end and a corner of the
    shore."""
    with styles.USGSMap():
        fig, axd = valley_and_windows()
        draw_face_grid(axd["A"])
        for letter, window in FACE_WINDOWS.items():
            show_window(axd["A"], window, letter)
        styles.heading(ax=axd["A"], letter="A", heading="Valley")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        styles.xlabel(ax=axd["A"], label="x, in meters")
        for letter, heading in FACE_HEADINGS.items():
            draw_face_grid(axd[letter], centers=True)
            zoom(axd[letter], FACE_WINDOWS[letter])
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
        styles.xlabel(ax=axd["D"], label="x, in meters")
        handles = [
            Patch(facecolor=REGION_COLORS[region], edgecolor="0.35", label=name)
            for region, name in REGION_NAMES.items()
        ]
        handles += [
            plt.Line2D([], [], color="#1f78b4", label="Stream"),
            plt.Line2D(
                [], [], color=FAULT_COLOR, lw=1.6, ls="--", label="Fault (HFB faces)"
            ),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
            well_handle(),
        ]
        explanation(fig, handles, columns=4)
        save(fig, "face_grid.pdf")
        plt.close(fig)


# a fault that meets the bottom of a square at a slant, and the spacing of
# its pieces, in meters
SLANTED_FAULT = np.array([(40, 0), (60, 60)], dtype=float)
SLANTED_SPACING = 5.0


def boundary_end_figure():
    """The valley fault's end on the south boundary, and a fault that meets a
    boundary at a slant and turns square to it; returns the values the text
    quotes."""
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (100, 0), (100, 100), (0, 100)], spacing=10.0)
    geometry.add_face_line(SLANTED_FAULT, SLANTED_SPACING)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", mgu.MguWarning)
        mesh = mgu.generate(geometry, maximum_area=20.0, conforming_delaunay=True)
    message = next(str(w.message) for w in caught if "turns" in str(w.message))
    distance = float(message.rsplit("up to ", 1)[1].split()[0])
    grid = mgu.voronoi_grid(mesh)
    pairs = mgu.barrier_pairs(grid, SLANTED_FAULT).cells
    # the valley's end, from the face grid
    end = np.array(FAULT[0], dtype=float)
    with styles.USGSMap():
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0), layout="constrained")
        for ax, letter in zip(axes, "AB", strict=True):
            if letter == "A":
                draw_face_grid(ax, centers=True)
                ax.set_xlim(end[0] - 250.0, end[0] + 250.0)
                ax.set_ylim(-20.0, 330.0)
                heading = "Valley fault on the south boundary"
            else:
                ax.add_collection(
                    PolyCollection(
                        [grid.vertices[cell] for cell in grid.cells],
                        facecolors=REGION_COLORS[AQUIFER],
                        edgecolors="0.35",
                        linewidths=0.3,
                    )
                )
                for first, second in pairs:
                    shared = sorted(set(grid.cells[first]) & set(grid.cells[second]))
                    ax.plot(
                        *grid.vertices[shared].T, color=FAULT_COLOR, lw=1.6, ls="--"
                    )
                ax.plot(*grid.centers.T, marker=".", color="0.2", ms=1.2, ls="none")
                ax.plot(*SLANTED_FAULT.T, color="0.2", lw=0.8, ls="--")
                ax.set_aspect("equal")
                ax.set_xlim(25.0, 75.0)
                ax.set_ylim(-3.0, 35.0)
                heading = "Fault meeting a boundary at a slant"
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
            styles.ylabel(ax=ax, label="y, in meters")
        handles = [
            plt.Line2D(
                [], [], color=FAULT_COLOR, lw=1.6, ls="--", label="Fault (HFB faces)"
            ),
            plt.Line2D([], [], color="0.2", lw=0.8, ls="--", label="Given fault"),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
        ]
        explanation(fig, handles)
        plain_axes(fig, frame=False)
        save(fig, "boundary_end.pdf")
        plt.close(fig)
    return {
        "slantedspacing": f"{SLANTED_SPACING:g}",
        "slanteddistance": up(distance, 1),
    }


# the small mesh of the boundary nodes figure: a rectangle, in meters, with a point
# every NODES_SPACING m on its sides and points inside, two of them near the
# south side, so the triangles there are obtuse opposite it
NODES_RECTANGLE = [(0.0, 0.0), (60.0, 0.0), (60.0, 40.0), (0.0, 40.0)]
NODES_SPACING = 30.0
NODES_POINTS = [(15.0, 11.0), (44.0, 9.0), (30.0, 18.0), (15.0, 24.0), (45.0, 24.0)]
NODES_OUTSIDE_COLOR = "#e31a1c"
NODES_MOVED_COLOR = "#a6cee3"
CONNECTION_COLOR = "#1f78b4"


def circumcenters(mesh):
    """The center of the circle through each triangle's corners."""
    a, b, c = (mesh.vertices[mesh.triangles[:, k]] for k in range(3))
    d = 2.0 * (
        a[:, 0] * (b[:, 1] - c[:, 1])
        + b[:, 0] * (c[:, 1] - a[:, 1])
        + c[:, 0] * (a[:, 1] - b[:, 1])
    )
    aa, bb, cc = ((p * p).sum(axis=1) for p in (a, b, c))
    x = (
        aa * (b[:, 1] - c[:, 1]) + bb * (c[:, 1] - a[:, 1]) + cc * (a[:, 1] - b[:, 1])
    ) / d
    y = (
        aa * (c[:, 0] - b[:, 0]) + bb * (a[:, 0] - c[:, 0]) + cc * (b[:, 0] - a[:, 0])
    ) / d
    return np.column_stack([x, y])


def boundary_nodes_figure():
    """A small mesh with obtuse triangles on its south side: its Voronoi
    faces, some meeting beyond the boundary, and the grid after the vertices
    opposite those edges are moved onto them, with the lines joining the
    cells' centers; returns the values the text quotes."""
    geometry = mgu.Geometry()
    geometry.add_polygon(NODES_RECTANGLE, spacing=NODES_SPACING)
    geometry.add_points(NODES_POINTS)
    # the points are ordinary vertices here, free to move, not wells
    mesh = dataclasses.replace(
        mgu.generate(geometry, boundary_points=False),
        fixed_vertices=np.zeros(0, dtype=np.int32),
    )
    moved = mgu.move_to_boundary(mesh)
    grid = mgu.voronoi_grid(moved)
    connections = mgu.cell_connections(grid)
    quality = mgu.grid_quality(grid)
    shifted = np.flatnonzero(np.abs(moved.vertices - mesh.vertices).sum(axis=1) > 0.0)
    centers = circumcenters(mesh)
    # each mesh edge's triangles, for the faces between their circumcenters
    sides = {}
    for triangle, corners in enumerate(mesh.triangles):
        for k in range(3):
            edge = tuple(sorted((corners[(k + 1) % 3], corners[(k + 2) % 3])))
            sides.setdefault(edge, []).append(triangle)
    outside = centers[:, 1] < 0.0
    moved_cells = [list(grid.sources).index(vertex) for vertex in shifted]
    with styles.USGSMap():
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.2), layout="constrained")
        for ax, letter in zip(axes, "AB", strict=True):
            shown = mesh if letter == "A" else moved
            # in B the connections run along the mesh's edges
            if letter == "A":
                ax.triplot(*shown.vertices.T, shown.triangles, color="0.75", lw=0.5)
                for edge, triangles in sides.items():
                    start = centers[triangles[0]]
                    end = (
                        centers[triangles[1]]
                        if len(triangles) == 2
                        else mesh.vertices[list(edge)].mean(axis=0)
                    )
                    beyond = outside[triangles].any()
                    ax.plot(
                        *np.array([start, end]).T,
                        color=NODES_OUTSIDE_COLOR if beyond else "0.2",
                        lw=0.9,
                        ls="--" if beyond else "-",
                    )
                ax.plot(
                    *centers[outside].T,
                    marker="x",
                    color=NODES_OUTSIDE_COLOR,
                    ms=4,
                    ls="none",
                )
                heading = "Obtuse triangles on the boundary"
            else:
                ax.add_collection(
                    PolyCollection(
                        [grid.vertices[grid.cells[cell]] for cell in moved_cells],
                        facecolors=NODES_MOVED_COLOR,
                        edgecolors="none",
                    )
                )
                ax.add_collection(
                    PolyCollection(
                        [grid.vertices[cell] for cell in grid.cells],
                        facecolors="none",
                        edgecolors="0.2",
                        linewidths=0.9,
                    )
                )
                # each connection once, from the lower-numbered cell
                for cell in range(len(grid.cells)):
                    start, end = (
                        connections.offsets[cell],
                        connections.offsets[cell + 1],
                    )
                    for other in connections.cells[start:end]:
                        if other > cell:
                            ax.plot(
                                *grid.centers[[cell, other]].T,
                                color=CONNECTION_COLOR,
                                lw=0.8,
                                ls=":",
                            )
                for vertex in shifted:
                    ax.annotate(
                        "",
                        xy=moved.vertices[vertex],
                        xytext=mesh.vertices[vertex],
                        arrowprops={"arrowstyle": "->", "color": "0.2", "lw": 0.8},
                    )
                ax.plot(
                    *mesh.vertices[shifted].T,
                    marker="o",
                    mfc="white",
                    mec="0.3",
                    ms=4,
                    ls="none",
                )
                heading = "Nodes moved to the boundary"
            ax.plot(
                *np.array(NODES_RECTANGLE + NODES_RECTANGLE[:1]).T,
                color="black",
                lw=1.0,
            )
            ax.plot(*shown.vertices.T, marker=".", color="black", ms=4, ls="none")
            ax.set_aspect("equal")
            ax.set_xlim(-3.0, 63.0)
            ax.set_ylim(-12.0, 43.0)
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
            if letter == "A":
                styles.ylabel(ax=ax, label="y, in meters")
            else:
                ax.tick_params(labelleft=False)
        handles = [
            plt.Line2D([], [], color="0.75", lw=0.5, label="Mesh triangle"),
            plt.Line2D(
                [],
                [],
                color="black",
                marker=".",
                ms=4,
                ls="none",
                label="Cell center (model node)",
            ),
            plt.Line2D([], [], color="0.2", lw=0.9, label="Cell face"),
            plt.Line2D(
                [],
                [],
                color=NODES_OUTSIDE_COLOR,
                lw=0.9,
                ls="--",
                marker="x",
                ms=4,
                label="Face to a corner outside",
            ),
            plt.Line2D(
                [], [], color=CONNECTION_COLOR, lw=0.7, ls=":", label="Connection"
            ),
            plt.Line2D(
                [],
                [],
                color="0.3",
                marker="o",
                mfc="white",
                ms=4,
                ls="none",
                label="Node before moving",
            ),
            Patch(facecolor=NODES_MOVED_COLOR, label="Cell of a moved node"),
        ]
        explanation(fig, handles, columns=3)
        plain_axes(fig, frame=False)
        save(fig, "boundary_nodes.pdf")
        plt.close(fig)
    return {
        "nodesspacing": f"{NODES_SPACING:g}",
        "nodesmoved": f"{len(shifted)}",
        "nodesdistances": " and ".join(
            f"{distance:g}"
            for distance in np.hypot(
                *(moved.vertices[shifted] - mesh.vertices[shifted]).T
            )
        ),
        "nodesnonorthogonal": f"{quality.nonorthogonal_angles.max():.0e}",
    }


# the face lines of the junction figure: three zone boundaries meeting at
# the middle of a square, and four lines, two of them 60 degrees apart, each
# angle in degrees from the x axis, with their spacing in meters
JUNCTION_ANGLES = {"A": (90.0, 210.0, 330.0), "B": (0.0, 60.0, 180.0, 270.0)}
JUNCTION_SPACING = 5.0
JUNCTION_COLORS = ["#e8e3d3", "#a6cee3", "#fdbf6f", "#b2df8a"]


def junction_figure():
    """Face lines that meet at a junction, with the cells shaded by the zone
    between the lines that their centers are in."""
    middle = np.array([50.0, 50.0])
    with styles.USGSMap():
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.4), layout="constrained")
        for ax, (letter, angles) in zip(axes, JUNCTION_ANGLES.items(), strict=True):
            geometry = mgu.Geometry()
            geometry.add_polygon([(0, 0), (100, 0), (100, 100), (0, 100)], spacing=10.0)
            lines = []
            for angle in np.radians(angles):
                direction = np.array([np.cos(angle), np.sin(angle)])
                line = np.array([middle, middle + 40.0 * direction])
                geometry.add_face_line(line, JUNCTION_SPACING)
                lines.append(line)
            mesh = mgu.generate(geometry, maximum_area=6.0, conforming_delaunay=True)
            grid = mgu.voronoi_grid(mesh)
            # the zone of each cell, by the lines its center lies between
            bearing = np.degrees(np.arctan2(*(grid.centers - middle).T[::-1])) % 360.0
            zone = np.searchsorted(np.sort(np.array(angles) % 360.0), bearing) % len(
                angles
            )
            ax.add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors=[JUNCTION_COLORS[z] for z in zone],
                    edgecolors="0.35",
                    linewidths=0.3,
                )
            )
            for line in lines:
                ax.plot(*line.T, color=FAULT_COLOR, lw=1.4, ls="--")
            ax.plot(*grid.centers.T, marker=".", color="0.2", ms=1.2, ls="none")
            ax.set_aspect("equal")
            ax.set_xlim(25.0, 75.0)
            ax.set_ylim(25.0, 75.0)
            heading = (
                "Three zones" if letter == "A" else "Four lines, two 60 degrees apart"
            )
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
            styles.ylabel(ax=ax, label="y, in meters")
        handles = [
            plt.Line2D([], [], color=FAULT_COLOR, lw=1.4, ls="--", label="Face line"),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
        ]
        explanation(fig, handles)
        plain_axes(fig)
        save(fig, "junction.pdf")
        plt.close(fig)
    return {"junctionspacing": f"{JUNCTION_SPACING:g}"}


# the colors of the south and north basins
BASIN_COLORS = ("#e8e3d3", "#c6dbef")
SEAM_COLOR = "#6a3d9a"


def draw_join(meshes, grid, divide, name):
    """Two basins meshed separately, with the points exchanged on their divide,
    and the Voronoi grid of the joined mesh, with the north basin's fault."""
    added = divide[~np.isin(divide[:, 0], basins.x)]
    with styles.USGSMap():
        fig, axes = plt.subplots(2, 1, figsize=(7.0, 8.2), layout="constrained")
        ax = axes[0]
        for mesh, color in zip(meshes, BASIN_COLORS, strict=True):
            ax.add_collection(
                PolyCollection(
                    mesh.vertices[mesh.triangles],
                    facecolors=color,
                    edgecolors="0.35",
                    linewidths=0.3,
                )
            )
        ax.plot(*added.T, marker="o", color="black", ms=2.5, ls="none")
        styles.heading(ax=ax, letter="A", heading="Basins meshed separately")
        ax = axes[1]
        ax.add_collection(
            PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                facecolors="none",
                edgecolors="0.35",
                linewidths=0.3,
            )
        )
        styles.heading(ax=ax, letter="B", heading="Voronoi grid of the joined mesh")
        for ax in axes:
            ax.plot(*divide.T, color=SEAM_COLOR, lw=1.2, ls="--")
            ax.plot(*np.array(basins.FAULT).T, color=FAULT_COLOR, lw=1.6, ls="--")
            ax.set_aspect("equal")
            ax.set_xlim(0.0, basins.LENGTH)
            ax.set_ylim(0.0, basins.WIDTH)
            ax.xaxis.set_major_formatter(THOUSANDS)
            styles.xlabel(ax=ax, label="x, in meters")
            styles.ylabel(ax=ax, label="y, in meters")
        handles = [
            Patch(facecolor=BASIN_COLORS[0], edgecolor="0.35", label="South basin"),
            Patch(facecolor=BASIN_COLORS[1], edgecolor="0.35", label="North basin"),
            plt.Line2D([], [], color=SEAM_COLOR, lw=1.2, ls="--", label="Basin divide"),
            plt.Line2D(
                [],
                [],
                color="black",
                marker="o",
                ms=3,
                ls="none",
                label="Point added on the divide",
            ),
        ]
        handles.append(
            plt.Line2D(
                [], [], color=FAULT_COLOR, lw=1.6, ls="--", label="Fault (HFB faces)"
            )
        )
        explanation(fig, handles, columns=2)
        plain_axes(fig)
        save(fig, name)
        plt.close(fig)
    return len(added)


def join_figure():
    """Two basins meshed separately and joined."""
    added = draw_join(basins.meshes, basins.grid, basins.settled, "join.pdf")
    return {
        "joinspacing": f"{basins.SPACING:g}",
        "joingiven": len(basins.x),
        "joinadded": added,
        "joinrounds": basins.rounds,
        "joinsouth": f"{len(basins.meshes[0].vertices):,}",
        "joinnorth": f"{len(basins.meshes[1].vertices):,}",
        "joinvertices": f"{len(basins.joined.vertices):,}",
        "joincells": f"{len(basins.grid.cells):,}",
        "joinfaultspacing": f"{basins.FAULT_SPACING:g}",
    }


# the gallery's figures, each a file of panels: the grid and its heading
GALLERY_FIGURES = {
    "gallery.pdf": {
        "A": ("triangle_cells", "Grid of triangles"),
        "B": ("voronoi_grid", "Voronoi grid"),
        "C": ("smoothed_grid", "Smoothed Voronoi grid"),
        "D": ("ring_grid", "Refined around the well"),
        "E": ("hybrid", "Hybrid grid"),
        "F": ("face_grid", "Fault and divides on faces"),
    },
    "gallery_more.pdf": {
        "A": ("joined_grid", "Basins joined"),
        "B": ("face_joined_grid", "Basins joined, on faces"),
        "C": ("split_cells", "Split around the well"),
        "D": ("field_grid", "Refined by drawdown"),
        "E": ("boundary_grid", "Nodes moved to the boundary"),
    },
    "gallery_rows.pdf": {
        "A": ("graded_grid", "Graded rows and columns"),
        "B": ("quadtree_grid", "Quadtree"),
        "C": ("turned_grid", "Aligned with flow, uniform"),
        "D": ("turned_graded_grid", "Aligned with flow, graded"),
        "E": ("merged_grid", "Merged, triangles"),
        "F": ("merged_voronoi_grid", "Merged, Voronoi cells"),
    },
}
# the panels whose fault is on cell faces
GALLERY_FACES = ("face_grid", "face_joined_grid")
# the basins, shaded under the cells, and their colors
GALLERY_BASINS = {
    "Northwest basin": [
        gallery.WEST,
        gallery.JUNCTION,
        gallery.NORTH,
        (0.0, gallery.SIDE),
    ],
    "Southwest basin": [(0.0, 0.0), gallery.SOUTH, gallery.JUNCTION, gallery.WEST],
    "East basin": [
        gallery.SOUTH,
        (gallery.SIDE, 0.0),
        (gallery.SIDE, gallery.SIDE),
        gallery.NORTH,
        gallery.JUNCTION,
    ],
}
GALLERY_BASIN_COLORS = ("#1b9e77", "#d95f02", "#7570b3")
GALLERY_BASIN_ALPHA = 0.15


def gallery_figure():
    """One example's grid for each option, in square panels of the same
    extent, in several figures."""
    for name, panels in GALLERY_FIGURES.items():
        gallery_page(name, panels)
    return {
        "galleryside": f"{gallery.SIDE:,.0f}",
        "galleryspacing": f"{gallery.SPACING:g}",
        "galleryfeaturespacing": f"{gallery.FEATURE_SPACING:g}",
        "galleryfacecells": f"{len(gallery.face_joined_grid.cells):,}",
        "turnedangle": f"{-gallery.TURNED_ANGLE:g}",
        "turnedspacing": f"{gallery.STRUCTURED_SPACING:g}",
        "turnedcells": f"{len(gallery.turned_grid.cells):,}",
        "turnedrows": f"{gallery.turned_rows}",
        "turnedcolumns": f"{gallery.turned_columns}",
        "turnedgradedcolumns": f"{len(gallery.turned_widths)}",
        "turnedgradedrows": f"{len(gallery.turned_heights)}",
        "turnedgradedcells": f"{len(gallery.turned_graded_grid.cells):,}",
        "turnedsmallest": f"{gallery.GRADED_SMALLEST:g}",
        "turnedlargest": f"{gallery.QUADTREE_SIDE:g}",
        "turnedstreamspan": f"{np.ptp(np.ravel(gallery.frame_spans[0])):.0f}",
        "gallerystreamspan": f"{np.ptp(np.ravel(gallery.stream_spans(0))):.0f}",
        "gallerygradedcells": f"{len(gallery.graded_grid.cells):,}",
        "turnedxorigin": f"{gallery.turned_origin[0]:.1f}",
        "turnedyorigin": f"{gallery.turned_origin[1]:.1f}",
        "splitinner": f"{gallery.SPLIT_INNER:g}",
        "splitouter": f"{gallery.SPLIT_OUTER:g}",
    }


def gallery_page(name, panels):
    """A figure of panels three across, with the explanation below."""
    letters = list(panels)
    rows = [
        letters[k : k + 3] + ["."] * (3 - len(letters[k : k + 3]))
        for k in range(0, len(letters), 3)
    ]
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [*rows, ["key", "key", "key"]],
            height_ratios=[1] * len(rows) + [0.35],
            figsize=(6.7, 2.2 * len(rows) + 0.8),
            layout="constrained",
        )
        for letter, (grid_name, heading) in panels.items():
            ax = axd[letter]
            grid = getattr(gallery, grid_name)
            ax.add_collection(
                PolyCollection(
                    list(GALLERY_BASINS.values()),
                    facecolors=GALLERY_BASIN_COLORS,
                    edgecolors="none",
                    alpha=GALLERY_BASIN_ALPHA,
                )
            )
            ax.add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors="none",
                    edgecolors="0.35",
                    linewidths=0.2,
                )
            )
            for divide in gallery.DIVIDES:
                ax.plot(*np.array(divide).T, color=SEAM_COLOR, lw=1.2, ls="--")
            fault = np.array(gallery.FAULT).T
            if grid_name in GALLERY_FACES:
                ax.plot(*fault, color=FAULT_COLOR, lw=1.6, ls="--")
            else:
                ax.plot(*fault, color=FAULT_COLOR, lw=1.2)
            ax.plot(*np.array(gallery.STREAM).T, color="#1f78b4", lw=1.0)
            ax.plot(*gallery.WELL, marker="o", color="black", ms=2.5, ls="none")
            ax.set_aspect("equal")
            ax.set_xlim(0.0, gallery.SIDE)
            ax.set_ylim(0.0, gallery.SIDE)
            ax.set_xticks([0.0, 0.5 * gallery.SIDE, gallery.SIDE])
            ax.set_yticks([0.0, 0.5 * gallery.SIDE, gallery.SIDE])
            # labels on the outer panels only: the first column, and the
            # lowest panel of each column
            index = letters.index(letter)
            if index % 3 == 0:
                styles.ylabel(ax=ax, label="y, in meters")
            else:
                ax.tick_params(labelleft=False)
            if index + 3 >= len(letters):
                styles.xlabel(ax=ax, label="x, in meters")
            else:
                ax.tick_params(labelbottom=False)
            styles.heading(ax=ax, letter=letter, heading=heading)
        handles = [
            Patch(
                facecolor=color,
                alpha=GALLERY_BASIN_ALPHA,
                edgecolor="none",
                label=basin,
            )
            for basin, color in zip(GALLERY_BASINS, GALLERY_BASIN_COLORS, strict=True)
        ]
        handles += [
            plt.Line2D([], [], color=SEAM_COLOR, lw=1.2, ls="--", label="Basin divide"),
            plt.Line2D([], [], color="#1f78b4", label="Stream"),
            plt.Line2D([], [], color=FAULT_COLOR, lw=1.2, label="Fault"),
            plt.Line2D(
                [], [], color=FAULT_COLOR, lw=1.6, ls="--", label="Fault (HFB faces)"
            ),
            well_handle(),
        ]
        axd["key"].set_axis_off()
        legend = axd["key"].legend(
            handles=handles,
            labels=[h.get_label() for h in handles],
            loc="center",
            ncols=3,
            title="EXPLANATION",
            frameon=False,
        )
        legend.get_title().set_fontweight("bold")
        plain_axes(fig)
        save(fig, name)
        plt.close(fig)


# the side of the close-ups of the split layers, centered on the well, in
# meters
SPLIT_WINDOW = 240.0


# the side of the close-up of the merged grid, centered on the well, in
# meters, and the colors of its rectangles and triangles
MERGED_WINDOW = 160.0
MERGED_COLORS = ("#c6dbef", "#fdd0a2")


def hole_offset():
    """The mean centroid offset of the Voronoi cells that fill the gallery's
    hole: the distance from each center to its centroid over the square root
    of its area."""
    grid = gallery.patch_cells.select(gallery.in_hole)
    offsets = []
    for center, cell in zip(grid.centers, grid.cells, strict=True):
        x, y = grid.vertices[cell].T
        cross = x * np.roll(y, -1) - np.roll(x, -1) * y
        area = 0.5 * cross.sum()
        cx = ((x + np.roll(x, -1)) * cross).sum() / (6.0 * area)
        cy = ((y + np.roll(y, -1)) * cross).sum() / (6.0 * area)
        offsets.append(np.hypot(cx - center[0], cy - center[1]) / np.sqrt(abs(area)))
    return float(np.mean(offsets))


def merged_figure():
    """The gallery's structured rectangles merged with a finer grid around the
    well, of triangles and of smoothed Voronoi cells, near the well, and the
    ghost nodes each merged grid needs."""
    rectangles = int(np.count_nonzero(~gallery.in_patch))
    grids = {
        "A": (gallery.merged_grid, "Triangles"),
        "B": (gallery.merged_voronoi_grid, "Voronoi cells, smoothed"),
    }
    ghost = {}
    with styles.USGSMap():
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.0), layout="constrained")
        for ax, (letter, (grid, heading)) in zip(axes, grids.items(), strict=True):
            finer = grid.sources >= rectangles
            ghost[letter] = len(mgu.grid_layers(grid, 1.0, [0.0]).ghost_nodes().weights)
            ax.add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors=[MERGED_COLORS[int(f)] for f in finer],
                    edgecolors="0.35",
                    linewidths=0.4,
                )
            )
            corners = np.unique(np.concatenate(grid.cells[:rectangles]))
            ax.plot(
                *grid.vertices[corners].T, marker=".", color="0.2", ms=1.5, ls="none"
            )
            ax.plot(*gallery.WELL, marker="o", color="black", ms=3.0, ls="none")
            zoom(ax, (*gallery.WELL, MERGED_WINDOW))
            ax.set_aspect("equal")
            styles.heading(ax=ax, letter=letter, heading=heading)
        handles = [
            Patch(facecolor=MERGED_COLORS[0], edgecolor="0.35", label="Rectangle"),
            Patch(facecolor=MERGED_COLORS[1], edgecolor="0.35", label="Finer cell"),
            plt.Line2D(
                [],
                [],
                color="0.2",
                marker=".",
                ms=3,
                ls="none",
                label="Rectangle corner",
            ),
            well_handle(),
        ]
        explanation(fig, handles)
        plain_axes(fig)
        save(fig, "merged_grid.pdf")
        plt.close(fig)
    grid = gallery.merged_grid
    is_triangle = grid.sources >= rectangles
    return {
        "mergedrectangles": f"{rectangles:,}",
        "mergedtriangles": f"{int(is_triangle.sum()):,}",
        "mergedspacing": f"{gallery.STRUCTURED_SPACING:g}",
        "mergedpatchspacing": f"{gallery.PATCH_SPACING:g}",
        "mergedlargest": max(len(cell) for cell in grid.cells),
        "mergedghostnodes": f"{ghost['A']:,}",
        "mergedvoronoicells": f"{int(gallery.in_hole.sum()):,}",
        "mergedvoronoighostnodes": f"{ghost['B']:,}",
        "mergedvoronoioffset": f"{hole_offset():.3f}",
        "mergedwindow": f"{0.5 * MERGED_WINDOW:g}",
    }


def polygon_area(points):
    """The area of a polygon, in square meters."""
    x, y = np.asarray(points, dtype=float).T
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def polygon_areas(grid):
    """The area of each cell, in square meters."""
    return np.array([polygon_area(grid.vertices[cell]) for cell in grid.cells])


def squares_figure():
    """The valley as squares centered inside its boundary, and as squares
    cut to it."""
    square = valley.SQUARE_SIDE**2
    boundary = np.array(valley.BOUNDARY, dtype=float)
    valley_area = polygon_area(boundary)
    cut_areas = polygon_areas(valley.cut_squares)
    # the area of each square inside the valley, from every square cut to it
    whole_cut = mgu.structured_grid(
        [valley.SQUARE_SIDE] * valley.square_columns,
        [valley.SQUARE_SIDE] * valley.square_rows,
        domain=valley.BOUNDARY,
        clip=0.0,
    )
    inside = np.zeros(valley.square_columns * valley.square_rows)
    inside[whole_cut.sources] = polygon_areas(whole_cut)
    # the area of the cells outside the valley and of the valley outside the
    # cells
    kept = np.isin(np.arange(len(inside)), valley.kept_squares.sources)
    kept_misplaced = (square - inside[kept]).sum() + inside[~kept].sum()
    cut_kept = np.isin(np.arange(len(inside)), valley.cut_squares.sources)
    cut_misplaced = inside[~cut_kept].sum()
    is_cut = cut_areas < square * (1.0 - 1e-9)
    ghost_nodes = mgu.grid_layers(valley.cut_squares, 1.0, [0.0]).ghost_nodes()
    with styles.USGSMap():
        fig, axes = plt.subplots(1, 2, figsize=(6.5, 5.6), layout="constrained")
        whole = np.zeros(len(valley.kept_squares.cells), dtype=bool)
        for ax, grid, cut, letter, heading in (
            (axes[0], valley.kept_squares, whole, "A", "Centered inside"),
            (axes[1], valley.cut_squares, is_cut, "B", "Cut to the boundary"),
        ):
            ax.add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors=[MERGED_COLORS[int(c)] for c in cut],
                    edgecolors="0.35",
                    linewidths=0.3,
                )
            )
            ax.plot(*np.vstack([boundary, boundary[:1]]).T, color="black", lw=1.0)
            ax.set_xlim(-200.0, 4800.0)
            ax.set_ylim(-200.0, 8200.0)
            ax.set_aspect("equal")
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
        styles.ylabel(ax=axes[0], label="y, in meters")
        handles = [
            Patch(facecolor=MERGED_COLORS[0], edgecolor="0.35", label="Whole square"),
            Patch(
                facecolor=MERGED_COLORS[1],
                edgecolor="0.35",
                label="Square cut to the boundary",
            ),
            plt.Line2D([], [], color="black", lw=1.0, label="Valley boundary"),
        ]
        explanation(fig, handles, columns=3)
        plain_axes(fig)
        save(fig, "squares.pdf")
        plt.close(fig)
    return {
        "squareside": f"{valley.SQUARE_SIDE:g}",
        "squarecolumns": valley.square_columns,
        "squarerows": valley.square_rows,
        "squarekept": f"{len(valley.kept_squares.cells):,}",
        "squarecells": f"{len(valley.cut_squares.cells):,}",
        "squarecut": f"{int(is_cut.sum()):,}",
        "squarefraction": f"{valley.CUT_FRACTION:g}",
        "squarekeptmisplaced": f"{100.0 * kept_misplaced / valley_area:.1f}",
        "squarecutmisplaced": f"{100.0 * cut_misplaced / valley_area:.2f}",
        "squareghostnodes": f"{len(ghost_nodes.weights):,}",
    }


def graded_figure():
    """The valley as rows and columns graded from the wells and the streams,
    with the cells outside it inactive."""
    grid = valley.graded_rows
    active = np.zeros(len(grid.cells), dtype=bool)
    active[valley.graded_active] = True
    boundary = np.array(valley.BOUNDARY, dtype=float)
    with styles.USGSMap():
        fig, ax = plt.subplots(figsize=(4.6, 6.4), layout="constrained")
        ax.add_collection(
            PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                facecolors=[MERGED_COLORS[0] if a else "white" for a in active],
                edgecolors="0.55",
                linewidths=0.1,
            )
        )
        ax.plot(*np.vstack([boundary, boundary[:1]]).T, color="black", lw=1.0)
        for stream in valley.STREAMS:
            ax.plot(*np.array(stream).T, color="tab:blue", lw=1.2)
        ax.plot(*np.array(valley.WELLS).T, marker="o", color="black", ms=3, ls="none")
        xs = grid.vertices[:, 0]
        ys = grid.vertices[:, 1]
        ax.set_xlim(xs.min(), xs.max())
        ax.set_ylim(ys.min(), ys.max())
        ax.set_aspect("equal")
        styles.xlabel(ax=ax, label="x, in meters")
        styles.ylabel(ax=ax, label="y, in meters")
        handles = [
            Patch(facecolor=MERGED_COLORS[0], edgecolor="0.35", label="Active cell"),
            Patch(
                facecolor="white", edgecolor="0.35", label="Inactive cell (IDOMAIN 0)"
            ),
            plt.Line2D([], [], color="tab:blue", lw=1.2, label="Stream"),
            well_handle(),
        ]
        explanation(fig, handles, columns=2)
        plain_axes(fig)
        save(fig, "graded.pdf")
        plt.close(fig)
    # the cells of squares of the smallest width over the same valley
    side = valley.GRADED_SMALLEST
    columns = round((boundary[:, 0].max() - boundary[:, 0].min()) / side)
    rows = round((boundary[:, 1].max() - boundary[:, 1].min()) / side)
    uniform = mgu.structured_grid(
        [side] * columns, [side] * rows, *boundary.min(axis=0), domain=valley.BOUNDARY
    )
    return {
        "gradedsmallest": f"{valley.GRADED_SMALLEST:g}",
        "gradedlargest": f"{valley.GRADED_LARGEST:g}",
        "gradedgrowth": f"{valley.GRADED_GROWTH:g}",
        "gradedcolumns": len(valley.graded_delr),
        "gradedrows": len(valley.graded_delc),
        "gradedactive": f"{len(valley.graded_active):,}",
        "gradeduniform": f"{len(uniform.cells):,}",
    }


def quadtree_figure():
    """The valley's squares as a quadtree split at the wells and along the
    streams, each cell shaded by its level."""
    grid = valley.quadtree
    side = valley.SQUARE_SIDE
    levels = grid.attributes[:, 0].astype(int)
    shades = ["#f7fbff", "#c6dbef", "#6baed6", "#2171b5"]
    boundary = np.array(valley.BOUNDARY, dtype=float)
    ghost_nodes = mgu.grid_layers(grid, 1.0, [0.0]).ghost_nodes()
    with styles.USGSMap():
        fig, ax = plt.subplots(figsize=(4.6, 6.4), layout="constrained")
        ax.add_collection(
            PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                facecolors=[shades[level] for level in levels],
                edgecolors="0.45",
                linewidths=0.15,
            )
        )
        ax.plot(*np.vstack([boundary, boundary[:1]]).T, color="black", lw=1.0)
        for stream in valley.STREAMS:
            ax.plot(*np.array(stream).T, color="tab:red", lw=1.0)
        ax.plot(*np.array(valley.WELLS).T, marker="o", color="black", ms=3, ls="none")
        ax.set_xlim(boundary[:, 0].min(), boundary[:, 0].max())
        ax.set_ylim(boundary[:, 1].min(), boundary[:, 1].max())
        ax.set_aspect("equal")
        styles.xlabel(ax=ax, label="x, in meters")
        styles.ylabel(ax=ax, label="y, in meters")
        handles = [
            Patch(
                facecolor=shades[level],
                edgecolor="0.45",
                label=f"{valley.SQUARE_SIDE / 2**level:g}-m cell",
            )
            for level in range(levels.max() + 1)
        ]
        handles += [
            plt.Line2D([], [], color="tab:red", lw=1.0, label="Stream"),
            well_handle(),
        ]
        explanation(fig, handles, columns=3)
        plain_axes(fig)
        save(fig, "quadtree.pdf")
        plt.close(fig)
    return {
        "quadtreecells": f"{len(grid.cells):,}",
        "quadtreewelllevel": valley.QUADTREE_WELL_LEVEL,
        "quadtreestreamlevel": valley.QUADTREE_STREAM_LEVEL,
        "quadtreewellside": f"{side / 2**valley.QUADTREE_WELL_LEVEL:g}",
        "quadtreestreamside": f"{side / 2**valley.QUADTREE_STREAM_LEVEL:g}",
        "quadtreeghostnodes": f"{len(ghost_nodes.weights):,}",
    }


def split_layers_figure():
    """Three layers of the gallery's square with their own grids near the
    well, triangles split over triangles and Voronoi over Voronoi, with the
    centers each vertical ghost node is placed over or under."""
    rows = (
        (gallery.split_layers, gallery.split_ghost_nodes, "ABC", "Triangles"),
        (gallery.voronoi_layers, gallery.voronoi_ghost_nodes, "DEF", "Voronoi"),
        (gallery.quadtree_layers, gallery.quadtree_ghost_nodes, "GHI", "Quadtree"),
    )
    headings = ("upper layer", "middle layer", "lower layer")
    values = {}
    with styles.USGSMap():
        fig, axs = plt.subplots(3, 3, figsize=(6.7, 7.6), layout="constrained")
        for row, (layers, ghost_nodes, letters, kind) in enumerate(rows):
            vertical = ghost_nodes.layers[:, 0] != ghost_nodes.layers[:, 1]
            for layer, grid in enumerate(layers.grids):
                ax = axs[row, layer]
                ax.add_collection(
                    PolyCollection(
                        [grid.vertices[cell] for cell in grid.cells],
                        facecolors="none",
                        edgecolors="0.35",
                        linewidths=0.3,
                    )
                )
                # the centers a ghost node in the layer above or below is
                # placed over or under
                placed = ghost_nodes.cells[
                    vertical & (ghost_nodes.layers[:, 1] == layer), 1
                ]
                ax.plot(
                    *grid.centers[placed].T,
                    marker=".",
                    color="#e31a1c",
                    ms=2.0,
                    ls="none",
                )
                ax.plot(*gallery.WELL, marker="o", color="black", ms=3.0, ls="none")
                zoom(ax, (*gallery.WELL, SPLIT_WINDOW))
                # the window is cut to the square, so no panel shows beyond it
                x_low, y_low = grid.vertices.min(axis=0)
                x_high, y_high = grid.vertices.max(axis=0)
                ax.set_xlim(max(ax.get_xlim()[0], x_low), min(ax.get_xlim()[1], x_high))
                ax.set_ylim(max(ax.get_ylim()[0], y_low), min(ax.get_ylim()[1], y_high))
                ax.set_aspect("equal")
                styles.heading(
                    ax=ax, letter=letters[layer], heading=f"{kind}, {headings[layer]}"
                )
                if row == len(rows) - 1:
                    styles.xlabel(ax=ax, label="x, in meters")
                else:
                    ax.tick_params(labelbottom=False)
                if layer:
                    ax.tick_params(labelleft=False)
            styles.ylabel(ax=axs[row, 0], label="y, in meters")
            name = {
                "Triangles": "triangle",
                "Voronoi": "voronoi",
                "Quadtree": "quadtree",
            }[kind]
            counts = [len(grid.cells) for grid in layers.grids]
            values |= {
                f"{name}uppercells": f"{counts[0]:,}",
                f"{name}middlecells": f"{counts[1]:,}",
                f"{name}lowercells": f"{counts[2]:,}",
                f"{name}nodes": f"{len(layers.disu.cells):,}",
                f"{name}vertical": f"{int(vertical.sum()):,}",
                f"{name}horizontal": f"{int((~vertical).sum()):,}",
                f"{name}leftout": ghost_nodes.left_out,
            }
        handles = [
            plt.Line2D(
                [],
                [],
                color="#e31a1c",
                marker=".",
                ms=4,
                ls="none",
                label="Cell center a vertical ghost node is over or under",
            ),
            well_handle(),
        ]
        explanation(fig, handles)
        plain_axes(fig)
        save(fig, "split_layers.pdf")
        plt.close(fig)
    return values


# a fault digitized with a short jog, in a square, and the spacing of its
# pieces, in meters
JOGGED_FAULT = np.array(
    [(10, 45), (30, 40), (33, 46), (37, 44), (55, 55), (57, 60), (62, 59), (90, 62)],
    dtype=float,
)
JOGGED_SPACING = 5.0


def simplify_figure():
    """A fault with segments too short for its corners, and the Voronoi grid
    whose faces follow it once simplified; returns the values the text
    quotes."""
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (100, 0), (100, 100), (0, 100)])
    geometry.add_face_line(JOGGED_FAULT, JOGGED_SPACING)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", mgu.MguWarning)
        mesh = mgu.generate(geometry, maximum_area=20.0, conforming_delaunay=True)
    message = next(str(w.message) for w in caught if "simplified" in str(w.message))
    distance = float(message.rsplit("up to ", 1)[1].split()[0])
    grid = mgu.voronoi_grid(mesh)
    # the points kept are corners of the cells, on the faces
    kept = np.array(
        [np.hypot(*(grid.vertices - point).T).min() < 1e-6 for point in JOGGED_FAULT]
    )
    simplified = JOGGED_FAULT[kept]
    window = (5.0, 95.0, 25.0, 75.0)
    with styles.USGSMap():
        fig, axes = plt.subplots(
            1, 2, figsize=(7.0, 2.6), layout="constrained", sharey=True
        )
        for ax, letter, heading in zip(
            axes, "AB", ("Given and simplified fault", "Faces of the grid"), strict=True
        ):
            if letter == "B":
                ax.add_collection(
                    PolyCollection(
                        [grid.vertices[cell] for cell in grid.cells],
                        facecolors=REGION_COLORS[AQUIFER],
                        edgecolors="0.35",
                        linewidths=0.3,
                    )
                )
                ax.plot(*grid.centers.T, marker=".", color="0.2", ms=1.2, ls="none")
            ax.plot(*JOGGED_FAULT.T, color="0.2", lw=0.8, ls="--", marker="o", ms=2.5)
            ax.plot(*simplified.T, color=FAULT_COLOR, lw=1.6, ls="--")
            ax.set_aspect("equal")
            ax.set_xlim(window[0], window[1])
            ax.set_ylim(window[2], window[3])
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
        styles.ylabel(ax=axes[0], label="y, in meters")
        handles = [
            plt.Line2D(
                [],
                [],
                color="0.2",
                lw=0.8,
                ls="--",
                marker="o",
                ms=2.5,
                label="Given fault and its points",
            ),
            plt.Line2D(
                [], [], color=FAULT_COLOR, lw=1.6, ls="--", label="Simplified fault"
            ),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
        ]
        explanation(fig, handles)
        plain_axes(fig)
        save(fig, "simplified_fault.pdf")
        plt.close(fig)
    return {
        "joggedspacing": f"{JOGGED_SPACING:g}",
        "joggedgiven": len(JOGGED_FAULT),
        "joggedkept": len(simplified),
        "joggeddistance": up(distance, 1),
    }


# the colors of a hybrid grid's Voronoi cells, of the cells between them and
# the triangles, and of the triangles
HYBRID_COLORS = ("#c6dbef", "#fdae6b", "#f0ece0")
HYBRID_NAMES = ("Voronoi cell", "Cell between", "Triangle cell")


def hybrid_kinds(grid, mesh):
    """0 for each Voronoi cell of a hybrid grid, 1 for each cell between the
    Voronoi cells and the triangles, and 2 for each triangle."""
    around = np.zeros(len(mesh.vertices), dtype=bool)
    around[grid.sources[grid.vertex_cells]] = True
    touched = around[mesh.triangles].any(axis=1)
    return np.where(grid.vertex_cells, 0, np.where(touched[grid.sources], 1, 2))


def hybrid_figure(grid, mesh, windows):
    """The hybrid grid of the valley, with close-ups of a well, the
    confluence, and the lake's shore."""
    kinds = hybrid_kinds(grid, mesh)
    colors = [HYBRID_COLORS[kind] for kind in kinds]
    with styles.USGSMap():
        fig, axd = valley_and_windows()
        for letter in "ABCD":
            ax = axd[letter]
            ax.add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors=colors,
                    edgecolors="0.35",
                    linewidths=0.15 if letter == "A" else 0.3,
                )
            )
            draw_streams_and_lake(ax, mesh)
            for x, y in WELLS:
                ax.plot(x, y, marker="o", color="black", ms=2.5, ls="none")
            ax.xaxis.set_major_formatter(THOUSANDS)
            ax.yaxis.set_major_formatter(THOUSANDS)
            ax.set_aspect("equal")
            if letter == "A":
                ax.set_xlim(*X_LIMITS)
                ax.set_ylim(*Y_LIMITS)
            else:
                ax.plot(*grid.centers.T, marker=".", color="0.2", ms=2, ls="none")
                zoom(ax, windows[letter])
        for letter, window in windows.items():
            show_window(axd["A"], window, letter)
        styles.heading(ax=axd["A"], letter="A", heading="Valley")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        styles.xlabel(ax=axd["A"], label="x, in meters")
        for letter, heading in WINDOW_HEADINGS.items():
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
        styles.xlabel(ax=axd["D"], label="x, in meters")
        handles = [
            Patch(facecolor=color, edgecolor="0.35", label=name)
            for color, name in zip(HYBRID_COLORS, HYBRID_NAMES, strict=True)
        ]
        handles += [
            plt.Line2D([], [], color="#1f78b4", label="Stream"),
            plt.Line2D([], [], color="#08306b", lw=0.6, ls="--", label="Lake shore"),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
            well_handle(),
        ]
        explanation(fig, handles, columns=4)
        save(fig, "hybrid_grid.pdf")
        plt.close(fig)
    return kinds


# the largest angle from perpendicular the quality figure shades, in degrees
QUALITY_LIMIT = 40.0


def quality_figure(windows):
    """The cells of each grid at the confluence shaded by the largest angle
    from perpendicular over their faces, and the share of faces within each
    angle."""
    grids = {
        "Voronoi": grid,
        "Hybrid": hybrid,
        "Triangles": mgu.triangle_grid(delaunay_improved, "centroid"),
    }
    colors = {"Voronoi": "#1f78b4", "Hybrid": "#33a02c", "Triangles": "#e31a1c"}
    styles_of = {"Voronoi": "-", "Hybrid": "--", "Triangles": ":"}
    with styles.USGSMap():
        fig = plt.figure(figsize=(7.0, 5.4), layout="constrained")
        axd = fig.subplot_mosaic(
            [["A", "B", "C"], ["D", "D", "D"]], height_ratios=[1, 0.7]
        )
        for letter, (name, each) in zip("ABC", grids.items(), strict=True):
            ax = axd[letter]
            report = quality[name]
            shading = PolyCollection(
                [each.vertices[cell] for cell in each.cells],
                array=report.largest_by_cell(report.nonorthogonal_angles),
                cmap="YlOrBr",
                edgecolors="0.4",
                linewidths=0.2,
            )
            shading.set_clim(0.0, QUALITY_LIMIT)
            ax.add_collection(shading)
            ax.plot(*each.centers.T, marker=".", color="0.2", ms=1.0, ls="none")
            draw_streams_and_lake(ax, delaunay_improved)
            ax.set_aspect("equal")
            zoom(ax, windows["C"])
            ax.xaxis.set_major_formatter(THOUSANDS)
            ax.yaxis.set_major_formatter(THOUSANDS)
            styles.heading(ax=ax, letter=letter, heading=name)
            styles.xlabel(ax=ax, label="x, in meters")
            ax.tick_params(axis="x", labelrotation=30)
            if letter != "A":
                ax.set_yticklabels([])
        styles.ylabel(ax=axd["A"], label="y, in meters")
        bar = fig.colorbar(
            shading, ax=[axd["A"], axd["B"], axd["C"]], location="right", shrink=0.8
        )
        bar.set_label("Largest angle from\nperpendicular, in degrees")
    with styles.USGSPlot():
        ax = axd["D"]
        for name, report in quality.items():
            angles = np.sort(report.nonorthogonal_angles)
            share = 100.0 * np.arange(1, len(angles) + 1) / len(angles)
            ax.plot(angles, share, color=colors[name], ls=styles_of[name], label=name)
        # below 0, so the Voronoi grid's faces, all at 0, show
        ax.set_xlim(-0.5, QUALITY_LIMIT)
        ax.set_ylim(0.0, 100.0)
        styles.heading(ax=ax, letter="D", heading="Faces of the whole valley")
        styles.xlabel(ax=ax, label="Angle from perpendicular, in degrees")
        styles.ylabel(ax=ax, label="Faces within the\nangle, in percent")
        styles.graph_legend(ax=ax, loc="lower right")
    save(fig, "quality.pdf")
    plt.close(fig)


# a window on the boundary at the valley's west corner, (x, y, side) in meters
BOUNDARY_WINDOW = (300.0, 4000.0, 800.0)
# the colors of each stream's cells, in turn, of the cell where the
# tributary joins the river, and of the boundary's cells
STREAM_CELL_COLORS = (("#6baed6", "#2171b5"), ("#74c476", "#238b45"))
CONFLUENCE_CELL_COLOR = "#e31a1c"
BOUNDARY_CELL_COLOR = "#fd8d3c"
WELL_CELL_COLOR = "#807dba"
# the side of the close-up around a well, small enough to show its cell,
# in meters
WELL_CELL_WINDOW = 150.0


def draw_features(ax, grid, mesh):
    """Draw the grid with each stream's cells in alternating shades, in
    order, the confluence's cell in red, the boundary's cells in orange, and
    the wells' cells in purple."""
    colors = ["#f0ece0"] * len(grid.cells)
    for cell in boundary_cells.cells:
        colors[cell] = BOUNDARY_CELL_COLOR
    for cell in well_cells:
        colors[cell] = WELL_CELL_COLOR
    for cells, shades in zip(stream_cells, STREAM_CELL_COLORS, strict=True):
        for reach, cell in enumerate(cells.cells):
            colors[cell] = shades[reach % 2]
    colors[stream_cells[1].cells[-1]] = CONFLUENCE_CELL_COLOR
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors=colors,
            edgecolors="0.35",
            linewidths=0.15,
        )
    )
    for segment, marker in zip(mesh.segments, mesh.segment_markers, strict=True):
        if marker == RIVER_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="black", lw=0.8)
    for x, y in WELLS:
        ax.plot(x, y, marker="o", color="black", ms=2.5, ls="none")
    ax.xaxis.set_major_formatter(THOUSANDS)
    ax.yaxis.set_major_formatter(THOUSANDS)
    ax.set_aspect("equal")
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)


def features_figure(grid, mesh, windows):
    """The streams', the boundary's, and the wells' cells in the Voronoi grid,
    with close-ups of the confluence, the boundary, and a well."""
    with styles.USGSMap():
        fig, axd = valley_and_windows()
        well_x, well_y, _ = windows["B"]
        close_ups = {
            "B": windows["C"],
            "C": BOUNDARY_WINDOW,
            "D": (well_x, well_y, WELL_CELL_WINDOW),
        }
        draw_features(axd["A"], grid, mesh)
        for letter, window in close_ups.items():
            show_window(axd["A"], window, letter)
        styles.heading(ax=axd["A"], letter="A", heading="Valley")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        styles.xlabel(ax=axd["A"], label="x, in meters")
        for letter, heading in (
            ("B", "At the confluence"),
            ("C", "On the boundary"),
            ("D", "Around a well"),
        ):
            draw_features(axd[letter], grid, mesh)
            zoom(axd[letter], close_ups[letter])
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
        styles.xlabel(ax=axd["D"], label="x, in meters")
        # the explanation fills by column: the river and the confluence, the
        # tributary and the boundary, then the wells and the lines
        (river_shades, tributary_shades) = STREAM_CELL_COLORS
        handles = [
            Patch(facecolor=river_shades[0], edgecolor="0.35", label="River cell"),
            Patch(facecolor=river_shades[1], edgecolor="0.35", label="Next river cell"),
            Patch(
                facecolor=CONFLUENCE_CELL_COLOR,
                edgecolor="0.35",
                label="Confluence cell",
            ),
            Patch(
                facecolor=tributary_shades[0], edgecolor="0.35", label="Tributary cell"
            ),
            Patch(
                facecolor=tributary_shades[1],
                edgecolor="0.35",
                label="Next tributary cell",
            ),
            Patch(
                facecolor=BOUNDARY_CELL_COLOR, edgecolor="0.35", label="Boundary cell"
            ),
            Patch(facecolor=WELL_CELL_COLOR, edgecolor="0.35", label="Well cell"),
            plt.Line2D([], [], color="black", lw=0.8, label="Stream"),
            well_handle(),
        ]
        explanation(fig, handles, columns=3)
        save(fig, "features.pdf")
        plt.close(fig)


# the point whose cell the connections figure shows, in meters
CONNECTION_POINT = (3000.0, 3000.0)
FACE_COLOR = "#e6550d"
DISTANCE_COLOR = "#2171b5"
CONNECTED_CELL_COLOR = "#c6dbef"
GHOST_NODE_COLOR = "#6a3d9a"


def draw_connections(ax, grid, connections, cell, window, ghosts=None):
    """Draw the grid in a window around a cell, with each face the cell
    shares, the distance from its center to the face, the face's normal, and
    the line to the other cell's center, and with the ghost nodes of its
    faces if given."""
    colors = ["#f0ece0"] * len(grid.cells)
    colors[cell] = CONNECTED_CELL_COLOR
    ax.add_collection(
        PolyCollection(
            [grid.vertices[corners] for corners in grid.cells],
            facecolors=colors,
            edgecolors="0.35",
            linewidths=0.3,
        )
    )
    corners = grid.cells[cell].tolist()
    center = grid.centers[cell]
    start, end = connections.offsets[cell : cell + 2]
    for k in range(start, end):
        other = connections.cells[k]
        shared = set(grid.cells[other].tolist())
        for a, b in zip(corners, corners[1:] + corners[:1], strict=True):
            if a in shared and b in shared:
                ax.plot(*grid.vertices[[a, b]].T, color=FACE_COLOR, lw=1.6)
        angle = np.radians(connections.angles[k])
        normal = np.array([np.cos(angle), np.sin(angle)])
        foot = center + connections.distances[k] * normal
        ax.plot(*np.array([center, foot]).T, color=DISTANCE_COLOR, lw=1.0)
        ax.annotate(
            "",
            xy=foot + 0.12 * window[2] * normal,
            xytext=foot,
            arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 0.6},
        )
        ax.plot(*np.array([center, grid.centers[other]]).T, color="0.3", lw=0.5, ls=":")
        ax.plot(*grid.centers[other], marker=".", color="0.2", ms=3, ls="none")
    if ghosts is not None:
        draw_ghost_nodes(ax, grid, ghosts, cell)
    ax.plot(*center, marker=".", color="0.2", ms=3, ls="none")
    ax.xaxis.set_major_formatter(THOUSANDS)
    ax.yaxis.set_major_formatter(THOUSANDS)
    ax.set_aspect("equal")
    zoom(ax, window)


def draw_ghost_nodes(ax, grid, ghosts, cell):
    """Draw the ghost node of each face of a cell, in the cell or the one
    beside it, with the line to the other cell's center, perpendicular to the
    face."""
    for cells, weights in zip(ghosts.cells, ghosts.weights, strict=True):
        if cell not in cells[:2]:
            continue
        # where the ghost node's linear interpolation is exact
        own = 1.0 - weights.sum()
        point = own * grid.centers[cells[0]] + weights @ grid.centers[cells[2:]]
        ax.plot(
            *np.array([point, grid.centers[cells[1]]]).T,
            color=GHOST_NODE_COLOR,
            lw=0.6,
            ls="--",
        )
        ax.plot(
            *point,
            marker="o",
            mfc="white",
            mec=GHOST_NODE_COLOR,
            mew=0.8,
            ms=4.5,
            ls="none",
            # above the normals' arrows
            zorder=5,
        )


def connections_figure(grid, triangles):
    """A cell of the triangle grid of a mesh and of its Voronoi grid, with its
    connections to the cells beside it."""
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"]], figsize=(6.7, 3.9), layout="constrained"
        )
        # a window twice the size of the Voronoi cell nearest the point, around
        # it in B and around the triangle in A
        voronoi_cell = int(np.argmin(np.hypot(*(grid.centers - CONNECTION_POINT).T)))
        center = grid.centers[voronoi_cell]
        extent = np.ptp(grid.vertices[grid.cells[voronoi_cell]], axis=0).max()
        window = (*center, 2.0 * extent)
        for letter, g, heading in (
            ("A", triangles, "Triangle grid, centered on centroids"),
            ("B", grid, "Voronoi grid"),
        ):
            g_connections = connections if g is grid else mgu.cell_connections(g)
            # the triangle whose centroid is nearest the Voronoi cell's center,
            # one of its corners
            cell = int(np.argmin(np.hypot(*(g.centers - center).T)))
            # the ghost nodes of the triangles, in one layer
            ghosts = None if g is grid else mgu.grid_layers(g, 1.0, [0.0]).ghost_nodes()
            # the triangle centered in its panel, so its neighbors and their
            # ghost nodes show
            panel = window if g is grid else (*g.centers[cell], window[2])
            draw_connections(axd[letter], g, g_connections, cell, panel, ghosts)
            styles.heading(ax=axd[letter], letter=letter, heading=heading)
            styles.xlabel(ax=axd[letter], label="x, in meters")
        styles.ylabel(ax=axd["A"], label="y, in meters")
        handles = [
            Patch(facecolor=CONNECTED_CELL_COLOR, edgecolor="0.35", label="Cell"),
            plt.Line2D([], [], color=FACE_COLOR, lw=1.6, label="Shared face"),
            plt.Line2D([], [], color=DISTANCE_COLOR, lw=1.0, label="Distance to face"),
            plt.Line2D(
                [],
                [],
                color="black",
                lw=0.6,
                marker=">",
                ms=4,
                label="Face normal",
            ),
            plt.Line2D(
                [], [], color="0.3", lw=0.5, ls=":", label="Line between centers"
            ),
            plt.Line2D(
                [], [], color="0.2", marker=".", ms=3, ls="none", label="Cell center"
            ),
            plt.Line2D(
                [],
                [],
                color=GHOST_NODE_COLOR,
                lw=0.6,
                ls="--",
                marker="o",
                mfc="white",
                mew=0.8,
                ms=4.5,
                label="Ghost node and line to other center",
            ),
        ]
        explanation(fig, handles, columns=3)
        plain_axes(fig)
        save(fig, "connections.pdf")
        plt.close(fig)


# the west-east line of the layers' section, through the lake's basin, in
# meters
SECTION_Y = float(np.mean(np.array(LAKE)[:, 1]))
SECTION = [(0.0, SECTION_Y), (5000.0, SECTION_Y)]
LAYER_NAMES = ("Upper aquifer", "Clay", "Lower aquifer")
PASS_THROUGH_COLOR = "#bdbdbd"
# the interval of the land surface's contours, in meters
CONTOUR_INTERVAL = 2.0


def shade_cells(ax, grid, values, cmap, limits, label, fig):
    """Shade the cells by a value, with a color bar below; cells whose value
    is nan are pass-through cells."""
    shading = PolyCollection(
        [grid.vertices[cell] for cell in grid.cells],
        array=values,
        cmap=cmap,
        edgecolors="face",
        linewidths=0.2,
    )
    shading.set_clim(*limits)
    shading.cmap.set_bad(PASS_THROUGH_COLOR)
    ax.add_collection(shading)
    ax.xaxis.set_major_formatter(THOUSANDS)
    ax.yaxis.set_major_formatter(THOUSANDS)
    ax.set_aspect("equal")
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)
    bar = fig.colorbar(shading, ax=ax, location="bottom", shrink=0.9, pad=0.02)
    bar.set_label(label)


def draw_streams_and_lake(ax, mesh):
    for segment, marker in zip(mesh.segments, mesh.segment_markers, strict=True):
        if marker == RIVER_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="#1f78b4", lw=0.8)
        elif marker == LAKE_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="#08306b", lw=0.6, ls="--")


# the side of the block of the valley's layers drawn in 3D, around the
# confluence, where the clay has not pinched out, in meters, and how many
# times its depths are drawn
VTK_WINDOW = 600.0
VTK_EXAGGERATION = 10.0
# the colors of the upper aquifer, the clay, and the lower aquifer
LAYER_COLORS = ("#a6cee3", "#b2df8a", "#fdbf6f")


def vtk_figure(path, windows):
    """The valley's layers around the confluence as the prisms of the VTK
    file, read back from it, drawn in 3D."""
    import xml.etree.ElementTree as ElementTree

    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    arrays = {}
    for array in ElementTree.parse(path).iter("DataArray"):
        arrays[array.get("Name") or "points"] = np.array(
            array.text.split(), dtype=float
        )
    points = arrays["points"].reshape(-1, 3)
    offsets = arrays["offsets"].astype(int)
    starts = np.r_[0, offsets[:-1]]
    d = valley.layers.disu
    x, y, side = windows["C"][0], windows["C"][1], VTK_WINDOW
    faces, colors = [], []
    for node, (start, end) in enumerate(zip(starts, offsets, strict=True)):
        prism = points[start:end]
        if np.abs(prism[:, :2].mean(axis=0) - (x, y)).max() > 0.5 * side:
            continue
        n = len(prism) // 2
        scaled = prism * (1.0, 1.0, VTK_EXAGGERATION)
        top, bottom = scaled[:n], scaled[n:]
        faces.append(top)
        faces.extend(
            [top[i], top[(i + 1) % n], bottom[(i + 1) % n], bottom[i]] for i in range(n)
        )
        colors.extend([LAYER_COLORS[d.layers[node]]] * (n + 1))
    with styles.USGSPlot():
        fig = plt.figure(figsize=(5.5, 4.6))
        ax = fig.add_subplot(projection="3d")
        ax.add_collection3d(
            Poly3DCollection(
                faces, facecolors=colors, edgecolors="0.3", linewidths=0.15
            )
        )
        ax.set_xlim(x - 0.5 * side, x + 0.5 * side)
        ax.set_ylim(y - 0.5 * side, y + 0.5 * side)
        z = points[:, 2] * VTK_EXAGGERATION
        ax.set_zlim(z.min(), z.max())
        ax.view_init(elev=25, azim=-60)
        ax.set_xlabel("x, in meters")
        ax.set_ylabel("y, in meters")
        ax.set_zlabel(f"Elevation, in meters, depths drawn {VTK_EXAGGERATION:g} times")
        handles = [
            Patch(facecolor=color, edgecolor="0.3", label=name)
            for color, name in zip(LAYER_COLORS, LAYER_NAMES, strict=True)
        ]
        ax.legend(handles=handles, loc="upper left", frameon=False)
        fig.savefig(FIGURES / "valley_vtk.pdf", bbox_inches="tight", pad_inches=0.05)
        save_png(fig, "valley_vtk.pdf")
        plt.close(fig)
    return {
        "vtkwindow": f"{VTK_WINDOW:,.0f}",
        "vtkexaggeration": f"{VTK_EXAGGERATION:g}",
        "vtknodes": f"{len(offsets):,}",
    }


def layers_figure(grid, mesh, layers):
    """The land surface, the clay's thickness with its pass-through cells,
    the base of the lower aquifer, and a west-east section of the layers."""
    clay = layers.botm[0] - layers.botm[1]
    passing = layers.idomain[1] < 0
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B", "C"], ["D", "D", "D"]],
            figsize=(6.7, 7.6),
            layout="constrained",
            height_ratios=(2.2, 1.0),
        )
        shade_cells(
            axd["A"],
            grid,
            layers.top,
            "terrain",
            (0.0, np.ceil(layers.top.max())),
            "Land surface, in meters",
            fig,
        )
        levels = np.arange(0.0, layers.top.max(), CONTOUR_INTERVAL)
        axd["A"].tricontour(
            *grid.centers.T, layers.top, levels=levels, colors="0.3", linewidths=0.3
        )
        shade_cells(
            axd["B"],
            grid,
            np.where(passing, np.nan, clay),
            "YlOrBr",
            (0.0, CLAY_THICKNESS),
            "Clay thickness, in meters",
            fig,
        )
        shade_cells(
            axd["C"],
            grid,
            layers.botm[-1],
            "viridis",
            (np.floor(layers.botm[-1].min()), np.ceil(layers.botm[-1].max())),
            "Base of lower aquifer, in meters",
            fig,
        )
        for letter, heading in (
            ("A", "Land surface"),
            ("B", "Clay"),
            ("C", "Base of lower aquifer"),
        ):
            ax = axd[letter]
            draw_streams_and_lake(ax, mesh)
            ax.plot(*np.array(SECTION).T, color="black", lw=0.6)
            styles.heading(ax=ax, letter=letter, heading=heading)
            if letter != "A":
                ax.tick_params(labelleft=False)
        styles.ylabel(ax=axd["A"], label="y, in meters")

        ax = axd["D"]
        along = mgu.cells_along_line(grid, SECTION)
        tops = np.vstack([layers.top, layers.botm[:-1]])
        for cell, start, length in zip(
            along.cells, along.starts, along.lengths, strict=True
        ):
            for layer in range(len(layers.botm)):
                through = layers.idomain[layer, cell] < 0
                ax.add_patch(
                    Rectangle(
                        (start, layers.botm[layer, cell]),
                        length,
                        tops[layer, cell] - layers.botm[layer, cell],
                        facecolor=PASS_THROUGH_COLOR
                        if through
                        else LAYER_COLORS[layer],
                        edgecolor="0.35",
                        linewidth=0.1,
                    )
                )
        ax.set_xlim(along.starts.min(), (along.starts + along.lengths).max())
        ax.set_ylim(
            np.floor(layers.botm[-1].min() / 10.0) * 10.0, layers.top.max() + 5.0
        )
        ax.xaxis.set_major_formatter(THOUSANDS)
        ax.text(0.01, 0.97, "A", transform=ax.transAxes, va="top", fontsize=7)
        ax.text(
            0.99,
            0.97,
            "A\u2032",
            transform=ax.transAxes,
            va="top",
            ha="right",
            fontsize=7,
        )
        styles.heading(ax=ax, letter="D", heading="Section A\u2013A\u2032")
        styles.xlabel(ax=ax, label="x, in meters")
        styles.ylabel(ax=ax, label="Elevation, in meters")
        handles = [
            Patch(facecolor=color, edgecolor="0.35", label=name)
            for color, name in zip(LAYER_COLORS, LAYER_NAMES, strict=True)
        ]
        handles += [
            Patch(
                facecolor=PASS_THROUGH_COLOR,
                edgecolor="0.35",
                label="Pass-through cell",
            ),
            plt.Line2D([], [], color="#1f78b4", lw=0.8, label="Stream"),
            plt.Line2D([], [], color="#08306b", lw=0.6, ls="--", label="Lake shore"),
            plt.Line2D([], [], color="black", lw=0.6, label="Line of section"),
        ]
        explanation(fig, handles, columns=4)
        save(fig, "layers.pdf")
        plt.close(fig)


# the corners of two triangles that share a face, (x, y): each pair is the
# shared face's ends and the two opposite corners, the second of which in
# the obtuse pair makes an angle over 90 degrees opposite the face
ACUTE_PAIR = ((0.0, 0.0), (2.0, 0.0), (1.0, 1.6), (1.1, -1.5))
OBTUSE_PAIR = ((0.0, 0.0), (2.0, 0.0), (1.0, 1.6), (1.1, -0.45))


def obtuse_figure():
    """Two triangles' cells centered on their circumcenters, one pair acute
    and one with an angle over 90 degrees opposite their shared face."""
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"]], figsize=(6.7, 4.0), layout="constrained"
        )
        for letter, pair, heading in (
            ("A", ACUTE_PAIR, "No angle over 90 degrees"),
            ("B", OBTUSE_PAIR, "An angle over 90 degrees opposite the face"),
        ):
            ax = axd[letter]
            a, b, c, d = (np.array(p) for p in pair)
            for triangle, color in (((a, b, c), "#e8e3d3"), ((a, d, b), "#fdbf6f")):
                ax.fill(
                    *np.array(triangle).T, facecolor=color, edgecolor="0.35", lw=0.8
                )
            ax.plot(*np.array([a, b]).T, color="black", lw=2.0)
            for triangle, color in (((a, b, c), "#8c7a4a"), ((a, d, b), "#d9822b")):
                draw_circumcircle(ax, triangle, color)
            centers = [circumcenter(*t) for t in ((a, b, c), (a, d, b))]
            ax.plot(*np.array(centers).T, color="black", lw=0.8, ls=":")
            ax.plot(*np.array(centers).T, "o", color="black", ms=4)
            ax.set_aspect("equal")
            # each panel holds both circumcircles
            low, high = np.full(2, np.inf), np.full(2, -np.inf)
            for triangle in ((a, b, c), (a, d, b)):
                center = circumcenter(*triangle)
                radius = np.hypot(*(triangle[0] - center))
                low = np.minimum(low, center - radius - 0.05)
                high = np.maximum(high, center + radius + 0.05)
            ax.set_xlim(low[0], high[0])
            ax.set_ylim(low[1], high[1])
            ax.set_axis_off()
            styles.heading(ax=ax, letter=letter, heading=heading)
        handles = [
            plt.Line2D([], [], color="black", lw=2.0, label="Shared face"),
            plt.Line2D(
                [], [], color="black", marker="o", ms=4, lw=0, label="Cell center"
            ),
            plt.Line2D(
                [], [], color="black", lw=0.8, ls=":", label="Line between centers"
            ),
            plt.Line2D([], [], color="0.4", lw=0.8, ls="--", label="Circumcircle"),
            plt.Line2D([], [], color="0.4", lw=0.5, label="Perpendicular bisector"),
        ]
        explanation(fig, handles, columns=3)
        save(fig, "obtuse.pdf")
        plt.close(fig)


def draw_circumcircle(ax, triangle, color):
    """Draw a triangle's circumcircle and the perpendicular bisectors of its
    sides, which meet at its circumcenter, each with a right-angle mark."""
    center = circumcenter(*triangle)
    radius = np.hypot(*(triangle[0] - center))
    turn = np.linspace(0.0, 2.0 * np.pi, 181)
    ax.plot(
        center[0] + radius * np.cos(turn),
        center[1] + radius * np.sin(turn),
        color=color,
        lw=0.8,
        ls="--",
    )
    mark = 0.07
    for k in range(3):
        p, q = triangle[k], triangle[(k + 1) % 3]
        middle = 0.5 * (p + q)
        along = (q - p) / np.hypot(*(q - p))
        normal = np.array([-along[1], along[0]])
        # from beyond the side, through its middle, to beyond the center
        reach = np.dot(center - middle, normal)
        ends = [middle - 0.15 * np.sign(reach or 1.0) * normal, center]
        ax.plot(*np.array(ends).T, color=color, lw=0.5)
        corner = [
            middle + mark * along,
            middle + mark * (along + normal),
            middle + mark * normal,
        ]
        ax.plot(*np.array(corner).T, color=color, lw=0.5)


def circumcenter(a, b, c):
    """The circumcenter of the triangle a, b, c."""
    bx, by = b - a
    cx, cy = c - a
    twice = 2.0 * (bx * cy - by * cx)
    b2, c2 = bx * bx + by * by, cx * cx + cy * cy
    return a + np.array([(cy * b2 - by * c2) / twice, (bx * c2 - cx * b2) / twice])


# the steps of building a model grid, each with its Python functions and
# command: the steps every grid takes, and the two paths of step 2
WORKFLOW_FIRST = (
    (
        "1. Describe the model area",
        "mgu.Geometry, mgu.read_features",
        "a .poly file, generate -f",
    ),
)
WORKFLOW_ROWS = (
    (
        "Rows and columns",
        "mgu.structured_grid, mgu.graded_spacing",
        "dis, disv --delr",
    ),
    ("Quadtree", "mgu.quadtree_grid", "disv --quadtree-points"),
)
# rows and columns cut to the boundary, or merged with a mesh's triangles
WORKFLOW_CUT = ("Cut or merged", "clip=, mgu.merge_grids", "disv --clip")
WORKFLOW_MESH = (
    ("Generate a mesh", "mgu.generate", "generate"),
    ("Refine the mesh", "mgu.refine, mgu.refine_by_field", "refine"),
    ("Improve the mesh", "mgu.improve", "improve"),
    # the Voronoi, triangle, and hybrid grids, each mgu.<name>
    ("Grid of the mesh", "mgu.voronoi_grid, triangle_grid, hybrid_grid", "disv -g"),
)
WORKFLOW_LAST = (
    (
        "3. Find the cells of features",
        "mgu.cells_along_line, mgu.cells_at_points",
        "cells",
    ),
    (
        "4. Add layers",
        "mgu.grid_layers, mgu.quadtree_layer_grids",
        "disv, disu",
    ),
    (
        "5. Check and correct the flow",
        "mgu.grid_quality, layers.ghost_nodes",
        "quality, -n",
    ),
    (
        "6. Write the model input",
        "layers.disv_arguments, layers.disu_arguments",
        "dis, disv, disu",
    ),
)


# the optional split into submodels, before the input is written
WORKFLOW_SPLIT = (
    "Split for a parallel run",
    "layers.balanced_submodels",
    "dis, disv, disu -M, -P",
)


def workflow_box(ax, x, y, width, step):
    """A step centered at (x, y), with its name, functions, and command."""
    name, function, command = step
    height = 0.9
    ax.add_patch(
        Rectangle(
            (x - 0.5 * width, y - 0.5 * height),
            width,
            height,
            facecolor="#e8e3d3",
            edgecolor="0.35",
            lw=0.8,
        )
    )
    texts = [
        ax.text(x, y + 0.24, name, ha="center", va="center", fontsize=9, weight="bold")
    ]
    texts.append(
        ax.text(
            x,
            y - 0.05,
            function,
            ha="center",
            va="center",
            fontsize=7,
            family="monospace",
            linespacing=1.0,
        )
    )
    texts.append(
        ax.text(
            x,
            y - 0.24,
            command,
            ha="center",
            va="center",
            fontsize=7,
            family="monospace",
            color="0.35",
        )
    )
    # checked by check_fits once the limits are set
    ax.boxed_texts = [
        *getattr(ax, "boxed_texts", []),
        (texts, x - 0.5 * width, x + 0.5 * width),
    ]
    return height


def check_fits(ax, margin=0.08):
    """Raise ValueError if a box's text does not fit inside it."""
    ax.figure.canvas.draw()
    renderer = ax.figure.canvas.get_renderer()
    for texts, left, right in ax.boxed_texts:
        for text in texts:
            extent = text.get_window_extent(renderer).transformed(
                ax.transData.inverted()
            )
            if extent.x0 < left + margin or extent.x1 > right - margin:
                raise ValueError(f"{text.get_text()!r} does not fit its box")


def workflow_arrow(ax, start, end, **style):
    """An arrow from one point to another."""
    ax.annotate(
        "",
        xy=end,
        xytext=start,
        arrowprops={"arrowstyle": "-|>", "color": "0.2", "lw": 0.8, **style},
    )


def workflow_decision(ax, x, y, question, width=2.4, height=1.0):
    """A yes-or-no question in a diamond centered at (x, y)."""
    ax.add_patch(
        Polygon(
            [
                (x - 0.5 * width, y),
                (x, y + 0.5 * height),
                (x + 0.5 * width, y),
                (x, y - 0.5 * height),
            ],
            facecolor="white",
            edgecolor="0.35",
            lw=0.8,
        )
    )
    ax.text(x, y, question, ha="center", va="center", fontsize=7.5, linespacing=1.0)


def workflow_terminal(ax, x, y, name):
    """A rounded box centered at (x, y) for an action outside the grid."""
    ax.text(
        x,
        y,
        name,
        ha="center",
        va="center",
        fontsize=9,
        weight="bold",
        bbox={
            "boxstyle": "round,pad=0.4",
            "facecolor": "white",
            "edgecolor": "0.35",
            "lw": 0.8,
        },
    )


def workflow_path(ax, points, answer=None, **style):
    """An arrow along a path of points, labeled with an answer at its start."""
    xs, ys = zip(*points)
    ax.plot(xs[:-1], ys[:-1], color="0.2", lw=0.8, **style)
    workflow_arrow(ax, points[-2], points[-1], **style)
    if answer is not None:
        (x0, y0), (x1, y1) = points[0], points[1]
        if y0 == y1:
            ax.text(
                x0 + 0.12 * np.sign(x1 - x0),
                y0 + 0.08,
                answer,
                ha="left" if x1 > x0 else "right",
                va="bottom",
                fontsize=7,
            )
        else:
            ax.text(x0 + 0.2, y0 + 0.02, answer, ha="left", va="top", fontsize=7)


def workflow_figure():
    """The steps of building a model grid as a flow chart, with rows and
    columns and a mesh as the two paths of step 2, and a model run feeding
    the refinement back."""
    half = 0.45
    tip = 0.5
    gap = 1.15
    left, right, middle = 2.55, 8.5, 5.5
    edge = -0.3
    with styles.USGSMap():
        fig, ax = plt.subplots(figsize=(6.7, 8.6), layout="constrained")
        workflow_box(ax, middle, 0.0, 6.0, WORKFLOW_FIRST[0])
        # step 2: rows and columns or a mesh
        choose = -1.3
        ax.text(
            middle + 0.15,
            -0.66,
            "2. Build the grid",
            ha="left",
            va="center",
            fontsize=9,
            weight="bold",
        )
        workflow_arrow(ax, (middle, -half), (middle, choose + tip))
        workflow_decision(ax, middle, choose, "Rows and\ncolumns?")
        top = choose - gap
        workflow_path(
            ax, [(middle - 1.2, choose), (left, choose), (left, top + half)], "Yes"
        )
        workflow_path(
            ax, [(middle + 1.2, choose), (right, choose), (right, top + half)], "No"
        )
        # rows and columns, split further by a quadtree near the features
        rows, quadtree = WORKFLOW_ROWS
        workflow_box(ax, left, top, 5.1, rows)
        split = top - gap
        workflow_arrow(ax, (left, top - half), (left, split + tip))
        workflow_decision(ax, left, split, "Refine near\nfeatures?")
        workflow_path(ax, [(left, split - tip), (left, split - gap + half)], "Yes")
        workflow_box(ax, left, split - gap, 5.1, quadtree)
        fit = split - 2 * gap - 0.35
        join = split - gap - half - 0.3
        workflow_path(
            ax,
            [(left - 1.2, split), (edge, split), (edge, join), (left, join)],
            "No",
        )
        workflow_arrow(ax, (left, split - gap - half), (left, fit + tip))
        workflow_decision(ax, left, fit, "Cut or\nmerge?")
        # the mesh, generated, refined, improved, and made a grid
        for k, step in enumerate(WORKFLOW_MESH):
            y = top - k * gap
            workflow_box(ax, right, y, 6.0, step)
            if k + 1 < len(WORKFLOW_MESH):
                workflow_arrow(ax, (right, y - half), (right, y - gap + half))
        mesh_end = top - (len(WORKFLOW_MESH) - 1) * gap
        fill = fit - gap
        workflow_arrow(ax, (right, mesh_end - half), (right, fill + tip))
        workflow_decision(ax, right, fill, "Merge with\nrows and\ncolumns?", 2.0, 1.1)
        # rows and columns cut or merged, between the two paths
        cut = fill
        workflow_box(ax, middle, cut, 2.8, WORKFLOW_CUT)
        workflow_path(ax, [(left, fit - tip), (left, cut), (middle - 1.4, cut)], "Yes")
        workflow_path(ax, [(right - 1.0, fill), (middle + 1.4, fill)], "Yes", ls=":")
        # steps 3 to 6, which every grid takes
        first = cut - gap - 0.2
        workflow_path(
            ax,
            [(left - 1.2, fit), (edge, fit), (edge, first), (middle - 3.0, first)],
            "No",
        )
        workflow_path(ax, [(right, fill - 0.55), (right, first + half)], "No")
        workflow_arrow(ax, (middle, cut - half), (middle, first + half))
        for k, step in enumerate(WORKFLOW_LAST[:-1]):
            y = first - k * gap
            workflow_box(ax, middle, y, 6.0, step)
            if k + 2 < len(WORKFLOW_LAST):
                workflow_arrow(ax, (middle, y - half), (middle, y - gap + half))
        # the split into submodels for a parallel run, if wanted
        parallel = y - gap
        workflow_arrow(ax, (middle, y - half), (middle, parallel + tip))
        workflow_decision(ax, middle, parallel, "Parallel\nrun?")
        split_x = right + 0.9
        workflow_box(ax, split_x, parallel, 4.4, WORKFLOW_SPLIT)
        workflow_path(ax, [(middle + 1.2, parallel), (split_x - 2.2, parallel)], "Yes")
        last = parallel - gap - 0.2
        workflow_path(
            ax,
            [(split_x, parallel - half), (split_x, last), (middle + 3.0, last)],
        )
        workflow_path(ax, [(middle, parallel - tip), (middle, last + half)], "No")
        workflow_box(ax, middle, last, 6.0, WORKFLOW_LAST[-1])
        # a model run's heads refine the mesh again
        run = last - 0.95
        workflow_arrow(ax, (middle, last - half), (middle, run + 0.25))
        workflow_terminal(ax, middle, run, "Run the model")
        again = run - 1.0
        workflow_arrow(ax, (middle, run - 0.25), (middle, again + 0.55))
        workflow_decision(ax, middle, again, "Refine by\nthe heads?", 2.4, 1.1)
        refine = top - gap
        bend = right + 3.35
        workflow_path(
            ax,
            [
                (middle + 1.2, again),
                (bend, again),
                (bend, refine),
                (right + 3.0, refine),
            ],
            "Yes",
        )
        done = again - 1.1
        workflow_path(ax, [(middle, again - 0.55), (middle, done + 0.25)], "No")
        workflow_terminal(ax, middle, done, "Done")
        ax.set_xlim(edge - 0.4, bend + 0.3)
        ax.set_ylim(done - 0.5, 0.5)
        ax.set_axis_off()
        check_fits(ax)
        save(fig, "workflow.pdf")
        plt.close(fig)


def angles_figure(meshes):
    """The share of triangles whose largest angle is over each angle, for
    meshes given by name."""
    angles = np.linspace(60.0, 130.0, 141)
    with styles.USGSPlot():
        fig, ax = plt.subplots(figsize=(6.7, 3.6), layout="constrained")
        for (name, item), style in zip(meshes.items(), ("-", "--", ":")):
            largest = item.largest_angles()
            share = [100.0 * (largest > angle).mean() for angle in angles]
            ax.plot(angles, share, ls=style, color="black", lw=1.0, label=name)
        for angle in (IMPROVE_ANGLE, MAXIMUM_ANGLE):
            ax.axvline(angle, color="0.6", lw=0.6)
        ax.set_yscale("log")
        ax.set_xlim(60.0, 130.0)
        ax.set_ylim(0.01, 100.0)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        styles.xlabel(ax=ax, label="Largest angle of a triangle, in degrees")
        styles.ylabel(ax=ax, label="Triangles with a larger angle, in percent")
        styles.graph_legend(ax=ax, loc="upper right")
        save(fig, "angles.pdf")
        plt.close(fig)


# the panels of the holes figure, and the color of the cells on each
# marker's edge: the square's boundary and the first and second hole
HOLE_PANELS = {
    "A": ("separate", "Two separate holes"),
    "B": ("overlapping", "Two holes that overlap"),
    "C": ("crossing", "A hole that crosses the boundary"),
    "D": ("nested", "A hole inside another"),
}
HOLE_COLORS = {1: "#b2df8a", 2: "#fdbf6f", 3: "#a6cee3"}


def holes_figure():
    """Voronoi grids of the gallery's square with holes, with the cells on
    each hole's edge and on the boundary shaded by marker."""
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"], ["C", "D"]], figsize=(6.7, 6.9), layout="constrained"
        )
        for letter, (name, heading) in HOLE_PANELS.items():
            ax = axd[letter]
            grid, hole_mesh, _ = gallery.hole_grids[name]
            for marker, color in HOLE_COLORS.items():
                # a hole inside another is not meshed, so has no segments
                if marker not in hole_mesh.segment_markers:
                    continue
                cells = np.unique(mgu.cells_on_segments(grid, hole_mesh, marker).cells)
                if cells.size:
                    ax.add_collection(
                        PolyCollection(
                            [grid.vertices[grid.cells[c]] for c in cells],
                            facecolors=color,
                            edgecolors="none",
                        )
                    )
            ax.add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors="none",
                    edgecolors="0.35",
                    linewidths=0.3,
                )
            )
            for points, _ in gallery.HOLES[name]:
                ring = np.array(points + points[:1])
                ax.plot(*ring.T, color="black", lw=0.9, ls="--")
            ax.plot(
                *np.array(gallery.BOUNDARY + gallery.BOUNDARY[:1]).T,
                color="black",
                lw=0.9,
            )
            ax.set_xlim(-70.0, gallery.SIDE + 10.0)
            ax.set_ylim(-70.0, gallery.SIDE + 10.0)
            ax.set_aspect("equal")
            styles.heading(ax=ax, letter=letter, heading=heading)
        handles = [
            plt.Line2D([], [], color="black", lw=0.9, label="Model boundary"),
            plt.Line2D([], [], color="black", lw=0.9, ls="--", label="Hole polygon"),
            Patch(facecolor=HOLE_COLORS[1], label="Cell on the boundary"),
            Patch(facecolor=HOLE_COLORS[2], label="Cell on the first hole"),
            Patch(facecolor=HOLE_COLORS[3], label="Cell on the second hole"),
        ]
        explanation(fig, handles, columns=3)
        plain_axes(fig, frame=False)
        save(fig, "holes.pdf")
        plt.close(fig)
    return {
        f"holes{name}cells": f"{len(gallery.hole_grids[name][0].cells):,}"
        for name in gallery.HOLES
    }


def cover_figure(mesh):
    """The cover image: the refined mesh of the valley in dark colors, under
    the white title, without axes."""
    fig, ax = plt.subplots(figsize=(8.5, 6.0), facecolor="#1b2a2a")
    regions = mesh.attributes[:, 0].astype(int)
    shades = {AQUIFER: "#2f4a48", LAKE_REGION: "#1f4e79", WELL_REGION: "#7a5a1e"}
    ax.add_collection(
        PolyCollection(
            mesh.vertices[mesh.triangles],
            facecolors=[shades[region] for region in regions],
            edgecolors="#7fa3a0",
            linewidths=0.2,
        )
    )
    for segment, marker in zip(mesh.segments, mesh.segment_markers, strict=True):
        if marker == RIVER_MARKER:
            ax.plot(*mesh.vertices[segment].T, color="#6baed6", lw=1.2)
    ax.set_aspect("equal")
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)
    ax.set_axis_off()
    fig.savefig(
        FIGURES / "cover.png",
        dpi=200,
        bbox_inches="tight",
        facecolor=fig.get_facecolor(),
    )
    plt.close(fig)


def signed(value):
    """A number for the text, with a minus sign rather than a hyphen."""
    return f"{value:g}".replace("-", "$-$")


# the cells whose specific discharge is drawn: those nearest a lattice of
# points this many across and down the aquifer
ARROW_COLUMNS, ARROW_ROWS = 12, 4


def uniform_flow_figure(results):
    """The direction of flow in each triangle of the aquifer of uniform flow,
    without and with ghost nodes, with the specific discharge in some."""
    grid = uniform_flow.grid
    fixed = np.zeros(len(grid.cells), dtype=bool)
    fixed[uniform_flow.ends] = True
    directions = {
        gnc: np.degrees(np.arctan2(discharge[:, 1], discharge[:, 0]))
        for gnc, (_, discharge, _) in results.items()
    }
    limit = np.ceil(np.abs(directions[False][~fixed]).max())
    lattice = np.stack(
        np.meshgrid(
            (np.arange(ARROW_COLUMNS) + 0.5) * uniform_flow.LENGTH / ARROW_COLUMNS,
            (np.arange(ARROW_ROWS) + 0.5) * uniform_flow.WIDTH / ARROW_ROWS,
        ),
        axis=-1,
    ).reshape(-1, 2)
    arrows = [int(np.argmin(np.hypot(*(grid.centers - p).T))) for p in lattice]
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A"], ["B"]], figsize=(6.7, 5.4), layout="constrained"
        )
        for letter, gnc, heading in (
            ("A", False, "Without ghost-node correction"),
            ("B", True, "With ghost-node correction"),
        ):
            ax = axd[letter]
            values = np.where(fixed, np.nan, directions[gnc])
            shading = PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                array=values,
                cmap="RdBu_r",
                edgecolors="0.45",
                linewidths=0.25,
            )
            shading.set_clim(-limit, limit)
            shading.cmap.set_bad("0.8")
            ax.add_collection(shading)
            discharge = results[gnc][1][arrows]
            ax.quiver(
                *grid.centers[arrows].T,
                *discharge.T,
                angles="xy",
                pivot="middle",
                color="black",
                width=0.003,
            )
            ax.set_aspect("equal")
            ax.set_xlim(0, uniform_flow.LENGTH)
            ax.set_ylim(0, uniform_flow.WIDTH)
            ax.xaxis.set_major_formatter(THOUSANDS)
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.ylabel(ax=ax, label="y, in meters")
        styles.xlabel(ax=axd["B"], label="x, in meters")
        bar = fig.colorbar(
            shading, ax=list(axd.values()), location="bottom", shrink=0.6, pad=0.02
        )
        bar.set_label("Direction of flow, in degrees counterclockwise from the x axis")
        handles = [
            Patch(facecolor="0.8", edgecolor="0.45", label="Fixed-head cell"),
            plt.Line2D(
                [],
                [],
                color="black",
                marker=r"$\rightarrow$",
                ms=8,
                ls="none",
                label="Specific discharge",
            ),
        ]
        explanation(fig, handles, columns=2)
        save(fig, "uniform_flow.pdf")
        plt.close(fig)
    return limit


def up(value, digits=1):
    """A largest value rounded up, so the text's bound stays true."""
    scale = 10.0**digits
    return f"{np.ceil(value * scale) / scale:.{digits}f}"


# the cases of dipping_flow.run(): the connectivity and whether XT3D is used
DIPPING_CASES = [(c, x) for c in ("layered", "full") for x in (False, True)]


def dipping_flow_figure(results):
    """The cross section of the dipping aquifer in each case, its cells
    shaded by the head error, and the values the text quotes of it."""
    errors = [head - expected for _, _, expected, head in results]
    limit = max(np.abs(e).max() for e in errors)
    with styles.USGSPlot():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"], ["C", "D"]], figsize=(5.0, 5.8), layout="constrained"
        )
        for letter, (connectivity, xt3d), (disu, aquifer, _, _), error in zip(
            "ABCD", DIPPING_CASES, results, errors, strict=True
        ):
            ax = axd[letter]
            west = dipping_flow.grid.centers[disu.cells, 0] - 0.5
            boxes = [
                [(a, b), (a + 1, b), (a + 1, t), (a, t)]
                for a, b, t in zip(west, disu.bot, disu.top, strict=True)
            ]
            shading = PolyCollection(
                boxes, array=error, cmap="RdBu", edgecolors="0.6", linewidths=0.3
            )
            shading.set_clim(-limit, limit)
            ax.add_collection(shading)
            ax.add_collection(
                PolyCollection(
                    [b for b, a in zip(boxes, aquifer, strict=True) if a],
                    facecolors="none",
                    edgecolors="black",
                    linewidths=0.8,
                )
            )
            ax.set_xlim(0, dipping_flow.COLUMNS)
            ax.set_ylim(0, dipping_flow.model_top)
            ax.set_aspect("equal")
            formulation = "XT3D" if xt3d else "standard"
            styles.heading(
                ax=ax,
                letter=letter,
                heading=f"{connectivity.capitalize()}, {formulation}",
            )
            if letter in "CD":
                styles.xlabel(ax=ax, label="Distance, in meters")
            if letter in "AC":
                styles.ylabel(ax=ax, label="Elevation, in meters")
        bar = fig.colorbar(
            shading, ax=list(axd.values()), location="bottom", shrink=0.6, pad=0.02
        )
        bar.set_label("Simulated minus expected head, in meters")
        handles = [Patch(facecolor="none", edgecolor="black", label="Aquifer cell")]
        explanation(fig, handles)
        save(fig, "dipping_flow.pdf")
        plt.close(fig)
    values = {
        "dipangle": f"{dipping_flow.DIP:g}",
        "dipcolumns": f"{dipping_flow.COLUMNS}",
        "diprise": f"{dipping_flow.rise:.3f}",
        "dipconfiningk": f"{dipping_flow.CONFINING_K:g}",
    }
    for connectivity, built in dipping_flow.layers.items():
        # each connection is listed from both of its cells
        count = (built.disu.iac - 1).sum() // 2
        values[f"dip{connectivity}connections"] = f"{count:,}"
    for (connectivity, xt3d), (_, aquifer, _, _), error in zip(
        DIPPING_CASES, results, errors, strict=True
    ):
        name = f"dip{connectivity}{'xt' if xt3d else 'standard'}"
        values[name] = up(np.abs(error[aquifer]).max(), 2)
    return values


# the cases of dipping_fault.run(): the fault and whether its vertical pairs
# are barriers
FAULT_CASES = [("vertical", True), ("dipping", True), ("dipping", False)]


def fault_faces(pairs):
    """The face of each barrier pair in the cross section, as its two ends."""
    disu = dipping_fault.layers.disu
    width = dipping_fault.WIDTH
    faces = []
    for (a, b), (ca, cb) in zip(pairs.nodes, pairs.cells, strict=True):
        if ca == cb:
            # the bottom of the upper cell
            z = max(disu.bot[a], disu.bot[b])
            faces.append([(ca * width, z), ((ca + 1) * width, z)])
        else:
            x = max(ca, cb) * width
            top = min(disu.top[a], disu.top[b])
            bottom = max(disu.bot[a], disu.bot[b])
            faces.append([(x, bottom), (x, top)])
    return faces


def dipping_fault_figure(results):
    """The cross section in each case of the dipping fault, its cells shaded
    by head, with the fault and the faces of its barriers, and the values the
    text quotes of it."""
    disu = dipping_fault.layers.disu
    width = dipping_fault.WIDTH
    west = dipping_fault.grid.centers[disu.cells, 0] - 0.5 * width
    boxes = [
        [(a, b), (a + width, b), (a + width, t), (a, t)]
        for a, b, t in zip(west, disu.bot, disu.top, strict=True)
    ]
    headings = {
        ("vertical", True): "Vertical fault",
        ("dipping", True): "Fault flattening with depth",
        ("dipping", False): "Fault flattening with depth, without its vertical pairs",
    }
    with styles.USGSPlot():
        fig, axd = plt.subplot_mosaic(
            [["A"], ["B"], ["C"]], figsize=(6.5, 5.6), layout="constrained"
        )
        for letter, case, (pairs, head, _) in zip(
            "ABC", FAULT_CASES, results, strict=True
        ):
            fault, vertical_pairs = case
            ax = axd[letter]
            shading = PolyCollection(
                boxes, array=head, cmap="viridis", edgecolors="0.7", linewidths=0.3
            )
            shading.set_clim(dipping_fault.EAST_HEAD, dipping_fault.WEST_HEAD)
            ax.add_collection(shading)
            traces = dipping_fault.faults[fault]
            ax.plot(
                [t[0][0] for t in traces],
                [t[0][2] for t in traces],
                color="black",
                linestyle="--",
                linewidth=0.8,
            )
            faces = fault_faces(pairs)
            stacked = pairs.cells[:, 0] == pairs.cells[:, 1]
            for face, vertical in zip(faces, stacked, strict=True):
                (x0, z0), (x1, z1) = face
                barrier = vertical_pairs or not vertical
                ax.plot(
                    [x0, x1],
                    [z0, z1],
                    color="red" if barrier else "orange",
                    linestyle="-" if barrier else ":",
                    linewidth=2.0,
                    solid_capstyle="butt",
                )
            ax.set_xlim(0, dipping_fault.COLUMNS * width)
            ax.set_ylim(
                dipping_fault.TOP - 5.0 * dipping_fault.LAYERS, dipping_fault.TOP
            )
            ax.set_aspect("equal")
            styles.heading(ax=ax, letter=letter, heading=headings[case])
            styles.ylabel(ax=ax, label="Elevation, in meters")
        styles.xlabel(ax=axd["C"], label="Distance, in meters")
        bar = fig.colorbar(
            shading, ax=list(axd.values()), location="bottom", shrink=0.6, pad=0.02
        )
        bar.set_label("Simulated head, in meters")
        handles = [
            plt.Line2D([], [], color="black", linestyle="--", label="Fault"),
            plt.Line2D([], [], color="red", linewidth=2.0, label="Barrier face"),
            plt.Line2D(
                [], [], color="orange", linestyle=":", linewidth=2.0, label="Open face"
            ),
        ]
        explanation(fig, handles)
        save(fig, "dipping_fault.pdf")
        plt.close(fig)
    flows = {
        case: flow for case, (_, _, flow) in zip(FAULT_CASES, results, strict=True)
    }
    pairs = results[1][0]
    vertical = int((pairs.cells[:, 0] == pairs.cells[:, 1]).sum())
    return {
        "dfcolumns": f"{dipping_fault.COLUMNS}",
        "dfwidth": f"{dipping_fault.WIDTH:g}",
        "dflayers": f"{dipping_fault.LAYERS}",
        "dfhydchr": f"{dipping_fault.HYDCHR:g}",
        "dfk": f"{dipping_fault.K:g}",
        "dfpairs": f"{len(pairs.cells)}",
        "dfverticalpairs": f"{vertical}",
        "dfverticalfaultpairs": f"{len(results[0][0].cells)}",
        "dfflowvertical": f"{flows['vertical', True]:.2f}",
        "dfflowdipping": f"{flows['dipping', True]:.2f}",
        "dfflowopen": f"{flows['dipping', False]:.1f}",
        "dfleakratio": f"{flows['dipping', False] / flows['dipping', True]:.0f}",
    }


def uniform_flow_values(results, direction_limit):
    """The values the text quotes of the aquifer of uniform flow."""
    interior = np.setdiff1d(np.arange(len(uniform_flow.grid.cells)), uniform_flow.ends)
    values = {
        "uflength": f"{uniform_flow.LENGTH:,.0f}",
        "ufwidth": f"{uniform_flow.WIDTH:,.0f}",
        "ufthickness": f"{uniform_flow.THICKNESS:g}",
        "ufconductivity": f"{uniform_flow.CONDUCTIVITY:g}",
        "ufwesthead": f"{uniform_flow.WEST_HEAD:g}",
        "ufeasthead": f"{uniform_flow.EAST_HEAD:g}",
        "ufarea": f"{uniform_flow.MAXIMUM_AREA:,.0f}",
        "ufrefineangle": f"{uniform_flow.REFINE_ANGLE:g}",
        "ufimproveangle": f"{uniform_flow.IMPROVE_ANGLE:g}",
        "uftriangles": f"{len(uniform_flow.grid.cells):,}",
        "ufghostnodes": f"{len(uniform_flow.ghost_nodes.weights):,}",
        "ufexactinflow": f"{uniform_flow.exact_inflow:.2f}",
        "ufdirectionlimit": f"{direction_limit:g}",
    }
    for gnc, name in ((False, "none"), (True, "gnc")):
        heads, discharge, inflow = results[gnc]
        direction = np.degrees(
            np.arctan2(discharge[interior, 1], discharge[interior, 0])
        )
        # in millimeters, degrees, and percent
        errors = {
            "headerror": 1000 * np.abs(heads - uniform_flow.exact_heads).max(),
            "direction": np.abs(direction).max(),
            "inflowerror": 100
            * abs(inflow - uniform_flow.exact_inflow)
            / uniform_flow.exact_inflow,
        }
        values[f"uf{name}inflow"] = f"{inflow:.2f}"
        for key, error in errors.items():
            # with ghost nodes, the power of ten the error is below
            values[f"uf{name}{key}"] = (
                int(np.ceil(np.log10(error))) if gnc else up(error)
            )
    return values


# the half width of the windows around the well, in meters
WELL_FLOW_WINDOW = 60.0


def well_flow_errors(results):
    """For each grid, the distances, head errors, and cells inside the ring
    and on and beyond it, of well_flow.head_errors()."""
    return {
        name: well_flow.head_errors(well_flow.grids[name], *result)
        for name, result in results.items()
    }


# the side of the close-ups of refinement by heads, around the well, in
# meters, and the distance from the well beyond which head errors are
# compared, which leaves out the cells whose heads depend on how the well is
# placed in its cell
FIELD_WINDOW = 400.0
FIELD_DISTANCE = 50.0
# the smallest head error shaded, in meters
FIELD_SMALLEST_ERROR = 1e-4
FIELD_HEADINGS = {
    "coarse": "Coarse",
    "by heads": "Refined where heads change",
    "uniform": "Refined everywhere",
}


# the interval of the head contours of the valley's model, in meters, and
# the distance from the river or a well within which a new vertex counts as
# near it, in meters
VALLEY_HEAD_INTERVAL = 0.5
VALLEY_NEAR = 300.0


def valley_model_figure(runs):
    """The heads of the upper aquifer of the valley's model, the grid of its
    mesh refined by them, and how the heads changed when the refined grid
    was run."""
    mesh, grid, heads = runs["valley"]
    refined, refined_grid, _ = runs["refined"]
    change = valley_model.head_changes(runs)
    limit = np.abs(change).max()
    wells = np.array(valley.WELLS)
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B", "C"]], figsize=(7.0, 4.4), layout="constrained"
        )
        ax = axd["A"]
        shade_cells(
            ax,
            grid,
            heads[0],
            "viridis",
            (heads[0].min(), heads[0].max()),
            "Head, in meters",
            fig,
        )
        levels = (
            np.arange(
                np.floor(heads[0].min() / VALLEY_HEAD_INTERVAL),
                np.ceil(heads[0].max() / VALLEY_HEAD_INTERVAL) + 1,
            )
            * VALLEY_HEAD_INTERVAL
        )
        ax.tricontour(
            *grid.centers.T, heads[0], levels=levels, colors="white", linewidths=0.4
        )
        ax = axd["B"]
        ax.add_collection(
            PolyCollection(
                [refined_grid.vertices[cell] for cell in refined_grid.cells],
                facecolors="none",
                edgecolors="0.35",
                linewidths=0.1,
            )
        )
        ax.set_aspect("equal")
        ax.set_xlim(*X_LIMITS)
        ax.set_ylim(*Y_LIMITS)
        ax.xaxis.set_major_formatter(THOUSANDS)
        ax.yaxis.set_major_formatter(THOUSANDS)
        shade_cells(
            axd["C"],
            grid,
            change,
            "RdBu",
            (-limit, limit),
            "Change in head, in meters",
            fig,
        )
        for letter, heading in zip(
            "ABC",
            (
                "Heads of the first run",
                "Refined by heads and land surface",
                "Change in head",
            ),
            strict=True,
        ):
            ax = axd[letter]
            draw_streams_and_lake(ax, mesh)
            ax.plot(*wells.T, marker="o", color="black", ms=2.5, ls="none")
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
            if letter != "A":
                ax.tick_params(labelleft=False)
        styles.ylabel(ax=axd["A"], label="y, in meters")
        save(fig, "valley_model.pdf")
        plt.close(fig)
    # the triangles each field limits, where the new vertices are, and the
    # largest changes, as the guide says, each against all triangles or cells
    corners = mesh.vertices[mesh.triangles]
    u, v = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    over = {name: area > limits for name, limits in runs["limits"].items()}
    shore = [[*valley.LAKE, valley.LAKE[0]]]

    def near_shore(points):
        return valley.distance_to_lines(points, shore) < VALLEY_NEAR

    centroids = corners.mean(axis=1)
    heads_shore = near_shore(centroids[over["heads"]]).mean()
    all_shore = near_shore(centroids).mean()
    old = {tuple(xy) for xy in mesh.vertices}
    new = np.array([xy for xy in refined.vertices if tuple(xy) not in old])
    ridge = np.abs(new[:, 1] - RIDGE_Y) < valley.RIDGE_WIDTH
    near_wells = np.hypot(*(new[:, np.newaxis] - wells).T).min(axis=0) < VALLEY_NEAR
    largest = near_shore(grid.centers[np.abs(change) > 0.5 * limit]).mean()
    if not (
        heads_shore > 2.0 * all_shore
        and ridge.mean() > 0.4
        and near_wells.mean() < 0.1
        and largest > 0.9
    ):
        raise ValueError("the valley's refinement no longer compares as the guide says")
    return {
        "vmnear": f"{VALLEY_NEAR:g}",
        "vmheadsshore": f"{100 * heads_shore:.0f}",
        "vmallshore": f"{100 * all_shore:.0f}",
        "vmridgepercent": f"{100 * ridge.mean():.0f}",
        "vmridgewidth": f"{valley.RIDGE_WIDTH:g}",
        "vmwellpercent": f"{100 * near_wells.mean():.0f}",
        "vmlargestshore": f"{100 * largest:.0f}",
        "vmheadspercent": f"{100 * over['heads'].mean():.0f}",
        "vmlandpercent": f"{100 * over['land'].mean():.0f}",
        "vmbothpercent": f"{100 * (over['heads'] & over['land']).mean():.0f}",
        "vmlandchange": f"{valley_model.LAND_CHANGE:g}",
        "vmstagedepth": f"{valley_model.STAGE_DEPTH:g}",
        "vmcells": f"{len(grid.cells):,}",
        "vmrefinedcells": f"{len(refined_grid.cells):,}",
        "vmchange": f"{valley_model.HEAD_CHANGE:g}",
        "vmsmallest": f"{valley_model.SMALLEST_AREA:g}",
        "vmlargest": up(limit, 2),
        "vminterval": f"{VALLEY_HEAD_INTERVAL:g}",
        "vmrecharge": f"{valley_model.RECHARGE:g}",
        "vmrate": f"{valley_model.PUMPING_RATE:,.0f}",
        "vmstage": f"{valley_model.LAKE_STAGE:g}",
    }


def existing_figure():
    """The valley's grid read from a DISV file, with the faces that need a
    ghost node only because the file rounds its coordinates, and the grid
    split into submodels."""
    with tempfile.TemporaryDirectory() as workspace:
        valley_existing.write(workspace)
        grid, rounded, layers, submodels = valley_existing.read(workspace)
    built = valley_model.build(valley.delaunay_refined)[1].ghost_nodes()
    ghost = rounded.ghost_nodes()
    upper = ghost.layers[:, 0] == 0
    faces = []
    for cell, other in ghost.cells[upper, :2]:
        shared = sorted(set(grid.cells[cell]) & set(grid.cells[other]))
        faces.append(grid.vertices[shared].mean(axis=0))
    faces = np.array(faces)
    counts = {
        "built": len(built.cells),
        "rounded": len(ghost.cells),
        "tilted": len(layers.ghost_nodes().cells),
    }
    # the grid as built gets a few, on very short faces, from rounding in
    # its own arithmetic
    if not (
        counts["tilted"] == 0
        and counts["built"] < counts["rounded"] / 100
        and (counts["built"] == 0 or np.abs(built.weights).max() < 1e-9)
    ):
        raise ValueError(
            "the read grid's ghost nodes no longer compare as the guide says"
        )
    colors = plt.get_cmap("Pastel1").colors
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"]], figsize=(6.5, 3.6), layout="constrained"
        )
        cells = [grid.vertices[cell] for cell in grid.cells]
        axd["A"].add_collection(
            PolyCollection(cells, facecolors="white", edgecolors="0.7", linewidths=0.2)
        )
        axd["A"].plot(*faces.T, marker="o", color="#d7301f", ms=1.6, ls="none")
        axd["B"].add_collection(
            PolyCollection(
                cells,
                facecolors=[colors[part % len(colors)] for part in submodels],
                edgecolors="0.6",
                linewidths=0.2,
            )
        )
        for letter, heading in zip(
            "AB",
            (
                f"Upper layer, {int(upper.sum()):,} ghost nodes from rounding",
                f"{valley_existing.SUBMODELS} submodels",
            ),
            strict=True,
        ):
            ax = axd[letter]
            ax.set_aspect("equal")
            ax.set_xlim(*X_LIMITS)
            ax.set_ylim(*Y_LIMITS)
            ax.xaxis.set_major_formatter(THOUSANDS)
            ax.yaxis.set_major_formatter(THOUSANDS)
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
        axd["B"].tick_params(labelleft=False)
        styles.ylabel(ax=axd["A"], label="y, in meters")
        handles = [
            plt.Line2D(
                [],
                [],
                marker="o",
                color="#d7301f",
                ms=3.0,
                ls="none",
                label="Face given a ghost node by rounding",
            ),
            *[
                Patch(fc=colors[part], ec="0.6", lw=0.2, label=f"Submodel {part + 1}")
                for part in range(valley_existing.SUBMODELS)
            ],
        ]
        explanation(fig, handles, columns=3)
        save(fig, "valley_existing.pdf")
        plt.close(fig)
    return {
        "existingcells": f"{len(grid.cells):,}",
        "existingghostnodes": f"{counts['rounded']:,}",
        "existingupper": f"{int(upper.sum()):,}",
        "existingbuilt": f"{counts['built']:,}",
        # the power of 10 the largest weight is under
        "existingweightpower": int(np.ceil(np.log10(np.abs(ghost.weights).max()))),
        "existingtilt": f"{valley_existing.TILT:g}",
        "existingsubmodels": f"{valley_existing.SUBMODELS}",
    }


def split_figure(results):
    """The valley's grid split into submodels by METIS for balance alone, the
    error in head that the fault's barrier lost between submodels makes, and
    the split with the fault's pairs and the lake kept whole and the far
    cells weighted."""
    grid, pairs, lake, found, heads = results
    weights = valley_split.far_weights(grid)
    far = weights > 1
    connections = mgu.cell_connections(grid)
    first = np.repeat(np.arange(len(grid.cells)), np.diff(connections.offsets))
    second = connections.cells
    errors = {
        name: np.nanmax(np.abs(heads[name] - heads["whole"]), axis=0) for name in found
    }
    split_pairs = {
        name: int(np.count_nonzero(models[pairs[:, 0]] != models[pairs[:, 1]]))
        for name, models in found.items()
    }
    # each connection is listed from both cells, so halve the counts
    far_cut = {
        name: int(
            np.count_nonzero(
                far[first] & far[second] & (models[first] != models[second])
            )
        )
        // 2
        for name, models in found.items()
    }
    lake_parts = {name: len(set(models[lake])) for name, models in found.items()}
    if not (
        split_pairs["balanced"] > 0
        and split_pairs["kept"] == 0
        and lake_parts["balanced"] > 1
        and lake_parts["kept"] == 1
        and far_cut["kept"] < far_cut["balanced"]
        and np.nanmax(errors["kept"]) < valley_split.KEPT_TOLERANCE
        and np.nanmax(errors["balanced"]) > 0.5
    ):
        raise ValueError("the valley's split no longer compares as the guide says")
    # pale colors, so the fault drawn over them stands out
    colors = [*plt.get_cmap("Pastel1").colors, *plt.get_cmap("Pastel2").colors[:3]]
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"], ["C", "D"]], figsize=(6.0, 8.4), layout="constrained"
        )
        # the upper aquifer's head of each split minus the whole model's, on
        # one scale, so a rise is water held back by less of the fault
        changes = {
            name: heads[name][0] - heads["whole"][0] for name in ("balanced", "kept")
        }
        change = changes["balanced"]
        limit = np.nanmax(np.abs(change))
        for split_letter, change_letter, name in (
            ("A", "B", "balanced"),
            ("C", "D", "kept"),
        ):
            models = found[name]
            axd[split_letter].add_collection(
                PolyCollection(
                    [grid.vertices[cell] for cell in grid.cells],
                    facecolors=[colors[model % len(colors)] for model in models],
                    edgecolors="face",
                    linewidths=0.2,
                )
            )
            shading = PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                array=changes[name],
                cmap="RdBu_r",
                edgecolors="face",
                linewidths=0.2,
            )
            shading.set_clim(-limit, limit)
            axd[change_letter].add_collection(shading)
            for letter in (split_letter, change_letter):
                for a, b in pairs:
                    shared = sorted(set(grid.cells[a]) & set(grid.cells[b]))
                    split = models[a] != models[b]
                    axd[letter].plot(
                        *grid.vertices[shared].T,
                        color="black",
                        lw=2.4 if split else 0.9,
                        ls=(0, (1.5, 1.0)) if split else "-",
                    )
        axd["C"].tricontour(
            *grid.centers.T,
            far.astype(float),
            levels=[0.5],
            colors="black",
            linewidths=0.6,
            linestyles=":",
        )
        bar = fig.colorbar(
            shading, ax=[axd["B"], axd["D"]], location="right", shrink=0.6, pad=0.02
        )
        bar.set_label("Change in head of the upper aquifer, in meters")
        for letter, heading in zip(
            "ABCD",
            (
                "Split for balance alone",
                "Head change, barrier lost",
                "Fault pairs and lake kept whole",
                "Head change, barrier kept",
            ),
            strict=True,
        ):
            ax = axd[letter]
            for stream in valley.STREAMS:
                ax.plot(*np.array(stream).T, color="#1f78b4", lw=1.0)
            ax.plot(*np.array([*LAKE, LAKE[0]]).T, color="#08306b", lw=0.8, ls="--")
            ax.plot(*np.array(WELLS).T, marker="o", color="black", ms=2.5, ls="none")
            ax.set_aspect("equal")
            ax.set_xlim(*X_LIMITS)
            ax.set_ylim(*Y_LIMITS)
            ax.xaxis.set_major_formatter(THOUSANDS)
            ax.yaxis.set_major_formatter(THOUSANDS)
            styles.heading(ax=ax, letter=letter, heading=heading)
            if letter in "CD":
                styles.xlabel(ax=ax, label="x, in meters")
            else:
                ax.tick_params(labelbottom=False)
            if letter in "BD":
                ax.tick_params(labelleft=False)
        styles.ylabel(ax=axd["A"], label="y, in meters")
        styles.ylabel(ax=axd["C"], label="y, in meters")
        handles = [
            plt.Line2D([], [], color="black", lw=0.9, label="Fault (HFB faces)"),
            plt.Line2D(
                [],
                [],
                color="black",
                lw=2.4,
                ls=(0, (1.5, 1.0)),
                label="Fault split between submodels",
            ),
            plt.Line2D([], [], color="#1f78b4", lw=1.0, label="Stream (RIV)"),
            plt.Line2D([], [], color="#08306b", lw=0.8, ls="--", label="Lake shore"),
            plt.Line2D(
                [],
                [],
                color="black",
                lw=0.6,
                ls=":",
                label=(
                    f"Over {valley_split.FAR_DISTANCE:g} m from streams, lake, "
                    "and wells"
                ),
            ),
            well_handle(),
        ]
        explanation(fig, handles, columns=2)
        save(fig, "valley_split.pdf")
        plt.close(fig)
    return {
        "vssubmodels": f"{valley_split.SUBMODELS}",
        "vspairs": f"{len(pairs)}",
        "vssplitpairs": f"{split_pairs['balanced']}",
        "vslakeparts": f"{lake_parts['balanced']}",
        "vserror": up(np.nanmax(errors["balanced"]), 1),
        "vsrise": up(np.nanmax(change), 1),
        "vsfall": up(-np.nanmin(change), 1),
        "vskepterror": f"{valley_split.KEPT_TOLERANCE:g}",
        "vsfardistance": f"{valley_split.FAR_DISTANCE:g}",
        "vsfarweight": f"{valley_split.FAR_WEIGHT}",
        "vsfarpercent": f"{100 * far.mean():.0f}",
        "vsfarcutbalanced": f"{far_cut['balanced']}",
        "vsfarcutkept": f"{far_cut['kept']}",
        "vscharacteristic": f"{valley_split.FAULT_CHARACTERISTIC:g}",
    }


def field_refinement_figure(runs):
    """The Voronoi grids of the coarse mesh, the mesh refined where the
    coarse run's heads change fastest, and one refined everywhere to about
    as many cells, shaded by the head error near the well."""
    errors = {}
    for name, (field_grid, (heads, well, edge)) in runs.items():
        distance, error, inside, outside = well_flow.head_errors(
            field_grid, heads, well, edge
        )
        compared = (inside | outside) & (distance > FIELD_DISTANCE)
        errors[name] = (field_grid, np.abs(error), compared)
    limit = max(error[compared].max() for _, error, compared in errors.values())
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B", "C"]], figsize=(7.0, 3.2), layout="constrained"
        )
        for letter, (name, (field_grid, error, compared)) in zip(
            "ABC", errors.items(), strict=True
        ):
            ax = axd[letter]
            shading = PolyCollection(
                [field_grid.vertices[cell] for cell in field_grid.cells],
                array=np.where(compared, error, np.nan),
                cmap="YlOrBr",
                # logarithmic, so the refined grids' smaller errors show
                norm=LogNorm(FIELD_SMALLEST_ERROR, limit),
                edgecolors="0.4",
                linewidths=0.15,
            )
            shading.cmap.set_bad("white")
            ax.add_collection(shading)
            ax.plot(0.0, 0.0, marker="o", color="black", ms=3.0, ls="none")
            zoom(ax, (0.0, 0.0, FIELD_WINDOW))
            ax.set_aspect("equal")
            styles.heading(ax=ax, letter=letter, heading=FIELD_HEADINGS[name])
            styles.xlabel(ax=ax, label="x, in meters")
            if letter != "A":
                ax.tick_params(labelleft=False)
        styles.ylabel(ax=axd["A"], label="y, in meters")
        bar = fig.colorbar(shading, ax=list(axd.values()), location="right", shrink=0.8)
        bar.set_label("Absolute difference from\nthe Thiem head, in meters")
        save(fig, "field_refinement.pdf")
        plt.close(fig)
    rms = {
        name: np.sqrt(np.mean(error[compared] ** 2))
        for name, (_, error, compared) in errors.items()
    }
    # what the guide says of them
    largest = {
        name: error[compared].max() for name, (_, error, compared) in errors.items()
    }
    cells = {name: len(grid.cells) for name, (grid, _, _) in errors.items()}
    if not (
        largest["by heads"] < largest["uniform"] < largest["coarse"]
        and rms["uniform"] < rms["by heads"]
        and abs(cells["uniform"] - cells["by heads"]) < 0.05 * cells["by heads"]
    ):
        raise ValueError("the refinement by heads no longer compares as the guide says")
    return {
        "fieldchange": f"{well_flow.HEAD_CHANGE:g}",
        "fieldsmallest": f"{well_flow.SMALLEST_AREA:g}",
        "fielddistance": f"{FIELD_DISTANCE:g}",
        "fieldwindow": f"{0.5 * FIELD_WINDOW:g}",
        **{
            f"field{key}cells": f"{len(errors[name][0].cells):,}"
            for key, name in (
                ("coarse", "coarse"),
                ("heads", "by heads"),
                ("uniform", "uniform"),
            )
        },
        **{
            f"field{key}largest": up(errors[name][1][errors[name][2]].max(), 4)
            for key, name in (
                ("coarse", "coarse"),
                ("heads", "by heads"),
                ("uniform", "uniform"),
            )
        },
        **{
            f"field{key}rms": up(rms[name] * 1000.0, 2)
            for key, name in (("heads", "by heads"), ("uniform", "uniform"))
        },
    }


def well_flow_figure(errors):
    """The head error in the cells around the well, in the triangle grid and
    the hybrid grid."""
    # the largest error shown, in the cells centered in the windows
    limit = max(
        np.abs(
            error[
                (inside | outside)
                & np.all(np.abs(well_flow.grids[name].centers) < WELL_FLOW_WINDOW, 1)
            ]
        ).max()
        for name, (_, error, inside, outside) in errors.items()
    )
    with styles.USGSMap():
        fig, axd = plt.subplot_mosaic(
            [["A", "B"]], figsize=(6.7, 3.9), layout="constrained"
        )
        for letter, name, heading in (
            ("A", "triangles", "Triangles, well on a corner"),
            ("B", "hybrid", "Hybrid grid, well at a cell center"),
        ):
            ax = axd[letter]
            grid = well_flow.grids[name]
            _, error, inside, outside = errors[name]
            shading = PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                array=np.where(inside | outside, error, np.nan),
                cmap="RdBu_r",
                edgecolors="0.45",
                linewidths=0.25,
            )
            shading.set_clim(-limit, limit)
            shading.cmap.set_bad("0.8")
            ax.add_collection(shading)
            ax.plot(0.0, 0.0, "o", color="black", ms=2.5)
            ax.set_aspect("equal")
            ax.set_xlim(-WELL_FLOW_WINDOW, WELL_FLOW_WINDOW)
            ax.set_ylim(-WELL_FLOW_WINDOW, WELL_FLOW_WINDOW)
            styles.heading(ax=ax, letter=letter, heading=heading)
            styles.xlabel(ax=ax, label="x, in meters")
            ax.tick_params(axis="x", labelrotation=30)
            if letter != "A":
                ax.set_yticklabels([])
        styles.ylabel(ax=axd["A"], label="y, in meters")
        bar = fig.colorbar(
            shading, ax=list(axd.values()), location="bottom", shrink=0.6, pad=0.02
        )
        bar.set_label("Head minus the Thiem head, in meters")
        handles = [
            Patch(facecolor="0.8", edgecolor="0.45", label="Well's cell"),
            well_handle(),
        ]
        explanation(fig, handles)
        save(fig, "well_flow.pdf")
        plt.close(fig)


def well_flow_values(results, errors):
    """The values the text quotes of the pumping well."""
    triangles = well_flow.grids["triangles"]
    corner = int(np.argmin(np.hypot(*triangles.vertices.T)))
    # the distance from the well to its cell's center, in meters
    offset = np.hypot(*triangles.centers[results["triangles"][1]])
    values = {
        "wfradius": f"{well_flow.RADIUS:,.0f}",
        "wfthickness": f"{well_flow.THICKNESS:g}",
        "wfconductivity": f"{well_flow.CONDUCTIVITY:g}",
        "wfrate": f"{well_flow.RATE:,.0f}",
        "wfringradius": f"{well_flow.RING_RADIUS:g}",
        "wfringpoints": f"{well_flow.RING_POINTS}",
        "wfringarea": f"{well_flow.RING_AREA:g}",
        "wfhybriddistance": f"{well_flow.HYBRID_DISTANCE:g}",
        "wfwindow": f"{WELL_FLOW_WINDOW:g}",
        "wfminimumangle": f"{well_flow.MINIMUM_ANGLE:g}",
        "wfrefineangle": f"{well_flow.REFINE_ANGLE:g}",
        "wfimproveangle": f"{well_flow.IMPROVE_ANGLE:g}",
        "wfringdrawdown": f"{-well_flow.thiem(well_flow.RING_RADIUS):.1f}",
        "wfcorner": sum(corner in cell for cell in triangles.cells),
        "wfcornerdistance": f"{offset:.1f}",
    }
    for name in ("triangles", "hybrid"):
        _, error, inside, outside = errors[name]
        values[f"wf{name}cells"] = f"{len(well_flow.grids[name].cells):,}"
        values[f"wf{name}inside"] = up(np.abs(error[inside]).max(), 2)
        values[f"wf{name}outside"] = up(np.abs(error[outside]).max(), 2)
    return values


# the macro prefix of each grid and correction of well_flow.COST_CASES
COST_NAMES = {
    ("voronoi", "none"): "ccvoronoi",
    ("triangles", "none"): "ccnone",
    ("triangles", "ghost nodes"): "ccghost",
    ("triangles", "xt3d"): "ccxtthreed",
}


def correction_cost_values(costs):
    """The values the text quotes of the corrections' run times and errors,
    raising ValueError if the text's comparisons do not hold."""
    voronoi = costs["voronoi", "none"]
    none, ghost, xt3d = (
        costs["triangles", correction] for correction in ("none", "ghost nodes", "xt3d")
    )
    # the run times must differ by a margin, so a busy computer does not
    # reverse them
    if not (
        voronoi[0] < 0.6 * none[0]
        and voronoi[1] < min(none[1], ghost[1], xt3d[1])
        and 1.2 * voronoi[2] < none[2]
        and 1.5 * xt3d[2] < ghost[2]
        and max(ghost[1], xt3d[1]) < none[1]
        and abs(xt3d[1] - ghost[1]) < 0.1 * ghost[1]
    ):
        raise ValueError(f"the corrections' costs no longer match the text: {costs}")
    values = {
        "cccostarea": f"{well_flow.COST_AREA:g}",
        "cccostruns": f"{well_flow.COST_RUNS}",
    }
    for case, prefix in COST_NAMES.items():
        cells, error, seconds, iterations = costs[case]
        values[f"{prefix}cells"] = f"{cells:,}"
        values[f"{prefix}error"] = up(error, 3)
        values[f"{prefix}seconds"] = f"{seconds:.2f}"
        values[f"{prefix}iterations"] = f"{iterations:,}"
        values[f"{prefix}ratio"] = f"{seconds / none[2]:.1f}"
    return values


def main():
    check_names()
    FIGURES.mkdir(exist_ok=True)
    windows = choose_windows(mesh)
    mesh_figure(mesh, windows)
    refine_figure(mesh, refined, windows)
    close_up_figure(
        mesh, refined, windows, MAXIMUM_ANGLE, ("generated", "refined"), "close_ups.pdf"
    )
    traded = mgu.improve(
        refined, maximum_angle=IMPROVE_ANGLE, minimum_angle=TRADED_ANGLE
    )
    improve_figure(refined, improved, traded, windows)
    close_up_figure(
        refined,
        improved,
        windows,
        IMPROVE_ANGLE,
        ("refined", "improved"),
        "improved_close_ups.pdf",
    )
    delaunay = delaunay_refined
    # the cells of the vertices on the lake's shore, which span both sides
    shore = np.unique(delaunay.segments[delaunay.segment_markers == LAKE_MARKER])
    voronoi_figure(grid, delaunay, windows)
    angles_figure({"Generated": mesh, "Refined": refined, "Improved": improved})
    obtuse_figure()
    hole_values = holes_figure()
    workflow_figure()
    # each well is a vertex of the mesh, its ring's center, so its cell is
    # centered on it
    if not np.allclose(grid.centers[well_cells], WELLS):
        raise ValueError("a well's cell is not centered on the well")
    # the streams' marked segments hold the same cells and length as the
    # streams, though in chains that break at the confluence; the confluence
    # is the tributary's last cell, centered on the point it shares with the
    # river, and one of the river's
    on_segments = mgu.cells_on_segments(grid, delaunay, RIVER_MARKER)
    along = np.concatenate([cells.cells for cells in stream_cells])
    if set(on_segments.cells) != set(along) or not np.isclose(
        on_segments.lengths.sum(), sum(cells.lengths.sum() for cells in stream_cells)
    ):
        raise ValueError("the streams' segments do not hold the streams' cells")
    confluence = stream_cells[1].cells[-1]
    if not np.allclose(grid.centers[confluence], TRIBUTARY[-1]) or (
        confluence not in stream_cells[0].cells
    ):
        raise ValueError("the confluence's cell is not where the streams meet")
    features_figure(grid, delaunay, windows)
    lloyd_mean, lloyd_largest, lloyd_full = lloyd_figure(windows)
    # smoothing after improving, kept to the same maximum angle
    improved_smoothed = mgu.improve(
        delaunay_improved,
        smoothing="voronoi",
        maximum_angle=IMPROVE_ANGLE,
        iterations=LLOYD_SWEEPS,
        tolerance=0.0,
    )
    if misalignment(improved_smoothed) <= misalignment(delaunay_improved):
        raise ValueError("smoothing no longer misaligns the triangles' centroids")
    # the fault and the lake's shore lie on faces for their whole length, and
    # the faces of the HFB's cell pairs are the fault
    fault_on, fault_length = faces_on(face_grid, FAULT, False)
    shore_on, shore_length = faces_on(face_grid, LAKE, True)
    hfb_width = sum(
        np.hypot(*np.diff(face_grid.vertices[shared], axis=0)[0])
        for shared in (
            sorted(set(face_grid.cells[first]) & set(face_grid.cells[second]))
            for first, second in hfb_pairs
        )
    )
    # the lake's horizontal connections are as wide as its shore
    lake_width = sum(width for width, _ in shore_faces.values())
    if not (
        np.isclose(fault_on, fault_length)
        and np.isclose(shore_on, shore_length)
        and np.isclose(hfb_width, fault_length)
        and np.isclose(lake_width, shore_length)
    ):
        raise ValueError("the fault or the lake's shore is not on the grid's faces")
    faces_figure()
    jogged = simplify_figure()
    slanted = boundary_end_figure()
    boundary_nodes = boundary_nodes_figure()
    junction = junction_figure()
    joined = join_figure()
    galleried = gallery_figure()
    split_values = split_layers_figure()
    merged_values = merged_figure()
    square_values = squares_figure()
    graded_values = graded_figure()
    quadtree_values = quadtree_figure()
    connections_figure(grid, mgu.triangle_grid(delaunay))
    kinds = hybrid_figure(hybrid, delaunay_improved, windows)
    quality_figure(windows)
    with tempfile.TemporaryDirectory() as workspace:
        flow = {
            gnc: uniform_flow.run(Path(workspace) / str(gnc), gnc)
            for gnc in (False, True)
        }
        wells = {
            name: well_flow.run(Path(workspace) / name, grid)
            for name, grid in well_flow.grids.items()
        }
        costs = well_flow.correction_costs(Path(workspace) / "costs")
        dipping = [
            dipping_flow.run(Path(workspace) / f"dip {c} {x}", c, x)
            for c, x in DIPPING_CASES
        ]
        faulted = [
            dipping_fault.run(Path(workspace) / f"fault {f} {v}", f, v)
            for f, v in FAULT_CASES
        ]
        valley_runs = valley_model.refine_by_heads(Path(workspace) / "valley")
        split_results = valley_split.compare(Path(workspace) / "split")
        field_meshes = well_flow.refine_by_heads(Path(workspace) / "field")
        field_runs = {
            name: (
                mgu.voronoi_grid(field_mesh),
                well_flow.run(
                    Path(workspace) / f"field {name}",
                    mgu.voronoi_grid(field_mesh),
                    field_mesh,
                ),
            )
            for name, field_mesh in field_meshes.items()
        }
    direction_limit = uniform_flow_figure(flow)
    well_errors = well_flow_errors(wells)
    well_flow_figure(well_errors)
    field_values = field_refinement_figure(field_runs)
    valley_model_values = valley_model_figure(valley_runs)
    submodel_values = split_figure(split_results)
    layers_figure(grid, delaunay, layers)
    with tempfile.TemporaryDirectory() as workspace:
        valley.write_for_gis_and_3d(Path(workspace))
        vtk_values = vtk_figure(Path(workspace) / "valley.vtu", windows)
    cover_figure(refined)
    # the class puts this page in place of the agency logo on the cover
    blank = plt.figure(figsize=(1, 1))
    blank.savefig(FIGURES / "blank.pdf", transparent=True)
    plt.close(blank)

    # the values the text quotes, so they always match the figures
    values = {
        **vtk_values,
        **valley_model_values,
        **merged_values,
        **square_values,
        **graded_values,
        **quadtree_values,
        **hole_values,
        **field_values,
        "voronoicells": f"{len(grid.cells):,}",
        **{
            f"quality{name.lower()}{key}": value
            for name, report in quality.items()
            for faces in (report.nonorthogonal_angles.size,)
            for key, value in (
                ("mean", f"{report.nonorthogonal_angles.mean():.1f}"),
                ("largest", f"{report.nonorthogonal_angles.max():.1f}"),
                (
                    "within",
                    f"{100 * (report.nonorthogonal_angles <= 10.0).mean():.0f}",
                ),
                ("ratio", f"{report.area_ratios.max():.1f}"),
                ("offset", f"{report.face_offsets.max():.2f}"),
                ("missed", f"{report.missed_faces:,}"),
                # the angles are listed from both cells of each face, the
                # missed faces once
                ("missedpercent", f"{200 * report.missed_faces / faces:.0f}"),
            )
        },
        "lloydsweeps": LLOYD_SWEEPS,
        "lloydmeanbefore": f"{lloyd_mean[0]:.3f}",
        "lloydmeanafter": f"{lloyd_mean[-1]:.3f}",
        "lloydlargestbefore": f"{lloyd_largest[0]:.2f}",
        "lloydlargestafter": f"{lloyd_largest[-1]:.2f}",
        "lloydmeanone": f"{lloyd_mean[1]:.3f}",
        "lloydside": f"{LLOYD_SIDE:.0f}",
        "lloydfullmeanafter": f"{lloyd_full[-1]:.3f}",
        "lloydimprovedover": mgu.count_angles_over(delaunay_improved, IMPROVE_ANGLE),
        "lloydsmoothedover": mgu.count_angles_over(improved_smoothed, IMPROVE_ANGLE),
        "lloydimprovedmean": f"{mgu.centroid_offsets(delaunay_improved)[0]:.3f}",
        "lloydsmoothedmean": f"{mgu.centroid_offsets(improved_smoothed)[0]:.3f}",
        "lloydimprovedtilt": f"{misalignment(delaunay_improved):.1f}",
        "lloydsmoothedtilt": f"{misalignment(improved_smoothed):.1f}",
        "facecells": f"{len(face_grid.cells):,}",
        "faultspacing": f"{FAULT_SPACING:,.0f}",
        "faultlength": f"{fault_length:,.0f}",
        "hfbpairs": len(hfb_pairs),
        "lakehorizontal": len(shore_faces),
        "lakevertical": len(lake_below),
        "facelakecells": len(lake_cells),
        "shorelength": f"{shore_length:,.0f}",
        "voronoivertices": f"{len(grid.vertices):,}",
        # each face is listed from both of its cells
        "voronoifaces": f"{len(connections.cells) // 2:,}",
        "delaunaytriangles": f"{len(delaunay.triangles):,}",
        "shorecells": len(shore),
        "shorelakecells": int((grid.attributes[shore, 0] == LAKE_REGION).sum()),
        "generatedvertices": len(mesh.vertices),
        "generatedtriangles": len(mesh.triangles),
        "generatedover": int((mesh.largest_angles() > MAXIMUM_ANGLE).sum()),
        "anglesgenerated": f"{100.0 * (mesh.largest_angles() > 90.0).mean():.1f}",
        "anglesrefined": f"{100.0 * (refined.largest_angles() > 90.0).mean():.1f}",
        "anglesimproved": f"{100.0 * (improved.largest_angles() > 90.0).mean():.1f}",
        "generatedlargest": f"{mesh.largest_angles().max():.1f}",
        "refinedtriangles": len(refined.triangles),
        "refinedover": int((refined.largest_angles() > MAXIMUM_ANGLE).sum()),
        "refinedlargest": f"{refined.largest_angles().max():.1f}",
        "improveangle": f"{IMPROVE_ANGLE:g}",
        "refinedoverninety": int((refined.largest_angles() > IMPROVE_ANGLE).sum()),
        "improvedoverninety": int((improved.largest_angles() > IMPROVE_ANGLE).sum()),
        "improvedboundaryover": obtuse_kinds(improved, IMPROVE_ANGLE)["boundary"],
        "improvedfixedover": obtuse_kinds(improved, IMPROVE_ANGLE)["fixed"],
        "improvedfreeover": obtuse_kinds(improved, IMPROVE_ANGLE)["free"],
        "refinedsmallest": f"{smallest_angle(refined):.1f}",
        "tradedangle": f"{TRADED_ANGLE:g}",
        "tradedoverninety": int((traded.largest_angles() > IMPROVE_ANGLE).sum()),
        "tradedfreeover": obtuse_kinds(traded, IMPROVE_ANGLE)["free"],
        "tradedsmallest": f"{smallest_angle(traded):.1f}",
        "valleyarea": f"{mesh.triangle_areas().sum() / 1e6:.2f}",
        # the merge tolerance, 1e-12 of the largest coordinate, in micrometers
        "valleytolerance": f"{1e-12 * np.abs(np.array(BOUNDARY)).max() * 1e6:.3f}",
        "boundaryspacing": f"{BOUNDARY_SPACING:,.0f}",
        "riverspacing": f"{RIVER_SPACING:,.0f}",
        "lakespacing": f"{LAKE_SPACING:,.0f}",
        "maximumarea": f"{MAXIMUM_AREA:,.0f}",
        "lakearea": f"{LAKE_AREA:,.0f}",
        "wellradius": f"{WELL_RADIUS:,.0f}",
        "wellpoints": f"{WELL_POINTS}",
        "wellarea": f"{WELL_AREA:,.0f}",
        "minimumangle": f"{MINIMUM_ANGLE:g}",
        "maximumangle": f"{MAXIMUM_ANGLE:g}",
        "wellx": f"{windows['B'][0]:,.0f}",
        "welly": f"{windows['B'][1]:,.0f}",
        **excerpt_lines(),
        "rivercells": len(stream_cells[0].cells),
        "riverlength": f"{stream_cells[0].lengths.sum():,.0f}",
        "tributarycells": len(stream_cells[1].cells),
        "tributarylength": f"{stream_cells[1].lengths.sum():,.0f}",
        "boundarycells": len(boundary_cells.cells),
        "boundarylength": f"{boundary_cells.lengths.sum():,.0f}",
        "lakewindowover": over_in(mesh, MAXIMUM_ANGLE, windows["D"]),
        "lakewindowrefinedover": over_in(refined, MAXIMUM_ANGLE, windows["D"]),
        "lakewindowrefinedoverninety": over_in(refined, IMPROVE_ANGLE, windows["D"]),
        "lakewindowimprovedover": over_in(improved, IMPROVE_ANGLE, windows["D"]),
        "lakewindow": f"{LAKE_WINDOW[2]:,.0f}",
        "wellwindow": f"{WELL_WINDOW:,.0f}",
        "riverwindow": f"{RIVER_WINDOW:,.0f}",
        "wellwindowrefinedoverninety": over_in(refined, IMPROVE_ANGLE, windows["B"]),
        "riverwindowrefinedoverninety": over_in(refined, IMPROVE_ANGLE, windows["C"]),
        "wellwindowimprovedover": over_in(improved, IMPROVE_ANGLE, windows["B"]),
        "riverwindowimprovedover": over_in(improved, IMPROVE_ANGLE, windows["C"]),
        "wellwindowover": over_in(mesh, MAXIMUM_ANGLE, windows["B"]),
        "riverwindowover": over_in(mesh, MAXIMUM_ANGLE, windows["C"]),
        "wellwindowrefinedover": over_in(refined, MAXIMUM_ANGLE, windows["B"]),
        "riverwindowrefinedover": over_in(refined, MAXIMUM_ANGLE, windows["C"]),
        "rivermouth": f"{RIVER_MOUTH_ELEVATION:g}",
        "landsurfacemax": f"{layers.top.max():.0f}",
        "ridgeheight": f"{RIDGE_HEIGHT:g}",
        "lakedepth": f"{LAKE_DEPTH:g}",
        "upperbottom": signed(UPPER_BOTTOM),
        "contourinterval": f"{CONTOUR_INTERVAL:g}",
        "claythickness": f"{CLAY_THICKNESS:g}",
        "clayedge": f"{CLAY_EDGE:,.0f}",
        "basewest": signed(BASE_WEST),
        "baseeast": signed(BASE_EAST),
        "minimumthickness": f"{MINIMUM_THICKNESS:g}",
        "passthroughcells": int((layers.idomain < 0).sum()),
        "disvcells": f"{layers.idomain.size:,}",
        "disunodes": f"{len(layers.disu.cells):,}",
        "disuconnections": f"{len(layers.disu.ja):,}",
        "clayraise": f"{CLAY_RAISE:g}",
        "revisedpassthrough": f"{int((revised.idomain < 0).sum()):,}",
        "revisednodes": f"{len(revised.disu.cells):,}",
        "screentop": signed(SCREEN_TOP),
        "screenbottom": signed(SCREEN_BOTTOM),
        # the second well's screen in each layer
        "screenupper": f"{screens[1].lengths[0]:.1f}",
        "screenclay": f"{screens[1].lengths[1]:.1f}",
        "screenlower": f"{screens[1].lengths[2]:.1f}",
        # the faces between active cells in the triangles' layers
        "trianglefaces": f"{int((triangle_layers.disu.ihc == 1).sum()) // 2:,}",
        "ghostnodes": f"{len(ghost_nodes.weights):,}",
        "hybriddistance": f"{HYBRID_DISTANCE:g}",
        "hybridfeatures": f"{len(features):,}",
        "hybridvoronoi": f"{int((kinds == 0).sum()):,}",
        "hybridbetween": f"{int((kinds == 1).sum()):,}",
        "hybridtriangles": f"{int((kinds == 2).sum()):,}",
        "hybridcells": f"{len(hybrid.cells):,}",
        "hybridghostnodes": f"{len(hybrid_ghost_nodes.weights):,}",
        "hybridobtuse": int(
            (delaunay_improved.largest_angles() > IMPROVE_ANGLE + 1e-6).sum()
        ),
        **jogged,
        **slanted,
        **boundary_nodes,
        **junction,
        **joined,
        **galleried,
        **split_values,
        **submodel_values,
        **uniform_flow_values(flow, direction_limit),
        **well_flow_values(wells, well_errors),
        **correction_cost_values(costs),
        **dipping_flow_figure(dipping),
        **dipping_fault_figure(faulted),
        **lloyd_square_figure(),
        **existing_figure(),
        "sectiony": f"{SECTION_Y:,.0f}",
        "mguversion": mgu.version()[0],
        "triangleversion": mgu.version()[1],
        "trianglerelease": mgu.version()[2],
    }
    lines = [
        f"\\newcommand{{\\{name}}}{{{value:,}}}"
        if isinstance(value, int)
        else f"\\newcommand{{\\{name}}}{{{value}}}"
        for name, value in values.items()
    ]
    (HERE / "values.tex").write_text(
        "% written by make_figures.py\n" + "\n".join(lines) + "\n"
    )
    for name, value in values.items():
        print(f"{name}: {value}")


if __name__ == "__main__":
    main()
