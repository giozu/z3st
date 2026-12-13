# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""Figure of the domain of a case: the mesh, the materials and the boundary
regions, each with the conditions that boundary_conditions.yaml sets on it.

    from z3st.utils.case_figures import domain_figure
    domain_figure(CASE_DIR)          # writes output/domain.png

domain_figure reads mesh.msh, geometry.yaml and boundary_conditions.yaml of the
case. comparison_figure plots reference curves against computed values.
field_figure draws a field of the output file in colour on the mesh.
A 2D mesh is drawn with matplotlib, a 3D mesh with pyvista.
"""

import functools
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection, PolyCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from z3st.utils.non_regression import load_yaml  # noqa: E402
from z3st.utils.plotstyle import OKABE_ITO  # noqa: E402

def _not_fatal(function):
    """A figure that cannot be drawn (no off-screen rendering, no gmsh module)
    is reported and skipped: the calling non-regression script goes on to its
    verdict."""
    @functools.wraps(function)
    def wrapper(*args, **kwargs):
        try:
            return function(*args, **kwargs)
        except Exception as error:  # noqa: BLE001
            print(f"[figure] {function.__name__} skipped: {type(error).__name__}: {error}")
            return None
    return wrapper


MATERIAL_COLOURS = ["#cfe3f3", "#f6dcc4", "#d3ecd9", "#eee3b0"]
REGION_COLOURS = [OKABE_ITO[i] for i in (1, 0, 2, 3, 4, 5)]
NO_CONDITION = "#9a9a9a"


CELL_TYPES = {(1, 2): "line", (2, 3): "triangle", (2, 4): "quad"}


def _read_msh(path):
    """Read mesh.msh with the Gmsh API. Return (points, cells, tags, names, is_3d):
    cells maps "line", "triangle" and "quad" to the corner-node connectivity
    of the elements that belong to a physical group, tags to their group tag,
    names maps (dimension, tag) to the name of the physical group."""
    import gmsh

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(path)
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    index = np.zeros(int(node_tags.max()) + 1, dtype=int)
    index[node_tags.astype(int)] = np.arange(len(node_tags))
    cells, tags, names, is_3d = {}, {}, {}, False
    for dim, group in gmsh.model.getPhysicalGroups():
        is_3d = is_3d or dim == 3
        names[(dim, group)] = gmsh.model.getPhysicalName(dim, group)
        for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, group):
            types, _, nodes = gmsh.model.mesh.getElements(dim, int(entity))
            for element_type, element_nodes in zip(types, nodes):
                _, _, _, n_nodes, _, n_corners = gmsh.model.mesh.getElementProperties(element_type)
                name = CELL_TYPES.get((dim, n_corners))
                if name is None:
                    continue
                conn = index[element_nodes.astype(int)].reshape(-1, n_nodes)[:, :n_corners]
                cells.setdefault(name, []).append(conn)
                tags.setdefault(name, []).append(np.full(len(conn), group))
    gmsh.finalize()
    cells = {name: np.vstack(blocks) for name, blocks in cells.items()}
    tags = {name: np.concatenate(blocks) for name, blocks in tags.items()}
    return coords.reshape(-1, 3), cells, tags, names, is_3d


def _conditions(case_dir):
    """Map region name -> list of texts, one per condition set on the region."""
    out = {}
    bcs = load_yaml(case_dir, "boundary_conditions.yaml") or {}
    for physics, per_material in bcs.items():
        for bc_list in (per_material or {}).values():
            for bc in bc_list or []:
                values = ", ".join(
                    f"{key} = {value}" for key, value in bc.items() if key not in ("region", "type")
                )
                text = f"{physics} {bc['type']}" + (f", {values}" if values else "")
                out.setdefault(bc["region"], []).append(text)
    return out


def _legend_entries(names, conditions):
    """Region name -> (colour, legend text). Regions without a condition are
    grey and share one legend text."""
    entries, used = {}, 0
    free = ", ".join(n for n in names if n not in conditions) + ": no condition"
    for name in names:
        if name in conditions:
            colour = REGION_COLOURS[used % len(REGION_COLOURS)]
            used += 1
            entries[name] = (colour, f"{name}: " + "; ".join(conditions[name]))
        else:
            entries[name] = (NO_CONDITION, free)
    return entries


@_not_fatal
def domain_figure(case_dir, filename="domain.png"):
    """Write output/<filename> for the case in case_dir and return its path."""
    geom = load_yaml(case_dir, "geometry.yaml")
    points, cells, tags, names, is_3d = _read_msh(os.path.join(case_dir, "mesh.msh"))
    # A tag may be used by a boundary and by a material (geometry.yaml of
    # regression/pwr_rod_2D), so the names are taken per dimension from the
    # physical groups of the mesh, and from geometry.yaml for an unnamed group.
    labels = {int(tag): name for name, tag in geom["labels"].items()}
    boundary_dim = 2 if is_3d else 1
    boundary_of = {t: n or labels.get(t, str(t)) for (d, t), n in names.items() if d == boundary_dim}
    material_of = {t: n or labels.get(t, str(t)) for (d, t), n in names.items() if d == boundary_dim + 1}
    conditions = _conditions(case_dir)
    out = os.path.join(case_dir, "output", filename)
    os.makedirs(os.path.dirname(out), exist_ok=True)

    if is_3d:
        _domain_3d(points, cells, tags, boundary_of, conditions, out)
    else:
        axes = ("r (m)", "z (m)") if geom.get("geometry_type") == "cyl" else ("x (m)", "y (m)")
        _domain_2d(points, cells, tags, boundary_of, material_of, conditions, axes, out)
    print(f"[figure] {os.path.relpath(out, case_dir)}")
    return out


def _domain_2d(points, cells, tags, name_of, material_of, conditions, axes, out):
    pts = points[:, :2]
    span = pts.max(axis=0) - pts.min(axis=0)
    regions = [name_of[t] for t in sorted(set(tags.get("line", []))) if t in name_of]
    entries = _legend_entries(regions, conditions)

    width = 9.0
    height = min(max(width * span[1] / span[0], 1.2), 7.0)
    fig, ax = plt.subplots(figsize=(width, height + 1.0))

    handles = []
    materials = sorted({t for ct in ("quad", "triangle") for t in tags.get(ct, [])})
    for i, tag in enumerate(materials):
        colour = MATERIAL_COLOURS[i % len(MATERIAL_COLOURS)]
        for ct in ("quad", "triangle"):
            if ct in cells:
                ax.add_collection(PolyCollection(pts[cells[ct][tags[ct] == tag]], facecolors=colour,
                                                 edgecolors="#3a3a3a", linewidths=0.4))
        handles.append(Patch(facecolor=colour, edgecolor="#3a3a3a",
                             label=f"material {material_of.get(tag, tag)}"))

    for name, (colour, text) in entries.items():
        tag = next(t for t, n in name_of.items() if n == name)
        segments = pts[cells["line"][tags["line"] == tag]]
        lw = 1.5 if colour == NO_CONDITION else 4.0
        ax.add_collection(LineCollection(segments, colors=colour, linewidths=lw, capstyle="butt"))
        if text not in [h.get_label() for h in handles]:
            handles.append(Line2D([], [], color=colour, lw=lw, marker="", linestyle="-", label=text))

    margin = 0.03 * span.max()
    ax.set_xlim(pts[:, 0].min() - margin, pts[:, 0].max() + margin)
    ax.set_ylim(pts[:, 1].min() - margin, pts[:, 1].max() + margin)
    ax.set_aspect("equal")
    ax.set_xlabel(axes[0])
    ax.set_ylabel(axes[1])
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=1,
               frameon=False, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)


def _domain_3d(points, cells, tags, name_of, conditions, out):
    import pyvista as pv

    pv.OFF_SCREEN = True
    face_type = "quad" if "quad" in cells else "triangle"
    n_nodes, vtk_type = (4, pv.CellType.QUAD) if face_type == "quad" else (3, pv.CellType.TRIANGLE)
    regions = [name_of[t] for t in sorted(set(tags[face_type])) if t in name_of]
    entries = _legend_entries(regions, conditions)

    pl = pv.Plotter(off_screen=True, window_size=(1500, 800))
    pl.set_background("white")
    legend = []
    for name, (colour, text) in entries.items():
        tag = next(t for t, n in name_of.items() if n == name)
        faces = cells[face_type][tags[face_type] == tag]
        surf = pv.UnstructuredGrid(
            np.hstack([np.full((len(faces), 1), n_nodes), faces]).ravel(),
            np.full(len(faces), vtk_type), points)
        shown = "#e6e6e6" if colour == NO_CONDITION else colour
        pl.add_mesh(surf, color=shown, lighting=False, show_edges=True,
                    edge_color="#3a3a3a", line_width=0.6)
        if [text, colour] not in legend:
            legend.append([text, colour])
    pl.add_legend(legend, bcolor="white", border=False, size=(0.55, 0.05 * len(legend) + 0.05),
                  loc="upper left", face="rectangle")
    pl.add_axes(color="black")
    pl.view_isometric()
    pl.reset_camera()
    pl.screenshot(out, return_img=False)
    pl.close()


@_not_fatal
def comparison_figure(case_dir, filename, xlabel, ylabel, lines=(), points=(), decorate=None):
    """Write output/<filename>: reference curves against computed values.

    lines and points are lists of (x, y, label). A line is drawn continuous
    and without markers, a set of points with markers only. The first line
    is black; pass label None to leave an entry out of the legend.
    decorate(ax), if given, is called before the legend is drawn.
    """
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    line_styles = ["-", "--", ":", "-."]
    for i, (x, y, label) in enumerate(lines):
        ax.plot(x, y, linestyle=line_styles[i % 4], marker="", lw=1.8,
                color="#000000" if i == 0 else "#6a6a6a", label=label)
    for i, (x, y, label) in enumerate(points):
        ax.plot(x, y, linestyle="none", marker="os^Dv"[i % 5], ms=4.5,
                color=OKABE_ITO[i % len(OKABE_ITO)], label=label)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if decorate is not None:
        decorate(ax)
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    out = os.path.join(case_dir, "output", filename)
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"[figure] {os.path.relpath(out, case_dir)}")
    return out


@_not_fatal
def field_figure(case_dir, filename, values, label, vtu=None, warp=0.0, titles=None,
                 axes=("x (m)", "y (m)"), cmap="viridis"):
    """Write output/<filename>: a field drawn in colour on the mesh.

    values is the name of a scalar point field of the output file, or a
    function that takes the pyvista grid and returns one value per node
    (per node or per cell on a 3D mesh). vtu is the output file, by default
    output/fields.vtu, or a list of files, drawn one below the other with
    the same colour scale and the texts of titles. warp multiplies the
    displacement added to the coordinates; 0 draws the undeformed mesh.
    """
    import pyvista as pv

    files = vtu if isinstance(vtu, (list, tuple)) else [vtu or os.path.join(case_dir, "output", "fields.vtu")]
    grids = [pv.read(f) for f in files]
    data = [np.asarray(values(g) if callable(values) else g.point_data[values]) for g in grids]
    vmin, vmax = min(d.min() for d in data), max(d.max() for d in data)
    out = os.path.join(case_dir, "output", filename)

    if grids[0].get_cell(0).dimension == 3:
        _field_3d(grids[0], data[0], label, warp, cmap, out)
    else:
        span = np.ptp(grids[0].points[:, :2], axis=0)
        height = min(max(9.0 * span[1] / span[0], 1.0), 6.0)
        fig, axs = plt.subplots(len(grids), 1, figsize=(9.0, len(grids) * (height + 0.9) + 1.0),
                                squeeze=False, layout="constrained")
        for i, (ax, grid, d) in enumerate(zip(axs[:, 0], grids, data)):
            pts = np.array(grid.points[:, :2])
            if warp:
                pts = pts + warp * np.asarray(grid.point_data["Displacement"])[:, :2]
            for conn in grid.cells_dict.values():
                n = 3 if conn.shape[1] in (3, 6) else 4
                corners = conn[:, :n]
                tris = corners if n == 3 else np.vstack([corners[:, [0, 1, 2]], corners[:, [0, 2, 3]]])
                mappable = ax.tripcolor(pts[:, 0], pts[:, 1], tris, d, shading="gouraud",
                                        vmin=vmin, vmax=vmax, cmap=cmap)
                ax.add_collection(PolyCollection(pts[corners], facecolors="none",
                                                 edgecolors="#2a2a2a", linewidths=0.25))
            ax.set_aspect("equal")
            ax.set_ylabel(axes[1])
            if titles:
                ax.text(0.0, 1.03, titles[i], transform=ax.transAxes, fontsize=11)
        axs[-1, 0].set_xlabel(axes[0])
        fig.colorbar(mappable, ax=axs[:, 0].tolist(), orientation="horizontal", label=label,
                     shrink=0.7, aspect=40)
        fig.savefig(out, dpi=130)
        plt.close(fig)
    print(f"[figure] {os.path.relpath(out, case_dir)}")
    return out


def _field_3d(grid, values, label, warp, cmap, out):
    import pyvista as pv

    pv.OFF_SCREEN = True
    grid[label] = values
    pl = pv.Plotter(off_screen=True, window_size=(1500, 700))
    pl.set_background("white")
    if warp:
        pl.add_mesh(grid.extract_feature_edges(), color="#7a7a7a", line_width=1.0)
        grid = grid.warp_by_vector("Displacement", factor=warp)
    pl.add_mesh(grid, scalars=label, cmap=cmap, lighting=False, show_edges=True,
                edge_color="#2a2a2a", line_width=0.5,
                scalar_bar_args={"title": label, "color": "black", "vertical": False,
                                 "position_x": 0.2, "position_y": 0.04, "width": 0.6,
                                 "height": 0.07, "title_font_size": 20, "label_font_size": 16})
    pl.add_axes(color="black")
    pl.view_isometric()
    pl.reset_camera()
    pl.camera.zoom(1.5)
    pl.screenshot(out, return_img=False)
    pl.close()
