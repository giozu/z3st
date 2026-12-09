"""Plot the saved nominal FE101 solve without importing or running Z3ST."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import gmsh
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
import numpy as np
from scipy.spatial import cKDTree
import yaml


HERE = Path(__file__).resolve().parent
ATOL = 1e-10
COLORS = {"fuel": "#b54229", "aluminum": "#246483", "graphite": "#484359", "sm_disk": "#99612b"}
NAMES = {"fuel": "Fuel", "aluminum": "Alluminio", "graphite": "Grafite", "sm_disk": "Dischi Sm"}


def load_snapshot(folder, labels):
    root = ET.parse(folder / "fields.xdmf").getroot()
    grid = root.find("./Domain/Grid[@Name='mesh']")

    def read(item):
        filename, dataset = item.text.strip().split(":", 1)
        with h5py.File(folder / filename, "r") as stream:
            array = stream[dataset][:]
        if not np.isfinite(array).all():
            raise ValueError(f"Campo non finito in {dataset}")
        return array

    def field(name, center):
        items = root.findall(f"./Domain/Grid[@Name='{name}']/Grid/Attribute[@Center='{center}']/DataItem")
        if len(items) != 1:
            raise ValueError(f"Atteso un solo stato salvato per {name}")
        return read(items[0])

    points = read(grid.find("./Geometry/DataItem"))[:, :2]
    cells = read(grid.find("./Topology/DataItem"))
    temperature = field("Temperature", "Node").reshape(-1)
    u = field("Displacement", "Node")[:, :2]
    stress = field("Stress", "Cell").reshape(-1, 3, 3)
    if cells.shape != (len(stress), 4) or len(points) != len(u) or len(points) != len(temperature):
        raise ValueError("Campi e connettività XDMF incompatibili")
    # Match Gmsh nodes to XDMF coordinates, then identify cells by connectivity.
    # This avoids relying on the importer's cell numbering or on centroid cuts.
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(folder / "mesh.msh"))
        node_tags, xyz, _ = gmsh.model.mesh.getNodes()
        distances, point_ids = cKDTree(points).query(xyz.reshape(-1, 3)[:, :2])
        if distances.max() > ATOL or len(np.unique(point_ids)) != len(points) or len(node_tags) != len(points):
            raise ValueError("I nodi Gmsh e XDMF non coincidono uno a uno")
        node_map = dict(zip(node_tags, point_ids))

        def entities(dim, label, width, element_type):
            parts = []
            for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, labels[label]):
                types, _, nodes = gmsh.model.mesh.getElements(dim, entity)
                if list(types) != [element_type]:
                    raise ValueError(f"Tipo di elemento inatteso per {label}")
                parts.extend([node_map[tag] for tag in nodes[0]])
            return np.asarray(parts, dtype=int).reshape(-1, width)

        cell_index = {tuple(sorted(nodes)): i for i, nodes in enumerate(cells)}
        material = np.full(len(cells), "", dtype="U10")
        for name in COLORS:
            for nodes in entities(2, name, 4, 3):
                index = cell_index[tuple(sorted(nodes))]
                if material[index]:
                    raise ValueError("Cella con etichette materiale duplicate")
                material[index] = name
        if not np.all(material != ""):
            raise ValueError("Tag materiale incompleti")
        tags = {name: entities(1, name, 2, 1) for name in (
            "axis", "fuel_gap", "clad_gap", "fuel_bottom", "fuel_top",
            "tube_bottom", "tube_top", "support", "pin_top", "bonded",
        )}
    finally:
        gmsh.finalize()
    dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    vm = np.sqrt(1.5 * (dev**2).sum(axis=(1, 2)))
    return points, cells, material, tags, temperature, u, vm


def axial_trace(points, values, edges):
    nodes = np.unique(edges)
    z = points[nodes, 1]
    order = np.argsort(z)
    if len(nodes) != len(edges) + 1 or np.any(np.diff(z[order]) <= ATOL):
        raise ValueError("Il profilo assiale deve essere una catena di segmenti")
    index = nodes[order]
    expected = {tuple(sorted(pair)) for pair in zip(index[:-1], index[1:])}
    if expected != {tuple(sorted(edge)) for edge in edges}:
        raise ValueError("Profilo assiale disconnesso")
    return z[order], values[index]


def section_mean(points, u_z, edges):
    order = np.argsort(points[edges, 0], axis=1)
    nodes = np.take_along_axis(edges, order, axis=1)
    left, right = points[nodes, 0].T
    v_left, v_right = u_z[nodes].T
    width = right - left
    area = np.pi * width * (left + right)
    if np.ptp(points[nodes, 1]) > ATOL or np.any(width <= 0):
        raise ValueError("Sezione orizzontale non valida")
    integral = np.pi * width / 3 * ((2 * left + right) * v_left + (left + 2 * right) * v_right)
    return float(integral.sum() / area.sum())


def save(fig, output, name):
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"{name}.{suffix}", dpi=190, bbox_inches="tight")
    plt.close(fig)


def band(ax, planes):
    for low, high in (("sm_bottom", "fuel_bottom"), ("fuel_top", "sm_top")):
        ax.axvspan(planes[low] * 1e3, planes[high] * 1e3, color="#e2b153", alpha=0.28)
    for name in ("fuel_bottom", "fuel_top"):
        ax.axvline(planes[name] * 1e3, color="#8b7162", lw=0.8, ls=":")


def plot_maps(output, points, quads, tags, temperature, uz, vm, planes, tmax_node):
    polygons = points[quads][:, :, [1, 0]] * 1e3
    triangles = quads[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3)
    interfaces = np.concatenate([tags[key] for key in ("bonded", "fuel_bottom", "fuel_top")])
    outlines = points[interfaces][:, :, [1, 0]] * 1e3
    for name, title, values, unit, cmap in (
        ("temperature_2D", "Temperatura", temperature, "K", "inferno"),
        ("uz_2D", "Spostamento assiale", uz * 1e6, "µm", "viridis"),
        ("von_mises_2D", "Von Mises per cella", vm * 1e-6, "MPa", "magma"),
    ):
        fig, (ax, zoom) = plt.subplots(2, 1, figsize=(11, 5.9), layout="constrained")
        for panel in (ax, zoom):
            if name == "von_mises_2D":
                image = PolyCollection(polygons, array=values, cmap=cmap, edgecolors="none")
                panel.add_collection(image)
            else:
                image = panel.tripcolor(points[:, 1] * 1e3, points[:, 0] * 1e3, triangles,
                                        values, cmap=cmap, shading="gouraud")
            panel.add_collection(LineCollection(outlines, colors="#9ca4ad", linewidths=0.55))
            for key in ("cap_bottom", "stack_bottom", "stack_top", "cap_top"):
                panel.axvline(planes[key] * 1e3, color="#647485", lw=0.55, ls=":")
            panel.set_ylim(-0.2, 19.1)
            panel.set_ylabel("r (mm)")
            panel.set_xlabel("z (mm)")
        ax.set_xlim(planes["pin_bottom"] * 1e3 - 4, planes["pin_top"] * 1e3 + 4)
        zoom.set_xlim(-14, 24)
        zoom.set_title("Dettaglio inferiore · grafite, disco Sm (−1,3…0 mm), fuel e tubo", loc="left")
        if name == "temperature_2D":
            ax.scatter(points[tmax_node, 1] * 1e3, points[tmax_node, 0] * 1e3, marker="*", color="white",
                       edgecolor="#384858", s=70, clip_on=False, zorder=5)
        for z, text in ((-134, "Perno"), (-68, "Grafite"), (178, "Fuel attivo"),
                        (404, "Grafite"), (505, "Perno")):
            ax.text(z, 1.02, text, transform=ax.get_xaxis_transform(), ha="center", fontsize=9)
        fig.suptitle(f"{title} · FE101 nominale", x=0.02, ha="left", fontsize=15)
        fig.colorbar(image, ax=[ax, zoom], label=unit, pad=0.02)
        fig.text(0.01, -0.035, "Scala radiale amplificata. Il tubo delimita la pila; i tratti puntinati marcano le chiusure.",
                 fontsize=9)
        save(fig, output, name)


def process(folder, output):
    case = HERE.parent
    geometry = yaml.safe_load((case / "geometry.yaml").read_text())
    inputs = yaml.safe_load((case / "input.yaml").read_text())
    saved = json.loads((folder / "results.json").read_text())
    if saved["variant"] != "full" or not saved["converged"] or saved["cell_count"] != 1942:
        raise ValueError("Selezionare lo stato full nominale verificato")
    r, z = (0, 1)
    pts, cells, mats, tags, temp, u, vm = load_snapshot(folder, geometry["labels"])
    planes = geometry["axial_planes_m"]
    length = geometry["Lz"]
    rf, ri, ro = (geometry[key] for key in ("outer_radius_1", "inner_radius_2", "outer_radius_2"))
    # Sort each quadrilateral cyclically for plotting and surface extraction.
    xy = pts[cells]
    relative = xy - xy.mean(axis=1, keepdims=True)
    order = np.argsort(np.arctan2(relative[:, :, z], relative[:, :, r]), axis=1)
    quads = np.take_along_axis(cells, order, axis=1)
    edges = np.sort(np.stack([quads, np.roll(quads, -1, axis=1)], axis=2).reshape(-1, 2), axis=1)
    exterior, counts = np.unique(edges, axis=0, return_counts=True)
    exterior = exterior[counts == 1]

    def in_active(edges):
        zz = pts[edges, z]
        return edges[(zz.min(axis=1) >= -ATOL) & (zz.max(axis=1) <= length + ATOL)]

    outer = exterior[np.all(np.isclose(pts[exterior, r], ro, atol=ATOL, rtol=0), axis=1)]
    traces = {
        "Asse fuel": in_active(tags["axis"]),
        "Superficie fuel": tags["fuel_gap"],
        "Tubo interno": tags["clad_gap"],
        "Tubo esterno": in_active(outer),
    }
    active = {name: axial_trace(pts, np.column_stack([temp, u]), edge) for name, edge in traces.items()}
    for zz, _ in active.values():
        np.testing.assert_allclose(zz[[0, -1]], [0, length], rtol=0, atol=ATOL)
    z_f, fuel = active["Superficie fuel"]
    z_c, clad = active["Tubo interno"]
    np.testing.assert_allclose(z_f, z_c, rtol=0, atol=ATOL)
    gap = ri - rf + clad[:, 1] - fuel[:, 1]
    i_min = int(np.argmin(gap))
    gap_mean = np.trapezoid(gap, z_f) / length
    tmax = int(np.argmax(temp))
    t_materials = sorted(set(mats[np.any(cells == tmax, axis=1)]))
    np.testing.assert_allclose(temp[tmax], saved["Tmax_K"], rtol=0, atol=1e-8)
    np.testing.assert_allclose(gap.min(), saved["minimum_deformed_gap_m"], rtol=0, atol=1e-11)
    q = inputs["lhr_W_m"] / (np.pi * rf**2)
    np.testing.assert_allclose(q * np.pi * rf**2 * length, saved["power_by_material_W"]["fuel"], rtol=1e-9)
    for name in COLORS:
        np.testing.assert_allclose(vm[mats == name].max(), saved["materials"][name]["von_mises_cell_max_Pa"], rtol=1e-9)
    sections = {}
    for name, (bottom, top) in {"fuel": ("fuel_bottom", "fuel_top"),
                                "cladding": ("tube_bottom", "tube_top"),
                                "assembly": ("support", "pin_top")}.items():
        means = [section_mean(pts, u[:, 1], tags[tag]) for tag in (bottom, top)]
        sections[name] = {"bottom_m": means[0], "top_m": means[1], "delta_m": means[1] - means[0]}
        np.testing.assert_allclose(sections[name]["delta_m"], saved["sections"][name]["delta_length_m"],
                                   rtol=0, atol=1e-11)

    plt.rcParams.update({
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.18, "legend.frameon": False,
        "pdf.fonttype": 42,
    })
    colors = ("#aa3d2c", "#e18133", "#27668d", "#527761")
    fig, (ax, source) = plt.subplots(2, 1, sharex=True, figsize=(8.8, 5.8),
                                     height_ratios=(3, 1), layout="constrained")
    for (name, (zz, values)), color in zip(active.items(), colors):
        ax.plot(zz * 1e3, values[:, 0], label=name, color=color, lw=2)
    ax.scatter(pts[tmax, z] * 1e3, temp[tmax], color=colors[0], zorder=5, s=22)
    ax.annotate(f"Tmax {temp[tmax]:.2f} K", (pts[tmax, z] * 1e3, temp[tmax]),
                xytext=(12, -16), textcoords="offset points")
    ax.set(title="Temperatura assiale nel tratto attivo", ylabel="Temperatura (K)")
    ax.legend(ncol=2, loc="center", bbox_to_anchor=(0.5, 0.53))
    tube_zoom = ax.inset_axes([0.33, 0.07, 0.34, 0.21])
    for name, color in zip(("Tubo interno", "Tubo esterno"), colors[2:]):
        zz, values = active[name]
        tube_zoom.plot(zz * 1e3, values[:, 0], color=color, lw=1.5)
    tube_zoom.set(ylim=(299.98, 300.30), xticks=[], yticks=[300, 300.25])
    tube_zoom.tick_params(labelsize=8)
    tube_zoom.set_title("Dettaglio tubo (K)", fontsize=8)
    source.plot([0, length * 1e3], [q / 1e6] * 2, color="#484359", lw=2)
    source.set(xlabel="z dal fondo del fuel attivo (mm)", ylabel="q‴ (MW/m³)", ylim=(0, 1.35 * q / 1e6))
    source.text(0.5, 0.16, f"Sorgente uniforme nel fuel attivo · {inputs['lhr_W_m']:.0f} W/m",
                ha="center",
                transform=source.transAxes)
    for panel in (ax, source):
        band(panel, planes)
    save(fig, output, "axial_temperature_profiles")

    fig, ax = plt.subplots(figsize=(8.8, 3.9), layout="constrained")
    ax.plot(z_f * 1e3, gap * 1e6, color=colors[2], lw=2)
    ax.axhline(gap_mean * 1e6, color="#65707a", ls="--", label=f"Media assiale {gap_mean * 1e6:.3f} µm")
    ax.scatter(z_f[i_min] * 1e3, gap[i_min] * 1e6, color=colors[0], zorder=5,
               label=f"Minimo {gap[i_min] * 1e6:.3f} µm a z = {z_f[i_min] * 1e3:.2f} mm")
    i_max = int(np.argmax(gap))
    ax.scatter(z_f[i_max] * 1e3, gap[i_max] * 1e6, color=colors[2], facecolors="none",
               zorder=5, label=f"Massimo {gap[i_max] * 1e6:.3f} µm")
    band(ax, planes)
    ax.set(title="Gap radiale ricostruito dalle superfici deformate",
           xlabel="z dal fondo del fuel attivo (mm)", ylabel="Gap (µm)")
    ax.legend(loc="upper center")
    save(fig, output, "axial_gap_profile")

    fig, (ax, delta) = plt.subplots(2, 1, figsize=(8.8, 6), layout="constrained",
                                     height_ratios=(2, 1))
    for label, edge, color, style in (
        ("Asse dell’assieme", tags["axis"], colors[2], "-"),
        ("Asse del fuel attivo", traces["Asse fuel"], colors[0], "--"),
        ("Superficie esterna del tubo", outer, colors[3], "-."),
    ):
        zz, values = axial_trace(pts, u[:, 1], edge)
        ax.plot(zz * 1e3, values * 1e6, label=label, color=color, ls=style, lw=2)
    band(ax, planes)
    ax.set(title="Spostamento assiale lungo le linee di riferimento",
           ylabel="u_z (µm)", xlabel="z dal fondo del fuel attivo (mm)")
    ax.legend(loc="upper left")
    for row, (name, label, color) in enumerate(zip(
        sections, ("Fuel", "Tubo", "Assieme"), (colors[0], colors[3], colors[2])
    )):
        item = sections[name]
        lo, hi = item["bottom_m"] * 1e6, item["top_m"] * 1e6
        delta.plot([lo, hi], [row, row], color=color, lw=2, marker="o")
        delta.annotate(f"ΔL = {hi - lo:.2f} µm", (hi, row), xytext=(8, 0),
                       textcoords="offset points", va="center")
    delta.set(title="ΔL dalle medie di sezione al fondo e in sommità",
              xlabel="Media di u_z pesata con 2πr (µm)", xlim=(-8, 335), ylim=(-0.5, 2.5))
    delta.set_yticks(range(3), ["Fuel", "Tubo", "Assieme"])
    save(fig, output, "axial_displacement_profiles")

    zz = pts[quads, z]
    slab = np.round(np.column_stack([zz.min(axis=1), zz.max(axis=1)]), 10)
    active_planes = np.round(z_f, 10)
    inner = (active_planes[1] * 1e3, active_planes[-2] * 1e3)
    fig, (whole, central) = plt.subplots(2, 1, figsize=(9, 6.4), layout="constrained")
    for panel in (whole, central):
        for name, color in COLORS.items():
            spans = np.unique(slab[mats == name], axis=0)
            segments = []
            for lo, hi in spans:
                if panel is central and (lo * 1e3 < inner[0] or hi * 1e3 > inner[1]):
                    continue
                chosen = (mats == name) & (slab[:, 0] == lo) & (slab[:, 1] == hi)
                value = vm[chosen].max() * 1e-6
                segments.append([(lo * 1e3, value), (hi * 1e3, value)])
            if segments:
                panel.add_collection(LineCollection(segments, colors=color, label=NAMES[name], lw=2))
                if panel is whole:
                    peak = max(segments, key=lambda span: span[0][1])
                    panel.scatter(np.mean([point[0] for point in peak]), peak[0][1],
                                  color=color, s=12, zorder=4)
        panel.autoscale()
        panel.set_ylabel("Von Mises max (MPa)")
        panel.legend(loc="upper center" if panel is whole else "center", ncol=4)
    band(whole, planes)
    for lo, hi in ((planes["sm_bottom"] * 1e3, inner[0]), (inner[1], planes["sm_top"] * 1e3)):
        whole.axvspan(lo, hi, color="#e2b153", alpha=0.25, zorder=-1)
    whole.set_title("Assieme completo · bande ambra presso le interfacce terminali")
    central.set(title="Interno attivo · esclusa una fila di celle a ogni estremità",
                xlabel="z dal fondo del fuel attivo (mm)", xlim=inner)
    save(fig, output, "axial_von_mises_profile")

    plot_maps(output, pts, quads, tags, temp, u[:, 1], vm, planes, tmax)
    summary = {
        "Tmax": {"K": float(temp[tmax]), "materials": t_materials,
                 "z_m": float(pts[tmax, z]), "r_m": float(pts[tmax, r])},
        "temperatures_K": {name: values[[0, len(values) // 2, -1], 0].tolist()
                           for name, (_, values) in active.items()},
        "source_W_m3": float(q),
        "gap": {"minimum_m": float(gap[i_min]), "minimum_z_m": float(z_f[i_min]),
                "mean_m": float(gap_mean), "maximum_m": float(gap.max()),
                "maximum_z_m": float(z_f[i_max])},
        "sections": sections,
    }
    (output / "profile_metrics.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path, help="directory with fields.xdmf, mesh.msh and results.json")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    process(args.snapshot, args.output)


if __name__ == "__main__":
    main()
