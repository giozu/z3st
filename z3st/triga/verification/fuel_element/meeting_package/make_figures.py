"""Replot verified snapshots and metrics without assembling or solving a model."""

import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
import numpy as np


HERE = Path(__file__).resolve().parent
CASES = HERE.parent
REGRESSION = HERE.parents[2] / "regression"
OUT = HERE / "figures"
COLORS = ("#245b76", "#ae4d35", "#56805d")
TITLES = {
    "fe101": "FE101 · depletion a 3500 h · swelling ON",
    "fe103": "FE103 B1 · screening statico 2013 · swelling OFF",
}


def read(path):
    return json.loads((CASES / path).read_text())


def export(fig, name):
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{suffix}", dpi=190)
    plt.close(fig)


def maps(kind, points, quads, fields, length):
    z_r = points[:, ::-1] * 1e3
    relative = z_r[quads] - z_r[quads].mean(axis=1, keepdims=True)
    order = np.argsort(np.arctan2(relative[:, :, 1], relative[:, :, 0]), axis=1)
    quads = np.take_along_axis(quads, order, axis=1)
    edges = np.sort(np.stack((quads, np.roll(quads, -1, axis=1)), axis=2).reshape(-1, 2), axis=1)
    unique_edges, counts = np.unique(edges, axis=0, return_counts=True)
    outlines = z_r[unique_edges[counts == 1]]
    triangles = quads[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3)
    fig, panels = plt.subplots(len(fields), 1, figsize=(10, 1.8 * len(fields) + 0.6),
                               sharex=True, layout="constrained")
    fig.suptitle(TITLES[kind], x=0.01, ha="left", fontsize=15)
    for ax, (title, array, colormap, location) in zip(panels, fields):
        if location == "node":
            artist = ax.tripcolor(*z_r.T, triangles, array, shading="gouraud", cmap=colormap)
        else:
            # Passive solids are grey. Mask exact zeros for display only.
            values = np.ma.masked_equal(array, 0)
            palette = matplotlib.colormaps[colormap].with_extremes(bad="#dce0e2")
            artist = PolyCollection(z_r[quads], array=values, cmap=palette, edgecolors="none")
            ax.add_collection(artist)
        ax.add_collection(LineCollection(outlines, colors="#89969c", lw=0.45))
        ax.set(xlim=(z_r[:, 0].min() - 3, z_r[:, 0].max() + 3),
               ylim=(-0.1, 19.2), ylabel="r (mm)")
        ax.set_title(title, loc="left", fontsize=11)
        for plane in (0, length):
            ax.axvline(plane, color="#667078", lw=0.7, ls=":")
        fig.colorbar(artist, ax=ax, pad=0.015, aspect=17)
    panels[-1].set_xlabel("z dal fondo del fuel attivo (mm) · scala radiale amplificata")
    export(fig, f"{kind}_maps")


def fe101():
    base = REGRESSION / "fe101/fe101_full_2D_reference"
    with h5py.File(base / "fields/fields.h5", "r") as h:
        def field(name):
            state, = h["Function"][name].values()
            return state[:].ravel()
        q = field("qdot_native_OpenMC_W_m3")
        fima = field("FIMA_native_OpenMC")
        temp = field("Temperature")
        results = json.loads((base / "reference_results.json").read_text())["reference"]["full"]
        np.testing.assert_allclose([temp.max(), fima.max()], [results["Tmax_K"], results["coupling"]["FIMA_max"]])
        maps("fe101", h["Mesh/mesh/geometry"][:, :2], h["Mesh/mesh/topology"][:],
             [("q‴ nativo (MW/m³)", q * 1e-6, "viridis", "cell"),
              ("FIMA nativa (×10⁻⁶)", fima * 1e6, "cividis", "cell"),
              ("Temperatura (K)", temp, "inferno", "node")], 355.6)
    p = json.loads((base / "reference_profiles.json").read_text())["full"]
    profiles("fe101", (p["active_z_m"], p["gap_m"]), (
        ("Asse assieme", p["assembly_z_m"], p["assembly_uz_m"], "-"),
        ("Asse fuel attivo", p["active_z_m"], p["fuel_axis_uz_m"], "--"),
        ("Tubo esterno", p["tube_z_m"], p["tube_uz_m"], ":"),
    ), 355.6)


def fe103():
    results = REGRESSION / "fe103/fe103_full_2D_static/results.json"
    b = json.loads(results.read_text())["runs"]["nominal"]["B"]
    with np.load(HERE / "data/fe103_B_maps.npz") as data:
        np.testing.assert_allclose([data["T_K"].max(), data["q_W_m3"].max()],
                                   [b["Tmax_K"], b["q_fuel_W_m3"]["max"]], rtol=1e-12)
        maps("fe103", data["points_m"], data["quads"],
             [("q‴ nativo 3×10 (MW/m³)", data["q_W_m3"] * 1e-6, "viridis", "cell"),
              ("Temperatura (K)", data["T_K"], "inferno", "node")], 381)
    p = b["profiles"]
    profiles("fe103", p["gap"], (
        ("Asse: perno inferiore, pila interna e Zr", *p["uz"]["assembly_axis"], "-"),
        ("Asse: chiusura e perno superiori", *p["uz"]["upper_axis"], "-."),
        ("Fuel esterno", *p["uz"]["fuel_outer"], "--"),
        ("Tubo esterno", *p["uz"]["clad_outer"], ":"),
    ), 381)

    sweep = read("fe103_full_2D_swelling/results.json")["uniform"]
    fima = np.array([a["input"]["FIMA_prescribed"] for a in sweep]) * 1e6
    gmin = np.array([a["gap"]["minimum_m"] for a in sweep]) * 1e6
    delta = np.array([a["delta_length_m"]["fuel"] for a in sweep]) * 1e3
    fig, panels = plt.subplots(1, 2, figsize=(9.2, 3.8), layout="constrained")
    fig.suptitle("FE103 · sensitivity numerica con FIMA uniforme prescritta", x=0.01, ha="left", fontsize=14)
    for ax, values, label, color in zip(panels, (gmin, delta),
                                        ("Gap minimo (µm)", "ΔL fuel (mm)"), COLORS):
        ax.plot(fima, values, marker="o", color=color, lw=1.8)
        ax.set(xlabel="FIMA prescritta (×10⁻⁶)", ylabel=label)
        ax.grid(alpha=0.18)
    export(fig, "fe103_uniform_fima_sensitivity")


def profiles(kind, gap, uz, length):
    fig, (ax, motion) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    fig.suptitle(TITLES[kind], x=0.01, ha="left", fontsize=14)
    z, g = (np.array(gap[0]) * 1e3, np.array(gap[1]) * 1e6)
    i = g.argmin()
    ax.plot(z, g, color=COLORS[0], lw=1.8)
    ax.scatter(z[i], g[i], color=COLORS[1], zorder=5, label=f"Minimo {g[i]:.2f} µm a z = {z[i]:.2f} mm")
    ax.set_ylabel("Gap radiale (µm)")
    ax.legend(loc="upper center", frameon=False, fontsize=9)
    for label, z_line, u, style in uz:
        color = { "-": COLORS[0], "--": COLORS[1], ":": COLORS[2], "-.": "#725d87" }[style]
        motion.plot(np.asarray(z_line) * 1e3, np.asarray(u) * 1e6, label=label,
                    color=color, ls=style, lw=1.8)
    motion.set_ylabel("Spostamento assiale (µm)")
    for edge in (0, length):
        motion.axvline(edge, ls=":", lw=0.7, color="#667078")
    motion.legend(frameon=False, fontsize=8)
    for panel in (ax, motion):
        panel.set_xlabel("z dal fondo del fuel attivo (mm)")
        panel.grid(alpha=0.18)
    export(fig, f"{kind}_profiles")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "font.size": 10, "pdf.fonttype": 42})
    fe101()
    fe103()
