"""Generate comparable FE103 maps and axial traces from the saved solves."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import Normalize
import numpy as np


LABELS = {"A": "A · uniforme", "B": "B · OpenMC 3×10"}
COLORS = {"A": "#4c5f70", "B": "#a84232"}


def save(fig, out, stem):
    for suffix in ("png", "pdf"):
        fig.savefig(out / f"{stem}.{suffix}", dpi=190)
    plt.close(fig)


def mesh_lines(points, quads, material):
    sides = np.sort(np.stack((quads, np.roll(quads, -1, axis=1)), axis=2).reshape(-1, 2), axis=1)
    edges, inverse = np.unique(sides, axis=0, return_inverse=True)
    lo = np.full(len(edges), material.max() + 1)
    hi = np.full(len(edges), -1)
    np.minimum.at(lo, inverse, np.repeat(material, 4))
    np.maximum.at(hi, inverse, np.repeat(material, 4))
    exterior = np.bincount(inverse) == 1
    return points[edges[exterior | (lo != hi)]]


def plot_map(cases, out, field, title, unit, scale, cmap):
    vmin = min(case[field].min() for case in cases.values()) * scale
    vmax = max(case[field].max() for case in cases.values()) * scale
    norm = Normalize(vmin, vmax)
    fig, panels = plt.subplots(2, 1, figsize=(10.5, 5), sharex=True, layout="constrained")
    for ax, (name, data) in zip(panels, cases.items()):
        points = data["points_m"][:, ::-1] * 1e3  # (z, r)
        cells = data["quads"]
        relative = points[cells] - points[cells].mean(axis=1, keepdims=True)
        order = np.argsort(np.arctan2(relative[:, :, 1], relative[:, :, 0]), axis=1)
        quads = np.take_along_axis(cells, order, axis=1)
        if field in ("T_K", "uz_m"):
            triangles = quads[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3)
            artist = ax.tripcolor(*points.T, triangles, data[field] * scale, shading="gouraud",
                                  norm=norm, cmap=cmap)
        else:
            artist = PolyCollection(points[quads], array=data[field] * scale, edgecolors="none",
                                    norm=norm, cmap=cmap)
            ax.add_collection(artist)
        outlines = mesh_lines(points, quads, data["material"])
        ax.add_collection(LineCollection(outlines, colors="#7e8d95", lw=0.45))
        ax.set(xlim=(points[:, 0].min() - 3, points[:, 0].max() + 3),
               ylim=(-0.2, 19.2), ylabel="r (mm)", title=LABELS[name])
        for z in (0, 381):
            ax.axvline(z, color="#76818b", ls=":", lw=0.7)
    panels[-1].set_xlabel("z dal fondo del fuel attivo (mm) · scala radiale amplificata")
    fig.suptitle(f"{title} · FE103 B1 · mesh nominale")
    fig.colorbar(artist, ax=panels, label=unit, pad=0.02)
    save(fig, out, f"{field}_rz")


def plot_profiles(cases, out):
    fig, (temp, gap) = plt.subplots(2, 1, figsize=(8.8, 6), sharex=True, layout="constrained")
    linestyles = {"fuel_inner": "-", "fuel_outer": "--", "clad_inner": "-.", "clad_outer": ":"}
    names = {"fuel_inner": "fuel interno", "fuel_outer": "fuel esterno",
             "clad_inner": "clad interno", "clad_outer": "clad esterno"}
    for case, values in cases.items():
        color = COLORS[case]
        for name, ls in linestyles.items():
            z, t = map(np.array, values["profiles"]["temperature"][name])
            temp.plot(z * 1e3, t, color=color, ls=ls, label=f"{case} · {names[name]}")
        z, g = map(np.array, values["profiles"]["gap"])
        gap.plot(z * 1e3, g * 1e6, color=color, label=LABELS[case])
    temp.set(ylabel="Temperatura (K)", title="Profili assiali a pari potenza integrata")
    temp.legend(frameon=False, loc="center", ncol=2, fontsize=8)
    gap.set(ylabel="Gap deformato (µm)", xlabel="z dal fondo del fuel attivo (mm)")
    gap.legend(frameon=False)
    for ax in (temp, gap):
        ax.grid(alpha=0.2)
    save(fig, out, "axial_comparison")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    summary = json.loads((args.runs / "results.json").read_text())
    cases = {}
    for case in "AB":
        with np.load(args.runs / "nominal" / case / "maps.npz") as data:
            cases[case] = dict(data)
    for key in ("points_m", "quads", "material"):
        np.testing.assert_array_equal(cases["A"][key], cases["B"][key])
    for field, title, unit, scale, cmap in (
        ("q_W_m3", "Potenza volumetrica", "MW/m³", 1e-6, "viridis"),
        ("T_K", "Temperatura", "K", 1, "inferno"),
        ("uz_m", "Spostamento assiale", "µm", 1e6, "coolwarm"),
        ("von_mises_Pa", "Von Mises per cella", "MPa", 1e-6, "magma"),
    ):
        plot_map(cases, args.output, field, title, unit, scale, cmap)
    plot_profiles(summary["runs"]["nominal"], args.output)


if __name__ == "__main__":
    main()
