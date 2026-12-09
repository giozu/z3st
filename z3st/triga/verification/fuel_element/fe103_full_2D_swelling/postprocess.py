"""Plot prescribed FE103 FIMA, evaluated eigenstrain and sensitivity traces."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
import numpy as np


def save(fig, out, stem):
    for suffix in ("png", "pdf"):
        fig.savefig(out / f"{stem}.{suffix}", dpi=190)
    plt.close(fig)


def maps(runs, out):
    with np.load(runs / "uniform_3/maps.npz") as data:
        points = data["points_m"][:, ::-1] * 1e3
        cells = data["quads"]
        xy = points[cells]
        relative = xy - xy.mean(axis=1, keepdims=True)
        order = np.argsort(np.arctan2(relative[:, :, 1], relative[:, :, 0]), axis=1)
        polygons = points[np.take_along_axis(cells, order, axis=1)]
        fima = data["fima"]
        diagonal = np.diagonal(data["swelling_tensor_rr_theta_zz"], axis1=1, axis2=2)
        np.testing.assert_array_equal(diagonal, np.broadcast_to(fima[:, None], diagonal.shape))
        fig, panels = plt.subplots(2, 1, figsize=(9.5, 5), sharex=True, layout="constrained")
        norm = Normalize(0, fima.max() * 1e6)
        for ax, title, values in ((panels[0], "FIMA prescritta (×10⁻⁶)", fima),
                                  (panels[1], "Eigenstrain εrr = εθθ = εzz (µm/m)", diagonal[:, 0])):
            artist = PolyCollection(polygons, array=values * 1e6, cmap="viridis", norm=norm, edgecolors="none")
            ax.add_collection(artist)
            ax.set(ylim=(-0.2, 19.2), xlim=(points[:, 0].min(), points[:, 0].max()),
                   ylabel="r (mm)", title=title)
            for loc in (0, 381):
                ax.axvline(loc, color="#828682", ls=":", lw=0.7)
            fig.colorbar(artist, ax=ax, pad=0.02)
        fig.suptitle("CU · FIMA uniforme esplorativa · 1,5 × 10⁻⁴")
        panels[-1].set_xlabel("z dal fondo del fuel attivo (mm) · scala radiale amplificata")
        save(fig, out, "fima_eigenstrain_rz")


def profiles(runs, out):
    data = json.loads((runs / "results.json").read_text())["uniform"]
    colors = plt.get_cmap("viridis")(np.linspace(0.08, 0.88, len(data)))
    fig, panels = plt.subplots(3, 1, figsize=(9, 8), layout="constrained")
    _, u0 = np.asarray(data[0]["profiles"]["uz"]["fuel_outer"])
    for row, color in zip(data, colors):
        level = row["input"]["FIMA_prescribed"]
        label = f"{level:.1e}" if level else "0 (C0)"
        z, g = np.asarray(row["profiles"]["gap"])
        panels[0].plot(z * 1e3, g * 1e6, color=color, label=label)
        z, u = np.asarray(row["profiles"]["uz"]["fuel_outer"])
        panels[1].plot(z * 1e3, (u - u0) * 1e6, color=color)
        for line in ("assembly_axis", "upper_axis"):
            z, u = np.asarray(row["profiles"]["uz"][line])
            panels[2].plot(z * 1e3, u * 1e6, color=color)
    panels[0].set_ylabel("Gap deformato (µm)")
    panels[0].legend(title="FIMA prescritta", ncol=3, frameon=False, loc="upper center", fontsize=8)
    panels[1].set_ylabel("Δu_z fuel rispetto a C0 (µm)")
    panels[2].set_ylabel("u_z sull’asse (µm)")
    panels[2].set_xlabel("z dal fondo del fuel attivo (mm)")
    for ax in panels:
        ax.grid(alpha=0.2)
        for loc in (0, 381):
            ax.axvline(loc, color="#828682", ls=":", lw=0.7)
    save(fig, out, "gap_uz_sensitivity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    maps(args.runs, args.output)
    profiles(args.runs, args.output)


if __name__ == "__main__":
    main()
