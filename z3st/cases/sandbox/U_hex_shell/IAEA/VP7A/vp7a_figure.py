#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Figure of VP7A_ANALYTICAL_NOTES.md section 5: geometry, dose (dpa) and the strain
fit that gives the curvature. Writes vp7a_geometry_dose.png; needs no z3st run.

    python vp7a_figure.py
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize

import vp7a_dose as vd
import vp7a_reference as vr

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "1515Ti_vp7a.yaml")) as f:
    MAT = yaml.safe_load(f)

CMAP = LinearSegmentedColormap.from_list("dose", ["#cde2fb", "#5598e7", "#256abf", "#0d366b"])
CMAP.set_under("#e4e3df")                       # D = 0
BLUE, ORANGE, INK = "#2a78d6", "#eb6834", "#0b0b0b"
UNDER = 1.0e-9                                  # (dpa) below this a point is undosed

Z_MID = vd.Z_CORE_BOT + 0.5 * vd.L_CORE         # (m) core middle
E = np.array(vd.E_DIR)
N = np.array([-vd.E_DIR[1], vd.E_DIR[0]])       # xi direction
R_O = float(vd._geo["D"]) / 2.0                 # outer circumradius (m)
R_I = R_O - 2.0 * vd.T_WALL / np.sqrt(3.0)      # inner circumradius (m)
R_MID = 0.5 * (R_O + R_I)
ANG = np.pi / 2 + np.arange(7) * np.pi / 3      # corners, orientation vertical
RING = np.column_stack([np.cos(ANG), np.sin(ANG)])


def dose(x, y, z):
    """D (dpa) of the card at (x, y, z) (m)."""
    return vd.dose((x, y, z), MAT)


def core_map(ax):
    """The 127 S/A, coloured by the dose at their axis, core middle."""
    i, j = (v.ravel() for v in np.meshgrid(np.arange(-6, 7), np.arange(-6, 7)))
    keep = np.maximum.reduce([abs(i), abs(j), abs(i + j)]) <= 6          # 127 positions
    centres = vd.PITCH * np.column_stack([i + 0.5 * j, np.sqrt(3.0) / 2.0 * j])[keep]
    D = float(MAT["D0"]) * np.maximum(1.0 - np.sum(centres**2, axis=1) / vd.A_CUT**2, 0.0)
    coll = PolyCollection([c + R_O * RING[:6] for c in centres], array=D, cmap=CMAP,
                          norm=Normalize(UNDER, float(MAT["D0"])), edgecolors="white", linewidths=0.4)
    ax.add_collection(coll)
    ax.add_patch(plt.Circle((0, 0), vd.A_CUT, fill=False, color=INK, ls="--", lw=1))
    ax.add_patch(plt.Polygon([vd.R0 * E + R_O * c for c in RING[:6]], fill=False, color=ORANGE, lw=2.5))
    ax.annotate("S/A 67", vd.R0 * E, (0.55, 0.82), arrowprops={"arrowstyle": "->", "color": INK})
    ax.annotate("", vd.R0 * E * 0.92, (0, 0), arrowprops={"arrowstyle": "->", "color": INK})
    ax.text(0.09, 0.27, r"$r_0$, direction $e$", bbox={"fc": "white", "ec": "none", "alpha": 0.85})
    ax.text(-0.93, -0.88, "dashed: r = a, zero dose")
    ax.set(xlim=(-0.95, 0.95), ylim=(-0.92, 0.92), aspect="equal", xlabel="x (m)", ylabel="y (m)",
           title="1. Where the duct is in the core")
    plt.colorbar(coll, ax=ax, label="D at the S/A axis (dpa)", shrink=0.8)


def duct_3d(ax, norm):
    """Outer surface of the duct coloured by dose; the section is drawn wider than to scale."""
    z = np.linspace(0.0, float(vd._geo["H"]), 161)
    f = np.linspace(0.0, 1.0, 13)
    for k in range(6):
        side = R_O * ((1 - f)[:, None] * RING[k] + f[:, None] * RING[k + 1])
        X, Z = np.meshgrid(side[:, 0], z)
        Y, _ = np.meshgrid(side[:, 1], z)
        D = dose(0.5 * (X[1:, 1:] + X[:-1, :-1]), 0.5 * (Y[1:, 1:] + Y[:-1, :-1]),
                 0.5 * (Z[1:, 1:] + Z[:-1, :-1]))
        ax.plot_surface(X, Y, Z, facecolors=CMAP(norm(D)), rstride=1, cstride=1, shade=False, linewidth=0)
    ax.set_box_aspect((1, 1, 3.2))
    ax.view_init(elev=14, azim=-120)            # looks at the dosed side (-e)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zlabel("z (m)", labelpad=14)
    ax.set_title("2. Duct, side facing the core centre\n(width not to scale; core 1.5 to 2.5 m)")


def section(ax, norm):
    """Wall at the core middle coloured by dose, with the cut-off r = a."""
    n_f = 60
    quads = []
    for k in range(6):
        for m in range(n_f):
            f0, f1 = m / n_f, (m + 1) / n_f
            p = [(1 - f) * RING[k] + f * RING[k + 1] for f in (f0, f1)]
            quads.append(1e3 * np.array([R_I * p[0], R_I * p[1], R_O * p[1], R_O * p[0]]))
    quads = np.array(quads)
    c = quads.mean(axis=1)
    eta_xi = np.stack([quads @ E, quads @ N], axis=-1)                    # (eta, xi) axes
    coll = PolyCollection(eta_xi, array=dose(c[:, 0] * 1e-3, c[:, 1] * 1e-3, Z_MID), cmap=CMAP, norm=norm)
    ax.add_collection(coll)
    xi = np.linspace(-90, 90, 200)
    ax.plot(1e3 * (np.sqrt(vd.A_CUT**2 - (xi * 1e-3) ** 2) - vd.R0), xi, "--", color=INK, lw=1)
    ax.text(5, 84, "r = a")
    h = 1e3 * vd.F_MID / 2
    ax.annotate("", (-h, 0), (0, 0), arrowprops={"arrowstyle": "<->", "color": INK})
    ax.text(-h / 2, 4, "h", ha="center")
    ax.plot(0, 0, "+", color=INK, ms=10)
    ax.text(-h + 6, -20, "inner flat\n(dosed)")
    ax.text(h - 6, -20, "outer flat\n(no dose)", ha="right")
    ax.set(xlim=(-85, 85), ylim=(-92, 92), aspect="equal", xlabel=r"$\eta$ (mm), away from the core centre",
           ylabel=r"$\xi$ (mm)", title="3. Wall section at z = 2 m")
    plt.colorbar(coll, ax=ax, label="D (dpa)", shrink=0.8)


def profiles(ax_eta, ax_z, ax_fit):
    """D along eta and z, and free strain against the plane-section fit."""
    corners = R_MID * RING
    s = np.linspace(0.0, 1.0, 200)[:, None]
    line = np.vstack([(1 - s) * corners[k] + s * corners[k + 1] for k in range(6)])   # mid-wall line
    eta = line @ E
    D = dose(line[:, 0], line[:, 1], Z_MID)
    ax_eta.plot(1e3 * eta, D, ".", color=BLUE, ms=3)
    ax_eta.set(xlabel=r"$\eta$ (mm)", ylabel="D (dpa)", title="4. Dose across the section (mid-wall, z = 2 m)")

    z = np.linspace(0.0, float(vd._geo["H"]), 801)
    inner = -0.5 * vd.F_MID * E                                           # middle of the inner flat
    ax_z.plot(dose(inner[0], inner[1], z), z, color=BLUE, lw=2)
    ax_z.set(xlabel="D (dpa)", ylabel="z (m)", title="5. Dose along the height (inner flat)")

    ref = vr.beam(MAT, z=np.linspace(0.0, Z_MID, 2001))
    kappa = ref["kappa"][-1]
    xy, dA = vr.wall_points()
    mean = np.sum(dA * vd.eps_star((xy[:, 0], xy[:, 1], Z_MID), MAT)) / dA.sum()
    order = np.argsort(eta)
    ax_fit.plot(1e3 * eta, 1e3 * vd.eps_star((line[:, 0], line[:, 1], Z_MID), MAT), ".", color=BLUE, ms=3,
                label=r"free strain $\varepsilon^*$ (what each fibre wants)")
    ax_fit.plot(1e3 * eta[order], 1e3 * (mean - kappa * eta[order]), color=ORANGE, lw=2,
                label=r"plane section $\varepsilon_0-\kappa\eta$ (what it can do)")
    ax_fit.legend(frameon=False, fontsize=8)
    ax_fit.set(xlabel=r"$\eta$ (mm)", ylabel=r"axial strain ($10^{-3}$)",
               title=rf"6. The fit that gives $\kappa$ = {kappa:.4e} 1/m")
    for ax in (ax_eta, ax_z, ax_fit):
        ax.grid(color="#e4e3df", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)


def main():
    inner = -0.5 * vd.F_OUT * E
    norm = Normalize(UNDER, float(dose(inner[0], inner[1], Z_MID)))      # peak dose of this duct
    fig = plt.figure(figsize=(16, 10), layout="constrained")
    gs = fig.add_gridspec(2, 3)
    core_map(fig.add_subplot(gs[0, 0]))
    duct_3d(fig.add_subplot(gs[0, 1], projection="3d"), norm)
    section(fig.add_subplot(gs[0, 2]), norm)
    profiles(*(fig.add_subplot(gs[1, k]) for k in range(3)))
    out = os.path.join(HERE, "vp7a_geometry_dose.png")
    fig.savefig(out, dpi=130)
    print(f"[INFO] wrote {out}")


if __name__ == "__main__":
    main()
