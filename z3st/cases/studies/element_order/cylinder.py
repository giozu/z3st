#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST script --.. ..- .-.. .-.. ---
"""
Element order and stress read-out in Z3ST: cylinder with a radial temperature drop
----------------------------------------------------------------------------------

Runs the case verification/mechanics/thermal_gradient_2D (hollow cylinder,
inner radius 20 mm, outer radius 30 mm, 500 K inside and 400 K outside, free
surfaces, axisymmetric) in temporary copies, changing:

- the cell shape (quadrilaterals, or the same grid split into triangles);
- mechanical.order (1 or 2);
- the number of cells through the wall (4, 8, 16, 32), 80 cells along the axis;
- output.nodal_fields (interpolation or projection).

Each run is compared with the closed-form thermal stress of a long cylinder
with a logarithmic temperature profile, on the cells and nodes within Lz/10
of mid-height. Reported: the relative RMS error of the hoop stress in
'Stress (cells)' and 'Stress (points)', and the radial and hoop stress at the
node on the inner surface (exact values 0 and -161.96 MPa).

Writes results/cylinder.txt and one figure. The case directory is not touched.
"""

import os
import shutil
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

import z3st
from z3st.utils.utils_extract_vtu import extract_field

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
FIGURES = os.path.normpath(os.path.join(HERE, *[".."] * 4, "docs", "source", "images", "studies", "element_order"))
PACKAGE = os.path.dirname(os.path.abspath(z3st.__file__))
CASE = os.path.join(PACKAGE, "cases", "verification", "mechanics", "thermal_gradient_2D")
STEEL = os.path.join(PACKAGE, "materials", "steel.yaml")

NX_VALUES = (5, 9, 17, 33)  # points through the wall
SHAPES = ("quad", "tri")
ORDERS = (1, 2)
MODES = ("interpolation", "projection")

with open(STEEL) as f:
    steel = yaml.safe_load(f)
E, nu, alpha = float(steel["E"]), float(steel["nu"]), float(steel["alpha"])
with open(os.path.join(CASE, "geometry.yaml")) as f:
    geometry = yaml.safe_load(f)
Ri, Ro, Lz = float(geometry["Ri"]), float(geometry["Ro"]), float(geometry["Lz"])
Ti, To = 500.0, 400.0


def exact_stress(r):
    """Radial and hoop thermal stress (Pa), logarithmic temperature profile."""
    c = E * alpha * (Ti - To) / (2 * (1 - nu) * np.log(Ro / Ri))
    g = Ri**2 / (Ro**2 - Ri**2) * np.log(Ro / Ri)
    radial = c * (-np.log(Ro / r) - g * (1 - Ro**2 / r**2))
    hoop = c * (1 - np.log(Ro / r) - g * (1 + Ro**2 / r**2))
    return radial, hoop


def run(shape, order, nx, mode, workdir):
    case = os.path.join(workdir, f"{shape}_{order}_{nx}_{mode}")
    os.makedirs(case)
    for name in ("geometry.yaml", "boundary_conditions.yaml"):
        shutil.copy(os.path.join(CASE, name), case)

    with open(os.path.join(CASE, "mesh.geo")) as f:
        geo = [line for line in f if shape == "quad" or "Recombine" not in line]
    geo = [f"nx = {nx};\n" if line.startswith("nx =") else line for line in geo]
    with open(os.path.join(case, "mesh.geo"), "w") as f:
        f.writelines(geo)

    with open(os.path.join(CASE, "input.yaml")) as f:
        inp = yaml.safe_load(f)
    inp["materials"] = {"steel": STEEL}
    inp["mechanical"]["order"] = order
    inp["output"] = {**(inp.get("output") or {}), "nodal_fields": mode}
    with open(os.path.join(case, "input.yaml"), "w") as f:
        yaml.safe_dump(inp, f)

    for command in (["gmsh", "mesh.geo", "-2"], [sys.executable, "-m", "z3st"]):
        done = subprocess.run(command, cwd=case, capture_output=True, text=True)
        if done.returncode != 0:
            sys.exit(f"[ERROR] {' '.join(command)} failed in {case}:\n{done.stdout[-2000:]}\n{done.stderr[-2000:]}")

    vtu = os.path.join(case, "output", "fields.vtu")
    out = {}
    for key, field in (("cells", "Stress (cells)"), ("points", "Stress (points)")):
        r, z, _, s = extract_field(vtu, field_name=field)
        band = np.abs(z - Lz / 2) < Lz / 10
        r, s = r[band], s[band]
        _, hoop = exact_stress(r)
        out[key] = np.sqrt(np.mean((s[:, 4] - hoop) ** 2)) / np.sqrt(np.mean(hoop**2))
        if key == "points":
            inner = np.isclose(r, Ri)
            out["radial_inner"] = s[inner, 0].mean() / 1e6
            out["hoop_inner"] = s[inner, 4].mean() / 1e6
    return out


data = {}
lines = [
    "Z3ST, verification/mechanics/thermal_gradient_2D on modified meshes and settings.",
    "cells, points: relative RMS error of the hoop stress in 'Stress (cells)' and",
    "'Stress (points)' near mid-height. radial, hoop: 'Stress (points)' at the inner",
    f"surface (MPa); exact values 0 and {exact_stress(np.array([Ri]))[1][0] / 1e6:.2f}.",
    "",
    f"{'shape':>5s} {'order':>5s} {'cells':>5s} {'nodal fields':>14s} {'cells':>10s} {'points':>10s} {'radial':>9s} {'hoop':>9s}",
]
with tempfile.TemporaryDirectory() as workdir:
    for shape in SHAPES:
        for order in ORDERS:
            for nx in NX_VALUES:
                for mode in MODES:
                    r = run(shape, order, nx, mode, workdir)
                    data[shape, order, nx, mode] = r
                    lines.append(
                        f"{shape:>5s} {order:5d} {nx - 1:5d} {mode:>14s} {r['cells']:10.2e} {r['points']:10.2e} "
                        f"{r['radial_inner']:9.2f} {r['hoop_inner']:9.2f}"
                    )
                    print(lines[-1], flush=True)

os.makedirs(RESULTS, exist_ok=True)
with open(os.path.join(RESULTS, "cylinder.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")

os.makedirs(FIGURES, exist_ok=True)
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
h = [(Ro - Ri) / (nx - 1) * 1e3 for nx in NX_VALUES]
for ax, shape, title in zip(axes, SHAPES, ("Quadrilaterals", "Triangles")):
    for order, colour in zip(ORDERS, ("#D55E00", "#0072B2")):
        ax.loglog(h, [data[shape, order, nx, "interpolation"]["cells"] for nx in NX_VALUES], "s-",
                  color=colour, label=f"order {order}, cell centres")
        ax.loglog(h, [data[shape, order, nx, "interpolation"]["points"] for nx in NX_VALUES], "o--",
                  color=colour, label=f"order {order}, nodes, interpolated")
        ax.loglog(h, [data[shape, order, nx, "projection"]["points"] for nx in NX_VALUES], "^:",
                  color=colour, label=f"order {order}, nodes, projected")
    ax.set_xlabel("Radial cell size (mm)")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.3)
axes[0].set_ylabel("Relative error of the hoop stress (-)")
axes[0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(FIGURES, "cylinder.png"), dpi=200)
print(f"[INFO] written {os.path.join(RESULTS, 'cylinder.txt')} and one figure in {FIGURES}")
