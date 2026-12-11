#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
ballooning_coated: strains and stresses at mid-height, mean over each layer,
vs time and vs temperature.

  output/strain_midheight.png   ε_rr, ε_θθ, ε_zz (total strain, %)
  output/stress_midheight.png   σ_rr, σ_θθ, σ_zz (MPa)

Rows: Zircaloy, Chromium. Columns: vs time, vs temperature.
"""

import h5py
import matplotlib.pyplot as plt
import numpy as np

Lz = 77.0e-3     # m  height
R_int = 4.75e-3  # m  Zircaloy / Cr interface

with h5py.File("output/simulation.h5", "r") as f:
    nodes = f["Mesh/mesh/geometry"][:]  # node coordinates, (n_nodes, 3)
    cells = f["Mesh/mesh/topology"][:]  # node indices of each cell, (n_cells, 4)
    # One dataset per saved step, named by its time ("87_5" = 87.5 s)
    steps = sorted(f["Function/Stress"], key=lambda s: float(s.replace("_", ".")))
    time = np.array([float(s.replace("_", ".")) for s in steps])
    S = np.array([f["Function/Stress"][s][:] for s in steps]) * 1e-6       # MPa, (step, cell, 9)
    E = np.array([f["Function/Strain"][s][:] for s in steps]) * 1e2        # %,   (step, cell, 9)
    T_nodes = np.array([f["Function/Temperature"][s][:, 0] for s in steps])  # K, (step, node)

# Mid-height row of cells, split by layer (cell centre r < or > interface)
r, z = nodes[cells].mean(axis=1)[:, :2].T
z_mid = z[np.argmin(abs(z - Lz / 2))]
row = np.isclose(z, z_mid, atol=1e-9)
zr = row & (r < R_int)
cr = row & (r > R_int)

# Temperature at mid-height: mean over the nodes of the cells in the row
temp = T_nodes[:, np.unique(cells[row])].mean(axis=1)


def layer_mean(F, layer, comp):
    """Mean over the layer cells, weighted by r (axisymmetric volume); comp: rr=0, θθ=4, zz=8."""
    return np.average(F[:, layer, comp], axis=1, weights=r[layer])


def figure(F, symbol, unit, filename):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey="row")
    for i, (layer, name) in enumerate(((zr, "Zircaloy"), (cr, "Chromium"))):
        for j, (x, xlabel) in enumerate(((time, "Time (s)"), (temp, "Temperature (K)"))):
            ax = axes[i, j]
            ax.plot(x, layer_mean(F, layer, 0), label=rf"${symbol}_{{rr}}$")
            ax.plot(x, layer_mean(F, layer, 4), label=rf"${symbol}_{{\theta\theta}}$")
            ax.plot(x, layer_mean(F, layer, 8), label=rf"${symbol}_{{zz}}$")
            ax.set(title=name, xlabel=xlabel, ylabel=f"{name} ({unit})")
            ax.grid(alpha=0.5)
            ax.legend()
    fig.suptitle(f"Mid-height (z = {z_mid * 1e3:.1f} mm), mean over each layer")
    fig.tight_layout()
    fig.savefig(filename, dpi=200)


figure(E, r"\varepsilon", "%", "output/strain_midheight.png")
figure(S, r"\sigma", "MPa", "output/stress_midheight.png")

print(f"z = {z_mid * 1e3:.1f} mm, t = {time[-1]:.1f} s, T = {temp[-1]:.1f} K")
print(f"Zircaloy: eps_tt = {layer_mean(E, zr, 4)[-1]:.3f} %, sig_tt = {layer_mean(S, zr, 4)[-1]:.1f} MPa")
print(f"Chromium: eps_tt = {layer_mean(E, cr, 4)[-1]:.3f} %, sig_tt = {layer_mean(S, cr, 4)[-1]:.1f} MPa")
