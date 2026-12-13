#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Mesh convergence study of teaching/11_mesh_convergence_2D.

Runs the case on meshes with 4, 8, 16, 32 and 64 elements across the wall,
each in a temporary copy of the case directory, and prints the error of the
temperature profile and the observed order of convergence

    p = log(e_coarse / e_fine) / log(h_coarse / h_fine)

Usage, from the case directory:   python3 convergence.py
Writes output/convergence_rate.png.
"""

import os
import shutil
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from reference import profile_error, setup  # noqa: E402

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
INPUTS = ["input.yaml", "geometry.yaml", "boundary_conditions.yaml", "wall.yaml", "mesh.geo"]
ELEMENTS = [4, 8, 16, 32, 64]

Ri, Ro, _, _ = setup(CASE_DIR)
h, err = [], []

for n in ELEMENTS:
    with tempfile.TemporaryDirectory() as run_dir:
        for name in INPUTS:
            shutil.copy(os.path.join(CASE_DIR, name), run_dir)
        with open(os.path.join(run_dir, "log_mesh.md"), "w") as log:
            subprocess.run(["gmsh", "mesh.geo", "-2", "-setnumber", "nr", str(n + 1)],
                           cwd=run_dir, stdout=log, check=True)
        with open(os.path.join(run_dir, "log_z3st.md"), "w") as log:
            subprocess.run([sys.executable, "-m", "z3st"], cwd=run_dir, stdout=log, check=True)
        _, _, e = profile_error(os.path.join(run_dir, "output", "fields.vtu"), run_dir)
    h.append((Ro - Ri) / n)
    err.append(e)

h, err = np.array(h), np.array(err)
order = np.log(err[:-1] / err[1:]) / np.log(h[:-1] / h[1:])

print("\n elements    h (mm)    RMS error    order")
for i, n in enumerate(ELEMENTS):
    p = f"{order[i - 1]:8.2f}" if i else "       -"
    print(f" {n:8d}  {h[i]*1e3:8.3f}   {err[i]:.3e} {p}")

fig, ax = plt.subplots(figsize=(5, 4))
ax.loglog(h * 1e3, err, "o-", label="Z3ST, linear elements")
ax.loglog(h * 1e3, err[0] * (h / h[0]) ** 2, "k--", label="slope 2")
ax.set_xlabel("element size h (mm)")
ax.set_ylabel("RMS error / (T_i - T_o)")
ax.legend()
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
os.makedirs(os.path.join(CASE_DIR, "output"), exist_ok=True)
fig.savefig(os.path.join(CASE_DIR, "output", "convergence_rate.png"), dpi=200)
print("\nfigure: output/convergence_rate.png")
