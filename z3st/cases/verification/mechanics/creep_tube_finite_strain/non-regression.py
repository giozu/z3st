#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: verification/mechanics/creep_tube_finite_strain

Finite strain (mechanical.finite_strain) with Norton creep and a pressure on
the deformed bore: a tube (r/h = 20, 16 Q1 elements across the wall; 4 give −9 % at 38 % strain) under constant pressure p, u_z = 0 at
both ends (plane strain, σ_zz = (σ_rr + σ_θθ)/2 for incompressible flow).

Reference: steady Norton creep of a thick tube in the current geometry,
elastic strain neglected (σ/E ~ 2e-4). Incompressible plane-strain flow is
u̇ = B/r, so ε̇_eq = (2/√3) B/r² and radial equilibrium gives

    p = (2/√3) (2B/(√3 A))^(1/n) (n/2) (r_i^(−2/n) − r_o^(−2/n)),

with r_o² − r_i² constant. Integrating ṙ_i = B(r_i)/r_i in time gives the hoop
strain at mid-wall ε = ln(r_m/r_m0). As the wall thins the stress grows and
ε runs away near t* ≈ 1/(2nε̇0) (thin limit), which small strain (ε = ε̇0 t)
cannot reproduce.
"""

import os

import h5py
import matplotlib
import numpy as np
import yaml
from scipy.integrate import solve_ivp

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from z3st.utils.non_regression import finish, metric

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CASE_DIR, "output")


def load(name):
    with open(os.path.join(CASE_DIR, name)) as f:
        return yaml.safe_load(f)


geom, mat, bcs = load("geometry.yaml"), load("tube.yaml"), load("boundary_conditions.yaml")
Ri, Ro = float(geom["Ri"]), float(geom["Ro"])
A, n = float(mat["creep_A0"]), float(mat["creep_n"])
p = float(bcs["mechanical"]["tube"][0]["p0"])
rm0, h0 = 0.5 * (Ri + Ro), Ro - Ri

with h5py.File(os.path.join(OUT, "simulation.h5"), "r") as f:
    X = f["Mesh/mesh/geometry"][:]
    steps = sorted(f["Function/Displacement"], key=lambda s: float(s.replace("_", ".")))
    t = np.array([float(s.replace("_", ".")) for s in steps])
    u_r = np.array([f["Function/Displacement"][s][:, 0] for s in steps])
inner, outer = np.isclose(X[:, 0], Ri), np.isclose(X[:, 0], Ro)
r_i, r_o = Ri + u_r[:, inner].mean(axis=1), Ro + u_r[:, outer].mean(axis=1)
eps = np.log(0.5 * (r_i + r_o) / rm0)


S0 = Ro**2 - Ri**2


def B(ri):
    ro = np.sqrt(ri**2 + S0)
    return 0.5 * np.sqrt(3.0) * A * (0.5 * np.sqrt(3.0) * p / (0.5 * n * (ri ** (-2 / n) - ro ** (-2 / n)))) ** n


sol = solve_ivp(lambda _, ri: B(ri) / ri, (0.0, t[-1]), [Ri], t_eval=t, rtol=1e-11, atol=1e-16).y[0]
ref = np.log(0.5 * (sol + np.sqrt(sol**2 + S0)) / rm0)
rate0 = B(Ri) / rm0**2
print(f"[INFO] initial hoop rate {rate0:.4e} 1/s, thin-wall rupture time {1 / (2 * n * rate0):.1f} s")
for k in (len(t) // 2, -1):
    print(f"[INFO] t = {t[k]:.0f} s: hoop strain {eps[k]:.5f} (Z3ST) vs {ref[k]:.5f} (reference), "
          f"small strain would give {rate0 * t[k]:.5f}")

fig, ax = plt.subplots(figsize=(7, 5))
ax.plot(t, 100 * ref, "k-", lw=2, label="steady Norton thick tube, current geometry")
ax.plot(t, 100 * rate0 * t, "k:", label="small strain, constant stress")
ax.plot(t[::5], 100 * eps[::5], "o", mfc="none", mec="r", label="Z3ST, finite strain")
ax.set(xlabel="Time (s)", ylabel="Hoop strain ln(r/r0) (%)", title="Norton tube under constant pressure")
ax.grid(alpha=0.5)
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(OUT, "hoop_strain.png"), dpi=150)

errors = {"hoop_strain_mid": metric(eps[len(t) // 2], ref[len(t) // 2]),
          "hoop_strain_end": metric(eps[-1], ref[-1])}
finish(errors, 1e-2, os.path.join(OUT, "non-regression.json"), CASE_DIR)
