#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/08_transient_cooling_2D  --  a slab at uniform temperature
T_0 whose faces are brought to T_s at t = 0.

    rho cp dT/dt = k d2T/dx2,   T(x, 0) = T_0,   T(0, t) = T(L, t) = T_s

    T(x, t) = T_s + (T_0 - T_s) sum_{n odd} 4/(n pi) sin(n pi x/L) exp(-n^2 t/tau)

with tau = L^2 / (pi^2 a) and a = k/(rho cp) the thermal diffusivity. The
profile is compared at the last time of the run.
"""

import glob
import os

import numpy as np

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, error_metric, finish, line, load_case, load_yaml, metric

CASE_DIR, _, OUT_JSON = case_paths(__file__)
# A transient run writes one file per time point: output/fields_0000.vtu, ...
VTU_FILE = sorted(glob.glob(os.path.join(CASE_DIR, "output", "fields_*.vtu")))[-1]
geom, inp, mat = load_case(CASE_DIR)
bcs = load_yaml(CASE_DIR, "boundary_conditions.yaml")["thermal"]["slab"]

L, Ly = float(geom["Lx"]), float(geom["Ly"])
a = float(mat["k"]) / (float(mat["rho"]) * float(mat["cp"]))
T0, Ts = float(mat["T_initial"]), float(bcs[0]["temperature"])
t_end = float(inp["time"][-1])
dt = t_end / (int(inp["n_steps"]) - 1)
tau = L**2 / (np.pi**2 * a)
TOLERANCE = 1e-2


def analytic_T(x, t):
    n = np.arange(1, 400, 2)[:, None]
    series = 4.0 / (n * np.pi) * np.sin(n * np.pi * x / L) * np.exp(-(n**2) * t / tau)
    return Ts + (T0 - Ts) * series.sum(axis=0)


x, T = line(VTU_FILE, "Temperature", y=Ly / 2, z=0.0, tol=1e-6)
T_ref = analytic_T(x, t_end)
rel_L2 = np.sqrt(np.mean((T - T_ref) ** 2)) / np.mean(T_ref)
i_mid = int(np.argmin(np.abs(x - L / 2)))

print(f"\nslab L = {L*1e3:.0f} mm, diffusivity a = {a:.3e} m2/s, time constant tau = {tau:.1f} s")
print(f"T_0 = {T0:.0f} K, faces at {Ts:.0f} K, time step {dt:.2f} s, t = {t_end:.0f} s = {t_end/tau:.2f} tau")
print("\n   x (mm)    T (K)   analytic (K)")
for j in range(0, len(x), 5):
    print(f"   {x[j]*1e3:6.1f}  {T[j]:7.2f}   {T_ref[j]:7.2f}")
print(f"\nmid-plane: T = {T[i_mid]:.2f} K   (analytic {T_ref[i_mid]:.2f} K)")
print(f"relative L2 error on the profile: {rel_L2:.2e}")

# --.. figures --..
domain_figure(CASE_DIR)
_files = sorted(glob.glob(os.path.join(CASE_DIR, "output", "fields_*.vtu")))
_steps = (1, 15, len(_files) - 1)
field_figure(CASE_DIR, "temperature_field.png", "Temperature", "temperature (K)", cmap="inferno",
             vtu=[_files[j] for j in _steps], titles=[f"t = {j * dt:.0f} s" for j in _steps])
files = sorted(glob.glob(os.path.join(CASE_DIR, "output", "fields_*.vtu")))
xs = np.linspace(0.0, L, 200)
curves, nodes = [], []
for step in (1, 5, 15, 30, len(files) - 1):
    xn, Tn = line(files[step], "Temperature", y=Ly / 2, z=0.0, tol=1e-6)
    curves.append((xs * 1e3, analytic_T(xs, step * dt), None))
    nodes.append((xn * 1e3, Tn, f"Z3ST, t = {step * dt:.0f} s"))
comparison_figure(CASE_DIR, "temperature.png", "x (mm)", "temperature (K)",
                  lines=[(c[0], c[1], "analytic" if i == 0 else None) for i, c in enumerate(curves)],
                  points=nodes,
                  decorate=lambda ax: [ln.set(color="#000000", linestyle="-") for ln in ax.lines[:len(curves)]])

errors = {
    "T_profile_L2": error_metric(rel_L2),
    "T_midplane": metric(T[i_mid], T_ref[i_mid]),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
