#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/06_nonlinear_conductivity_2D  --  steady conduction in a
slab whose conductivity depends on the temperature, k(T) = k0 (1 + beta T).

    -(k(T) T')' = 0,   T(0) = T_i,   T(L) = T_o

The Kirchhoff variable theta(T) = T + beta T^2 / 2 has k0 theta' = k(T) T',
so theta is linear in x:

    theta(x) = theta(T_i) + (theta(T_o) - theta(T_i)) x/L
    T(x)     = (sqrt(1 + 2 beta theta(x)) - 1) / beta

The heat flux is uniform: q = k0 (theta(T_i) - theta(T_o)) / L.
"""

import numpy as np

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, error_metric, finish, line, load_case, load_yaml, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, mat = load_case(CASE_DIR)
bcs = load_yaml(CASE_DIR, "boundary_conditions.yaml")["thermal"]["slab"]

L, Ly = float(geom["Lx"]), float(geom["Ly"])
k0, beta = float(mat["k0"]), float(mat["beta"])
T_face = {b["region"]: float(b["temperature"]) for b in bcs}
Ti, To = T_face["xmin"], T_face["xmax"]
TOLERANCE = 1e-3


def theta(T):
    return T + 0.5 * beta * T**2


def analytic_T(x):
    th = theta(Ti) + (theta(To) - theta(Ti)) * x / L
    return (np.sqrt(1.0 + 2.0 * beta * th) - 1.0) / beta


x, T = line(VTU_FILE, "Temperature", y=Ly / 2, z=0.0, tol=1e-6)
T_ref = analytic_T(x)
rel_L2 = np.sqrt(np.mean((T - T_ref) ** 2)) / np.mean(T_ref)

i_mid = int(np.argmin(np.abs(x - L / 2)))
T_mid_linear = 0.5 * (Ti + To)  # mid-plane temperature if k were constant
q = k0 * (theta(Ti) - theta(To)) / L

print(f"\nslab L = {L*1e3:.0f} mm, k(T) = {k0:.0f} (1 {beta:+.1e} T) W/m/K")
print(f"k({Ti:.0f} K) = {k0*(1+beta*Ti):.2f} W/m/K,  k({To:.0f} K) = {k0*(1+beta*To):.2f} W/m/K")
print("\n   x (mm)    T (K)   analytic (K)")
for j in range(0, len(x), 5):
    print(f"   {x[j]*1e3:6.1f}  {T[j]:7.2f}   {T_ref[j]:7.2f}")
print(f"\nmid-plane: T = {T[i_mid]:.2f} K   (analytic {analytic_T(L/2):.2f} K, constant k {T_mid_linear:.2f} K)")
print(f"heat flux through the slab: q = {q:.3e} W/m2")
print(f"relative L2 error on the profile: {rel_L2:.2e}")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "temperature_field.png", "Temperature", "temperature (K)", cmap="inferno")
xs = np.linspace(0.0, L, 200)
comparison_figure(CASE_DIR, "temperature.png", "x (mm)", "temperature (K)",
                  lines=[(xs * 1e3, analytic_T(xs), "analytic, k(T)"),
                         (xs * 1e3, Ti + (To - Ti) * xs / L, "constant k")],
                  points=[(x * 1e3, T, "Z3ST (nodes)")])

errors = {
    "T_profile_L2": error_metric(rel_L2),
    "T_midplane": metric(T[i_mid], analytic_T(L / 2)),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
