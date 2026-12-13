#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/04_heat_conduction_2D  --  steady conduction in a slab
with a uniform heat source and both faces at a fixed temperature.

    -k T'' = q,   T(0) = T_i,   T(L) = T_o

    T(x) = T_i + (T_o - T_i) x/L + q/(2k) x (L - x)

The peak is at x* = L/2 + k (T_o - T_i)/(q L).
"""

import numpy as np

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, error_metric, finish, line, load_case, load_yaml, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, mat = load_case(CASE_DIR)
bcs = load_yaml(CASE_DIR, "boundary_conditions.yaml")["thermal"]["slab"]

L, Ly = float(geom["Lx"]), float(geom["Ly"])
k, q = float(mat["k"]), float(mat["gamma_heating"])
T_face = {b["region"]: float(b["temperature"]) for b in bcs if b["type"] == "Dirichlet"}
Ti, To = T_face["xmin"], T_face["xmax"]
TOLERANCE = 1e-3


def analytic_T(x):
    return Ti + (To - Ti) * x / L + q / (2 * k) * x * (L - x)


x, T = line(VTU_FILE, "Temperature", y=Ly / 2, z=0.0, tol=1e-6)
T_ref = analytic_T(x)

x_peak = L / 2 + k * (To - Ti) / (q * L)
rel_L2 = np.sqrt(np.mean((T - T_ref) ** 2)) / np.mean(T_ref)

print(f"\nslab L = {L*1e3:.0f} mm, k = {k:.0f} W/m/K, q = {q:.1e} W/m3")
print(f"faces: T(0) = {Ti:.0f} K, T(L) = {To:.0f} K")
print("\n   x (mm)    T (K)   analytic (K)")
for j in range(0, len(x), 5):
    print(f"   {x[j]*1e3:6.1f}  {T[j]:7.2f}   {T_ref[j]:7.2f}")
print(f"\npeak: T = {T.max():.2f} K at x = {x[np.argmax(T)]*1e3:.1f} mm"
      f"   (analytic {analytic_T(x_peak):.2f} K at {x_peak*1e3:.1f} mm)")
print(f"relative L2 error on the profile: {rel_L2:.2e}")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "temperature_field.png", "Temperature", "temperature (K)", cmap="inferno")
xs = np.linspace(0.0, L, 200)
comparison_figure(CASE_DIR, "temperature.png", "x (mm)", "temperature (K)",
                  lines=[(xs * 1e3, analytic_T(xs), "analytic")],
                  points=[(x * 1e3, T, "Z3ST (nodes)")])

errors = {
    "T_profile_L2": error_metric(rel_L2),
    "T_max": metric(T.max(), analytic_T(x_peak)),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
