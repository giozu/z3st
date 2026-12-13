#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/05_heat_flux_convection_2D  --  steady conduction in a slab
with an imposed heat flux on one face and convection on the other.

    -k T'' = 0,   -k T'(0) = q,   -k T'(L) = h (T(L) - T_ext)

    T(x) = T_ext + q/h + q (L - x)/k

No temperature is prescribed: the level of the solution is set by the Robin
condition.
"""

import numpy as np

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, error_metric, finish, line, load_case, load_yaml, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, mat = load_case(CASE_DIR)
bcs = {b["type"]: b for b in load_yaml(CASE_DIR, "boundary_conditions.yaml")["thermal"]["slab"]}

L, Ly = float(geom["Lx"]), float(geom["Ly"])
k = float(mat["k"])
q = -float(bcs["Neumann"]["flux"])  # heat entering the slab (W/m2)
h, T_ext = float(bcs["Robin"]["h_conv"]), float(bcs["Robin"]["T_ext"])
TOLERANCE = 1e-3


def analytic_T(x):
    return T_ext + q / h + q * (L - x) / k


x, T = line(VTU_FILE, "Temperature", y=Ly / 2, z=0.0, tol=1e-6)
T_ref = analytic_T(x)
rel_L2 = np.sqrt(np.mean((T - T_ref) ** 2)) / np.mean(T_ref)

print(f"\nslab L = {L*1e3:.0f} mm, k = {k:.0f} W/m/K")
print(f"flux in at x = 0: q = {q:.1e} W/m2;  convection at x = L: h = {h:.0f} W/m2/K, T_ext = {T_ext:.0f} K")
print(f"\nheated face   T(0) = {T[0]:.2f} K   (analytic {analytic_T(0.0):.2f})")
print(f"cooled face   T(L) = {T[-1]:.2f} K   (analytic {analytic_T(L):.2f})")
print(f"drop in the slab   q L/k = {q*L/k:.1f} K,  drop in the fluid film   q/h = {q/h:.1f} K")
print(f"Biot number h L/k = {h*L/k:.1f}")
print(f"relative L2 error on the profile: {rel_L2:.2e}")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "temperature_field.png", "Temperature", "temperature (K)", cmap="inferno")
xs = np.linspace(0.0, L, 200)
comparison_figure(CASE_DIR, "temperature.png", "x (mm)", "temperature (K)",
                  lines=[(xs * 1e3, analytic_T(xs), "analytic"),
                         (xs * 1e3, np.full_like(xs, T_ext), "fluid, T_ext")],
                  points=[(x * 1e3, T, "Z3ST (nodes)")])

errors = {
    "T_profile_L2": error_metric(rel_L2),
    "T_heated_face": metric(T[0], analytic_T(0.0)),
    "T_cooled_face": metric(T[-1], analytic_T(L)),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
