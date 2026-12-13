#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/07_two_materials_2D  --  steady conduction through a slab
of two layers with different conductivity.

The heat flux is the same in both layers, and the two thermal resistances add:

    q = (T_i - T_o) / (L1/k1 + L2/k2)
    T(x) = T_i - q x/k1                 in the first layer
    T(x) = T_o + q (L - x)/k2           in the second layer

The interface is at T_i - q L1/k1.
"""

import numpy as np

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, error_metric, finish, line, load_case, load_yaml, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, _ = load_case(CASE_DIR)
bcs = load_yaml(CASE_DIR, "boundary_conditions.yaml")["thermal"]

L, Ly, L1 = float(geom["Lx"]), float(geom["Ly"]), float(geom["L1"])
L2 = L - L1
k1 = float(load_yaml(CASE_DIR, inp["materials"]["steel"])["k"])
k2 = float(load_yaml(CASE_DIR, inp["materials"]["insulation"])["k"])
Ti = float(bcs["steel"][0]["temperature"])
To = float(bcs["insulation"][0]["temperature"])
TOLERANCE = 1e-3

q = (Ti - To) / (L1 / k1 + L2 / k2)
T_int = Ti - q * L1 / k1


def analytic_T(x):
    return np.where(x <= L1, Ti - q * x / k1, To + q * (L - x) / k2)


x, T = line(VTU_FILE, "Temperature", y=Ly / 2, z=0.0, tol=1e-6)
rel_L2 = np.sqrt(np.mean((T - analytic_T(x)) ** 2)) / np.mean(analytic_T(x))
i_int = int(np.argmin(np.abs(x - L1)))

print(f"\nlayer 1: {L1*1e3:.0f} mm, k = {k1:.0f} W/m/K   resistance L1/k1 = {L1/k1:.2e} m2K/W")
print(f"layer 2: {L2*1e3:.0f} mm, k = {k2:.0f} W/m/K   resistance L2/k2 = {L2/k2:.2e} m2K/W")
print(f"heat flux q = {q:.1f} W/m2")
print(f"\ninterface   T = {T[i_int]:.2f} K   (analytic {T_int:.2f})")
print(f"drop in layer 1: {Ti - T[i_int]:.2f} K,  drop in layer 2: {T[i_int] - To:.2f} K")
print(f"relative L2 error on the profile: {rel_L2:.2e}")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "temperature_field.png", "Temperature", "temperature (K)", cmap="inferno")
xs = np.linspace(0.0, L, 400)
comparison_figure(CASE_DIR, "temperature.png", "x (mm)", "temperature (K)",
                  lines=[(xs * 1e3, analytic_T(xs), "analytic")],
                  points=[(x * 1e3, T, "Z3ST (nodes)")],
                  decorate=lambda ax: ax.axvline(L1 * 1e3, color="#6a6a6a", lw=1.0, ls=":",
                                                 marker="", label="interface"))

errors = {
    "T_profile_L2": error_metric(rel_L2),
    "T_interface": metric(T[i_int], T_int),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
