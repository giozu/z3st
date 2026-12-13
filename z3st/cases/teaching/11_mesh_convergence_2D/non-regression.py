#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/11_mesh_convergence_2D  --  steady conduction through the
wall of a thick cylinder, axisymmetric.

    (1/r) d/dr (r k dT/dr) = 0,   T(Ri) = T_i,   T(Ro) = T_o

    T(r) = T_i + (T_o - T_i) ln(r/Ri) / ln(Ro/Ri)

The profile is not a polynomial, so the finite-element solution has an error
that depends on the mesh. convergence.py measures how it falls with the
element size.
"""

import numpy as np
from reference import analytic_T, profile_error, setup

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, error_metric, finish

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
Ri, Ro, Ti, To = setup(CASE_DIR)
TOLERANCE = 5e-3

r, T, err = profile_error(VTU_FILE, CASE_DIR)

print(f"\ncylinder Ri = {Ri*1e3:.0f} mm, Ro = {Ro*1e3:.0f} mm, T_i = {Ti:.0f} K, T_o = {To:.0f} K")
print(f"{len(r) - 1} elements across the wall")
print("\n   r (mm)    T (K)   analytic (K)")
for rj, Tj in zip(r, T):
    print(f"   {rj*1e3:6.1f}  {Tj:7.2f}   {analytic_T(rj, Ri, Ro, Ti, To):7.2f}")
print(f"\nRMS error / (T_i - T_o): {err:.2e}")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "temperature_field.png", "Temperature", "temperature (K)", cmap="inferno",
             axes=("r (m)", "z (m)"))
rs = np.linspace(Ri, Ro, 200)
comparison_figure(CASE_DIR, "temperature.png", "r (mm)", "temperature (K)",
                  lines=[(rs * 1e3, analytic_T(rs, Ri, Ro, Ti, To), "analytic")],
                  points=[(r * 1e3, T, "Z3ST (nodes)")])

errors = {"T_profile_rms": error_metric(err)}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
