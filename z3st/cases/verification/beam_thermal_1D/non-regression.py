#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Z3ST case: verification/beam_thermal_1D, regime beam with the heat solve along
the bar: uniform source q''' = lhr / A (W/m^3), T0 and T1 (K) at the ends, and
a transverse increment Delta T = G y (K) over the section (beam.temperature).
Constant E and alpha, symmetric section (Sx = Sy = Kxy = 0), free cantilever.

Reference::

    T(z)      = T0 + (T1 - T0) z / L + q''' z (L - z) / (2 k)                (K)
    u_z(z)    = alpha int_0^z (T_h - T_ref) dz                                   (m)
    theta_y'  = My* / Kyy = -alpha G,  w_y = -alpha G z^2 / 2,  w_x = 0,  N = Q = M = 0

T_h is the P1 heat solution, nodally exact here and linear between the nodes,
so u_z is checked against the trapezoidal integral of the exact nodal T; the
O(h^2) gap to alpha int (T - T_ref) dz of the continuous T (the heat
discretisation, not the beam) is recorded as ``u_z_tip_vs_continuous_T``.
"""

import os

import numpy as np

from z3st.utils.non_regression import case_hypotheses, case_paths, error_metric, finish, load_case, load_yaml, metric, tracked
from z3st.utils.utils_extract_xdmf import extract_field_xdmf

CASE_DIR, _, OUT_JSON = case_paths(__file__)
XDMF = os.path.join(CASE_DIR, "output", "fields.xdmf")
TOLERANCE = 1e-6

geom, inp, mat = load_case(CASE_DIR)
L = float(geom["Lx"])
bcs = {bc["region"]: float(bc["temperature"]) for bc in load_yaml(CASE_DIR, "boundary_conditions.yaml")["thermal"]["steel"]}
T0, T1 = bcs["bottom"], bcs["top"]
k, alpha, T_ref = (float(mat[key]) for key in ("k", "alpha", "T_ref"))
G = 20.0 / 0.075   # (K/m), beam.temperature = "20.0 * y / 0.075"
if inp["beam"]["temperature"] != "20.0 * y / 0.075":
    raise ValueError("beam.temperature changed: update G")

# section area of the hexagonal wall, exact: A = 6 (a_o^2 - a_i^2) sqrt(3) / 4
a_o = 0.5 * float(geom["section"]["D"])
a_i = a_o - 2.0 * float(geom["section"]["t"]) / np.sqrt(3.0)
A = 1.5 * np.sqrt(3.0) * (a_o**2 - a_i**2)
q = float(inp["lhr"][0]) / A


def reference(name, z):
    if name == "Temperature":
        return T0 + (T1 - T0) * z / L + q * z * (L - z) / (2 * k)
    if name == "u_z":   # trapezoids on the nodes z (sorted, from 0)
        dT = reference("Temperature", z) - T_ref
        return alpha * np.concatenate([[0.0], np.cumsum(0.5 * (dT[1:] + dT[:-1]) * np.diff(z))])
    if name == "theta_y":
        return -alpha * G * z
    if name == "w_y":
        return -alpha * G * z**2 / 2
    raise KeyError(name)


errors = {}
for name in ("Temperature", "u_z", "w_y", "theta_y"):
    x, _, _, val = extract_field_xdmf(XDMF, name)
    order = np.argsort(x)
    x, val = x[order], val[order]
    ref = reference(name, x)
    rel = float(np.max(np.abs(val - ref)) / np.max(np.abs(ref - (T_ref if name == "Temperature" else 0.0))))
    errors[f"{name}_tip"] = metric(val[-1], ref[-1], rel=rel)
    print(f"[RESULT] {name:<12} tip {val[-1]:+.6e}  ref {ref[-1]:+.6e}  max relative error = {rel:.3e}")

u_cont = alpha * ((T0 - T_ref) * L + (T1 - T0) * L / 2 + q * L**3 / (12 * k))   # alpha int_0^L (T - T_ref) dz
errors["u_z_tip_vs_continuous_T"] = tracked(abs(errors["u_z_tip"]["numerical"] - u_cont) / u_cont)
print(f"[INFO] u_z tip vs the continuous T: rel {errors['u_z_tip_vs_continuous_T']['numerical']:.3e} "
      f"(P1 heat solve, O(h^2))")

_, _, _, w_x = extract_field_xdmf(XDMF, "w_x")
_, _, _, w_y = extract_field_xdmf(XDMF, "w_y")
errors["w_x_vs_w_y"] = error_metric(np.max(np.abs(w_x)) / np.max(np.abs(w_y)))
for name in ("N", "M_y", "Q_y"):
    _, _, _, val = extract_field_xdmf(XDMF, name)
    # scale: the thermal resultants of the section, E alpha (T - T_ref) A and E alpha G I_yy (~1e5 N, ~1e3 N m)
    scale = 1.7e11 * alpha * A * (T1 - T_ref) if name == "N" else 1.7e11 * alpha * G * 2.5 * 0.075**3 * 0.003
    errors[name] = error_metric(np.max(np.abs(val)) / scale)
    print(f"[RESULT] {name:<12} max |.| / scale = {errors[name]['numerical']:.3e}")

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR, hypotheses=case_hypotheses(CASE_DIR))
