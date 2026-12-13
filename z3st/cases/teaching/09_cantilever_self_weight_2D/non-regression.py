#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/09_cantilever_self_weight_2D  --  a cantilever beam bent by
its own weight, in plane strain.

Beam theory, per unit depth: load q = rho g H, second moment I = H^3/12, and
E' = E/(1 - nu^2) in plane strain. The tip deflection is

    bending (Euler-Bernoulli)   q L^4 / (8 E' I)
    shear   (Timoshenko)        q L^2 / (2 kappa G H),   kappa = 5/6

The largest bending stress, at the built-in end, is 6 M/H^2 with M = q L^2/2.
"""

import numpy as np
import pyvista as pv

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, finish, load_case, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, mat = load_case(CASE_DIR)

L, H = float(geom["Lx"]), float(geom["Ly"])
E, nu, rho = float(mat["E"]), float(mat["nu"]), float(mat["rho"])
g = float(inp["mechanical"]["gravity"])
TOLERANCE = 1e-2

q = rho * g * H
E_ps = E / (1 - nu**2)
G = E / (2 * (1 + nu))
w_bending = q * L**4 / (8 * E_ps * H**3 / 12)
w_shear = q * L**2 / (2 * (5 / 6) * G * H)
w_ref = w_bending + w_shear
sigma_ref = 6 * (q * L**2 / 2) / H**2



def beam_deflection(s):
    """Deflection of the axis at the distance s from the built-in end:
    bending (Euler-Bernoulli) plus shear (Timoshenko)."""
    return q / (24 * E_ps * H**3 / 12) * s**2 * (6 * L**2 - 4 * L * s + s**2) \
        + q / ((5 / 6) * G * H) * (L * s - s**2 / 2)


grid = pv.read(VTU_FILE)
x, y = grid.points[:, 0], grid.points[:, 1]
u = np.asarray(grid.point_data["Displacement"])
S = np.asarray(grid.point_data["Stress (points)"]).reshape(-1, 3, 3)

axis = np.abs(y - H / 2) < 1e-9
order = np.argsort(x[axis])
x_ax, w_ax = x[axis][order], -u[axis, 1][order]
w_tip = w_ax[-1]

# bending stress on the top fibre, one beam height away from the built-in end
i_top = int(np.argmin(np.hypot(x - H, y - H)))
sigma_top = S[i_top, 0, 0]
sigma_top_ref = 6 * (q * (L - H) ** 2 / 2) / H**2

print(f"\nbeam L = {L:.1f} m, H = {H*1e3:.0f} mm, weight per unit length and depth q = {q:.0f} N/m2")
print(f"\ntip deflection   {w_tip*1e6:.2f} um")
print(f"   beam theory   {w_ref*1e6:.2f} um  = bending {w_bending*1e6:.2f} + shear {w_shear*1e6:.2f}")
print("\ndeflection along the axis:")
for xx in (0.25, 0.5, 0.75, 1.0):
    j = int(np.argmin(np.abs(x_ax - xx * L)))
    s = x_ax[j]
    w_th = beam_deflection(s)
    print(f"   x = {s:.2f} m   {w_ax[j]*1e6:6.2f} um   (beam theory {w_th*1e6:6.2f})")
print(f"\nbending stress on the top fibre at x = H: {sigma_top/1e6:.3f} MPa   (beam theory {sigma_top_ref/1e6:.3f})")
print(f"at the built-in end beam theory gives {sigma_ref/1e6:.3f} MPa")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "stress_field.png",
             lambda g: np.asarray(g.point_data["Stress (points)"]).reshape(-1, 3, 3)[:, 0, 0] / 1e6,
             "bending stress sigma_xx (MPa), displacement x 1000", warp=1000.0, cmap="RdBu_r")
comparison_figure(CASE_DIR, "deflection.png", "x (m)", "vertical displacement of the axis (um)",
                  lines=[(x_ax, -beam_deflection(x_ax) * 1e6, "beam theory")],
                  points=[(x_ax, -w_ax * 1e6, "Z3ST (nodes)")])

errors = {
    "tip_deflection": metric(w_tip, w_ref),
    "sigma_xx_top_fibre": metric(sigma_top, sigma_top_ref),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
