#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: teaching/10_hyperelastic_bar_3D  --  a rubber bar in uniaxial
tension at large strain, compressible Neo-Hookean law.

    psi(F) = mu/2 (tr C - 3) - mu ln J + lambda/2 (ln J)^2

The deformation is uniform, F = diag(l1, l2, l2), J = l1 l2^2. The first
Piola-Kirchhoff stress P = d psi / dF is diagonal:

    P_ii = mu (l_i - 1/l_i) + lambda ln J / l_i

The traction is applied per unit undeformed area, so P_11 = t, and the lateral
faces are free, P_22 = 0. The two equations give the stretches l1 and l2.
The Cauchy stress is sigma_11 = t l1 / J = t / l2^2.
"""

import numpy as np
from scipy.optimize import fsolve

from z3st.utils.case_figures import comparison_figure, domain_figure, field_figure
from z3st.utils.non_regression import case_paths, finish, load_case, load_yaml, metric
from z3st.utils.utils_extract_vtu import extract_displacement, extract_field

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, mat = load_case(CASE_DIR)
bcs = load_yaml(CASE_DIR, "boundary_conditions.yaml")["mechanical"]["rubber"]

Lx, Ly = float(geom["Lx"]), float(geom["Ly"])
E, nu = float(mat["E"]), float(mat["nu"])
mu = E / (2 * (1 + nu))
lmbda = E * nu / ((1 + nu) * (1 - 2 * nu))
t = next(float(b["traction"]) for b in bcs if b["type"] == "Neumann")
TOLERANCE = 1e-3


def equations(stretches, t):
    l1, l2 = stretches
    lnJ = np.log(l1 * l2**2)
    return [mu * (l1 - 1 / l1) + lmbda * lnJ / l1 - t,
            mu * (l2 - 1 / l2) + lmbda * lnJ / l2]


l1, l2 = fsolve(equations, [1.0 + t / E, 1.0 - nu * t / E], args=(t,), xtol=1e-14)
sigma_ref = t / l2**2

x, y, z, u = extract_displacement(VTU_FILE)
tip = np.abs(x - Lx) < 1e-9
side = tip & (np.abs(y - Ly) < 1e-9)
l1_fe = 1 + u[tip, 0].mean() / Lx
l2_fe = 1 + u[side, 1].mean() / Ly
_, _, _, S = extract_field(VTU_FILE, field_name="Stress (cells)")
sigma_fe = S[:, 0].mean()

print(f"\nNeo-Hookean: mu = {mu/1e6:.3f} MPa, lambda = {lmbda/1e6:.3f} MPa;  nominal traction t = {t/1e6:.2f} MPa")
print(f"\naxial stretch      l1 = {l1_fe:.5f}   (closed form {l1:.5f};  linear elasticity {1 + t/E:.5f})")
print(f"lateral stretch    l2 = {l2_fe:.5f}   (closed form {l2:.5f};  linear elasticity {1 - nu*t/E:.5f})")
print(f"volume ratio       J  = {l1_fe*l2_fe**2:.5f}   (closed form {l1*l2**2:.5f})")
print(f"Cauchy stress sigma_xx = {sigma_fe/1e6:.4f} MPa   (closed form t/l2^2 = {sigma_ref/1e6:.4f} MPa)")

# --.. figures --..
domain_figure(CASE_DIR)
field_figure(CASE_DIR, "displacement_field.png",
             lambda g: np.asarray(g.point_data["Displacement"])[:, 0],
             "axial displacement u_x (m), true scale", warp=1.0)
loads = np.linspace(0.0, 1.3 * t, 60)
l1_curve = [fsolve(equations, [1.0 + s / E, 1.0 - nu * s / E], args=(s,), xtol=1e-14)[0] for s in loads]
comparison_figure(CASE_DIR, "stretch.png", "axial stretch (-)", "nominal traction (MPa)",
                  lines=[(l1_curve, loads / 1e6, "Neo-Hookean, closed form"),
                         (1.0 + loads / E, loads / 1e6, "linear elasticity")],
                  points=[([l1_fe], [t / 1e6], "Z3ST")])

errors = {
    "axial_stretch": metric(l1_fe, l1),
    "lateral_stretch": metric(l2_fe, l2),
    "cauchy_stress_xx": metric(sigma_fe, sigma_ref),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
