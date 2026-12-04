#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: crp6_case3_ipyc_sic

Case 3 of the IAEA CRP-6 normal-operation benchmark (IAEA-TECDOC-1674,
Section 9.2, Tables 9.3 and 9.6): two bonded elastic spherical shells, inner
pyrocarbon (40 um) and silicon carbide (35 um), inner radius 350 um, internal
pressure 25 MPa, ambient pressure 0.1 MPa, no fluence. Quarter disk in the
axisymmetric r-z regime. In each layer the exact solution is the Lame one,

    u(rho) = A rho + B / rho^2
    sigma_rr = 3 K A - 4 G B / rho^3,   sigma_tt = 3 K A + 2 G B / rho^3,

with A, B of each layer fixed by the pressure on the two free surfaces and by
continuity of u and sigma_rr at the interface.

The script first checks the exact solver against the analytic values printed
in the report: cases 1 and 2 (single shells, 125.19 and 50.20 MPa) and case 3
(interface radial stress -18.8 MPa, tangential 8.8 MPa in the pyrocarbon and
104.4 MPa in the carbide). Then it compares the finite-element stress field
with the exact one.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import yaml

from z3st.utils.non_regression import case_paths, error_metric, finish, load_case, load_yaml
from z3st.utils.utils_extract_vtu import extract_field

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, _ = load_case(CASE_DIR)
radii = [float(r) for r in geom["radii"]]
layers = [load_yaml(CASE_DIR, f) for f in inp["materials"].values()]
with open(os.path.join(CASE_DIR, "boundary_conditions.yaml")) as f:
    bcs = yaml.safe_load(f)["mechanical"]
p_in = -next(float(bc["traction"]) for bc in bcs["ipyc"] if bc.get("region") == "inner")
p_out = -next(float(bc["traction"]) for bc in bcs["sic"] if bc.get("region") == "outer")

TOLERANCE = 1.0e-2


def lame(radii, layers, p_in, p_out=0.0):
    """Coefficients (K, G, A, B) of each layer of a bonded layered sphere."""
    KG = [
        (float(m["E"]) / (3 * (1 - 2 * float(m["nu"]))), float(m["E"]) / (2 * (1 + float(m["nu"]))))
        for m in layers
    ]
    n = len(layers)
    M, b = np.zeros((2 * n, 2 * n)), np.zeros(2 * n)
    M[0, :2], b[0] = [3 * KG[0][0], -4 * KG[0][1] / radii[0] ** 3], -p_in
    for i in range(n - 1):
        r, (K1, G1), (K2, G2) = radii[i + 1], KG[i], KG[i + 1]
        M[1 + 2 * i, 2 * i : 2 * i + 4] = [r, 1 / r**2, -r, -1 / r**2]
        M[2 + 2 * i, 2 * i : 2 * i + 4] = [3 * K1, -4 * G1 / r**3, -3 * K2, 4 * G2 / r**3]
    M[-1, -2:], b[-1] = [3 * KG[-1][0], -4 * KG[-1][1] / radii[-1] ** 3], -p_out
    x = np.linalg.solve(M, b)
    return [(K, G, x[2 * i], x[2 * i + 1]) for i, (K, G) in enumerate(KG)]


def exact(rho, radii, coeff):
    """sigma_rr and sigma_tt at the radii rho."""
    i = np.clip(np.searchsorted(radii, rho) - 1, 0, len(coeff) - 1)
    K, G, A, B = (np.array([c[j] for c in coeff])[i] for j in range(4))
    return 3 * K * A - 4 * G * B / rho**3, 3 * K * A + 2 * G * B / rho**3


def inner(radii, layers, layer=0):
    """sigma_rr and sigma_tt (MPa) at the inner surface of a layer, benchmark pressures."""
    rho = np.array([radii[layer] * (1 + 1e-12)])
    rr, tt = exact(rho, radii, lame(radii, layers, 25.0e6, 0.1e6))
    return rr[0] / 1e6, tt[0] / 1e6


# The exact solver against the analytic values of IAEA-TECDOC-1674, Section 9.2.3.
pyc, sic_mat = layers
assert abs(inner([350e-6, 385e-6], [sic_mat])[1] - 125.19) < 0.01  # case 1
assert abs(inner([350e-6, 440e-6], [pyc])[1] - 50.20) < 0.01  # case 2
assert abs(inner(radii, layers, 1)[0] + 18.8) < 0.05  # case 3, interface
assert abs(inner(radii, layers, 0)[1] - 8.8) < 0.05  # case 3, pyrocarbon
assert abs(inner(radii, layers, 1)[1] - 104.4) < 0.05  # case 3, carbide

coeff = lame(radii, layers, p_in, p_out)

# Stress components are ordered (r, theta, z). The azimuthal one is tangential
# everywhere; the spherical radial one is n.S.n with n = (r, 0, z) / rho.
r, z, _, S = extract_field(VTU_FILE, field_name="Stress (cells)")
S = S.reshape(-1, 3, 3)
rho = np.hypot(r, z)
n = np.stack([r / rho, np.zeros_like(rho), z / rho], axis=1)
rr_fe = np.einsum("ci,cij,cj->c", n, S, n)
tt_fe = S[:, 1, 1]
rr_ex, tt_ex = exact(rho, radii, coeff)

l2 = lambda a, b: np.sqrt(np.mean((a - b) ** 2)) / np.sqrt(np.mean(b**2))
err_tt, err_rr = l2(tt_fe, tt_ex), l2(rr_fe, rr_ex)
# Maximum tangential stress of each layer: at its inner surface. A maximum over cells
# picks the scatter, so average the cells of a thin band there and compare like with like.
band = 0.05 * (radii[1] - radii[0])
at_inner = [(rho > r) & (rho < r + band) for r in radii[:2]]
tt_max_fe = [tt_fe[m].mean() for m in at_inner]
tt_max_ex = [tt_ex[m].mean() for m in at_inner]
err_pyc, err_sic = (abs(fe - ex) / ex for fe, ex in zip(tt_max_fe, tt_max_ex))
print(f"[INFO] relative L2 error on sigma_tt: {err_tt:.3e}")
print(f"[INFO] relative L2 error on sigma_rr: {err_rr:.3e}")
print(
    f"[INFO] maximum tangential stress, SiC:  {tt_max_fe[1] / 1e6:.2f} MPa (band at the inner surface; exact at the surface {inner(radii, layers, 1)[1]:.2f})"
)
print(
    f"[INFO] maximum tangential stress, IPyC: {tt_max_fe[0] / 1e6:.2f} MPa (band at the inner surface; exact at the surface {inner(radii, layers, 0)[1]:.2f})"
)

rr = np.linspace(radii[0], radii[-1], 600)
ex_rr, ex_tt = exact(rr, radii, coeff)
plt.figure(figsize=(7, 5))
plt.plot(rho * 1e6, tt_fe * 1e-6, ".", color="#D55E00", ms=1, label=r"Z3ST $\sigma_{\theta\theta}$")
plt.plot(rho * 1e6, rr_fe * 1e-6, ".", color="#009E73", ms=1, label=r"Z3ST $\sigma_{rr}$")
plt.plot(rr * 1e6, ex_tt * 1e-6, "-", color="k", lw=1, label="exact")
plt.plot(rr * 1e6, ex_rr * 1e-6, "-", color="k", lw=1)
plt.xlabel(r"Radius ($\mu$m)")
plt.ylabel("Stress (MPa)")
plt.grid(True, linestyle="--", alpha=0.7)
plt.legend()
plt.tight_layout()
plt.savefig(os.path.join(CASE_DIR, "output", "stress_vs_radius.png"), dpi=200)

errors = {
    "L2_error_sigma_tt": error_metric(err_tt),
    "L2_error_sigma_rr": error_metric(err_rr),
    "max_sigma_tt_sic": error_metric(err_sic),
    "max_sigma_tt_ipyc": error_metric(err_pyc),
}
finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
