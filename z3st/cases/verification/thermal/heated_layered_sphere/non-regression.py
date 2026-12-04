#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: heated_layered_sphere

Steady conduction in a coated fuel particle: a kernel with a uniform volumetric
power q (input key `power_density`) inside four layers, fixed temperature on
the outer surface. Quarter disk in the axisymmetric r-z regime, material cards
of `materials/triso_*.yaml`, two of them with a temperature-dependent
conductivity.

With spherical symmetry the heat flux is known, q r / 3 in the kernel and
Q / (4 pi r^2) outside it (Q = q 4/3 pi Rk^3), so in each region the integral
of the conductivity is known,

    kernel:  int_{T(Rk)}^{T(r)} k dT = q (Rk^2 - r^2) / 6
    layer:   int_{T(ro)}^{T(r)} k dT = Q / (4 pi) (1 / r - 1 / ro),

and the temperature follows by inverting it, from the surface inwards. The
script also checks the power leaving the surface, which is what `power_density`
has to deliver.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
import yaml

from z3st.materials import triso
from z3st.utils.non_regression import case_paths, error_metric, finish, load_case, load_yaml, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, _ = load_case(CASE_DIR)
radii = [float(r) for r in geom["radii"]]
cards = [load_yaml(CASE_DIR, f) for f in inp["materials"].values()]
q = float(inp["power_density"][0])
with open(os.path.join(CASE_DIR, "boundary_conditions.yaml")) as f:
    T_s = float(yaml.safe_load(f)["thermal"]["opyc"][0]["temperature"])

TOLERANCE = 1.0e-3


def conductivity(card):
    """k(T) of a card: a number or a function of materials/triso.py."""
    k = card["k"]
    if isinstance(k, str):
        return getattr(triso, k.rsplit(".", 1)[1])
    return lambda T: float(k) + 0.0 * T


def invert(k, T0, theta):
    """T such that int_{T0}^{T} k dT = theta (theta >= 0), on a fine temperature grid."""
    if np.size(theta) == 0:
        return np.empty(0)
    T = np.linspace(T0, T0 + 500.0, 200001)
    kT = k(T)
    integral = np.concatenate([[0.0], np.cumsum(0.5 * (kT[1:] + kT[:-1]) * np.diff(T))])
    assert np.max(theta) < integral[-1]
    return np.interp(theta, integral, T)


def exact(rho):
    """Temperature at the radii rho, from the surface inwards."""
    Rk = radii[0]
    Q = q * 4.0 / 3.0 * np.pi * Rk**3
    T = np.empty_like(rho)
    T_out = T_s
    for i in range(len(radii) - 1, 0, -1):
        ri, ro, k = radii[i - 1], radii[i], conductivity(cards[i])
        m = (rho > ri) & (rho <= ro * (1 + 1e-12))
        T[m] = invert(k, T_out, Q / (4 * np.pi) * (1 / rho[m] - 1 / ro))
        T_out = invert(k, T_out, Q / (4 * np.pi) * (1 / ri - 1 / ro))
    m = rho <= Rk
    T[m] = invert(conductivity(cards[0]), T_out, q * (Rk**2 - rho[m] ** 2) / 6.0)
    return T


# The inversion against the closed form for constant conductivities.
_k = [3.0, 0.5, 4.0, 16.0, 4.0]
_cards, cards = cards, [{"k": v} for v in _k]
_Q = q * 4.0 / 3.0 * np.pi * radii[0] ** 3
_T0 = T_s + q * radii[0] ** 2 / (6 * _k[0])
_T0 += sum(_Q / (4 * np.pi * k) * (1 / ri - 1 / ro) for k, ri, ro in zip(_k[1:], radii, radii[1:]))
assert abs(exact(np.array([0.0]))[0] - _T0) < 1e-6
cards = _cards

grid = pv.read(VTU_FILE)
r, z = grid.points[:, 0], grid.points[:, 1]
rho = np.hypot(r, z)
T_fe = np.asarray(grid["Temperature"], float)
T_ex = exact(rho)
rise = T_ex.max() - T_s
err_inf = np.abs(T_fe - T_ex).max() / rise
print(
    f"[INFO] centre temperature: Z3ST {T_fe.max():.3f} K, exact {T_ex.max():.3f} K (surface {T_s:.2f} K)"
)
print(f"[INFO] max |T - T_exact| / (T_centre - T_surface): {err_inf:.3e}")

# Power leaving the particle, from the temperature gradient in the outer layer:
# Q = 4 pi k (T(ra) - T(rb)) / (1 / ra - 1 / rb) for a constant conductivity.
k_out = float(cards[-1]["k"])
ra, rb = radii[-2] + 0.25 * (radii[-1] - radii[-2]), radii[-1]
band = np.abs(rho - ra) < 0.02 * (rb - radii[-2])
Q_fe = 4 * np.pi * k_out * (T_fe[band].mean() - T_s) / (1 / rho[band].mean() - 1 / rb)
Q_ex = q * 4.0 / 3.0 * np.pi * radii[0] ** 3
print(f"[INFO] particle power: Z3ST {Q_fe * 1e3:.3f} mW, input {Q_ex * 1e3:.3f} mW")

rr = np.linspace(0.0, radii[-1], 800)
plt.figure(figsize=(7, 5))
plt.plot(rho * 1e6, T_fe, ".", color="#D55E00", ms=1, label="Z3ST")
plt.plot(rr * 1e6, exact(rr), "-", color="k", lw=1, label="exact")
for R in radii[:-1]:
    plt.axvline(R * 1e6, color="0.7", lw=0.5)
plt.xlabel(r"Radius ($\mu$m)")
plt.ylabel("Temperature (K)")
plt.grid(True, linestyle="--", alpha=0.7)
plt.legend()
plt.tight_layout()
plt.savefig(os.path.join(CASE_DIR, "output", "temperature_vs_radius.png"), dpi=200)

errors = {
    "Linf_T_over_rise": error_metric(err_inf),
    "T_centre": metric(T_fe.max(), T_ex.max(), rel=abs(T_fe.max() - T_ex.max()) / rise),
    "particle_power": metric(Q_fe, Q_ex),
}
finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
