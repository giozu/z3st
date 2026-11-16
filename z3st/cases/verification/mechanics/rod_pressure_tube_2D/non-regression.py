#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: rod_pressure_tube_2D

Open-ended tube closed on a fixed amount of ideal gas (models.rod_pressure).
The gas fills the bore of the tube and a plenum of constant volume, so the
pressure is not an input: it is the solution of

    p = n R T / (V_plenum + pi (Ri + u)^2 Lz + pi Ri^2 eps_z Lz),
    u     = p Ri / E * ((Ro^2 + Ri^2) / (Ro^2 - Ri^2) + nu)  (Lamé, sigma_zz = 0)
    eps_z = -2 nu p Ri^2 / (E (Ro^2 - Ri^2))                 (Poisson shortening)

The tube is deliberately compliant, so the bore volume grows by several per
cent and the pressure is well below the rigid-tube value n R T / V_0.
"""

import os

import numpy as np

from z3st.utils.non_regression import case_paths, finish, line, load_case, metric

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
geom, inp, mat = load_case(CASE_DIR)

Ri, Ro, Lz = float(geom["Ri"]), float(geom["Ro"]), float(geom["Lz"])
E, nu = float(mat["E"]), float(mat["nu"])
cfg = inp["models"]["rod_pressure"]
n, V_pl = float(cfg["gas_moles"]), float(cfg["plenum_volume"])
T_gas = 600.0          # (K) Dirichlet value in boundary_conditions.yaml
R_GAS = 8.314462618

TOLERANCE = 1.0e-2

# --.. ..- .-.. .-.. --- analytic solution --.. ..- .-.. .-.. ---
compliance = Ri / E * ((Ro**2 + Ri**2) / (Ro**2 - Ri**2) + nu)   # u_r(Ri) per unit pressure


axial = -2.0 * nu * Ri**2 / (E * (Ro**2 - Ri**2))                 # eps_z per unit pressure


def volume(p):
    return V_pl + np.pi * (Ri + compliance * p) ** 2 * Lz + np.pi * Ri**2 * axial * p * Lz


p_rigid = n * R_GAS * T_gas / volume(0.0)
p_ana = p_rigid
for _ in range(200):                      # contraction: converges in a few iterations
    p_ana = n * R_GAS * T_gas / volume(p_ana)
V_ana = volume(p_ana)
print(f"[INFO] rigid-tube pressure {p_rigid:.6e} Pa, analytic pressure {p_ana:.6e} Pa "
      f"({100 * (p_ana / p_rigid - 1):.2f} %)")

# --.. ..- .-.. .-.. --- numerical results --.. ..- .-.. .-.. ---
row = np.loadtxt(os.path.join(CASE_DIR, "output", "rod_pressure.csv"), delimiter=",", skiprows=1, ndmin=2)[-1]
T_num, V_num, p_num = row[3], row[4], row[5]

z_mid = 0.5 * Lz
dz = Lz / 40
r_s, sigma_tt = line(VTU_FILE, "Stress (cells)", component=4, y=z_mid, z=0.0, tol=0.6 * dz)
_, sigma_rr = line(VTU_FILE, "Stress (cells)", component=0, y=z_mid, z=0.0, tol=0.6 * dz)
lame = p_ana * Ri**2 / (Ro**2 - Ri**2)
sigma_tt_ana = lame * (1 + Ro**2 / r_s**2)
sigma_rr_ana = lame * (1 - Ro**2 / r_s**2)


def rel_l2(num, ref):
    return np.sqrt(np.mean((num - ref) ** 2)) / np.sqrt(np.mean(ref**2))


errors = {
    "pressure": metric(p_num, p_ana),
    "free_volume": metric(V_num, V_ana),
    "gas_temperature": metric(T_num, T_gas),
    "L2_sigma_tt": metric(np.mean(sigma_tt), np.mean(sigma_tt_ana), rel=rel_l2(sigma_tt, sigma_tt_ana)),
    "L2_sigma_rr": metric(np.mean(sigma_rr), np.mean(sigma_rr_ana), rel=rel_l2(sigma_rr, sigma_rr_ana)),
}

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
