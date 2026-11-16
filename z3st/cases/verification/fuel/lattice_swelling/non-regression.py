#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: verification/fuel/lattice_swelling

Lattice swelling of spent fuel from alpha self-irradiation
(materials.fuel_swelling.alpha_lattice_swelling), on a block free to expand from
a corner. The dose is a list with one value per time step; at the last step

    Δa/a0 = A (1 - exp(-B dpa)),    u_x(x = Lx) = (Δa/a0) Lx,    σ = 0

The dose of the last step is chosen on the rising part of the curve, so a wrong
step index or a wrong rate constant changes the result.
"""
import os

import numpy as np
import yaml

from z3st.utils.non_regression import case_paths, finish, metric
from z3st.utils.utils_extract_vtu import extract_field

CASE_DIR, VTU_FILE, OUT_JSON = case_paths(__file__)
VTU_FILE = os.path.join(CASE_DIR, "output", "fields_0002.vtu")   # last of the three steps
with open(os.path.join(CASE_DIR, "geometry.yaml")) as f:
    Lx = float(yaml.safe_load(f)["Lx"])
with open(os.path.join(CASE_DIR, "fuel.yaml")) as f:
    mat = yaml.safe_load(f)
E, nu = float(mat["E"]), float(mat["nu"])
A, B = float(mat["lattice_swelling_max"]), float(mat["lattice_swelling_rate"])
dose = float(mat["alpha_dose"][-1])

eps = A * (1.0 - np.exp(-B * dose))
K = E / (3.0 * (1.0 - 2.0 * nu))
TOLERANCE = 1e-2

_, _, _, u = extract_field(VTU_FILE, field_name="Displacement")
ux_num = float(np.max(u[:, 0]))
_, _, _, vm = extract_field(VTU_FILE, field_name="VonMises (cells)")
_, _, _, ph = extract_field(VTU_FILE, field_name="Hydrostatic (cells)")
vm_num, ph_num = float(np.mean(np.abs(vm))), float(np.mean(np.abs(ph)))

print(f"[INFO] dose {dose} dpa → Δa/a0 = {eps:.6e} (saturation {A:.3e})")
print(f"[INFO] u_x(max): numerical = {ux_num:.6e} m, analytical = {eps * Lx:.6e} m")


def residual(value):
    return {"numerical": value, "reference": 0.0, "abs_error": value,
            "rel_error": float(value / (3.0 * K * eps))}


errors = {
    "u_x_free": metric(ux_num, eps * Lx),
    "stress_free_residual": residual(vm_num),
    "hydrostatic_free_residual": residual(ph_num),
}
finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
