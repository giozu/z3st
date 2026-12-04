#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: particle_gas_pressure

Coatings of case 6 of the IAEA CRP-6 benchmark (IAEA-TECDOC-1674, Section 9.2:
IPyC 40 um, SiC 35 um, OPyC 40 um, inner radius 350 um, 3e25 n/m2), loaded by
the lumped gas model ``models.particle_gas`` in place of the prescribed
pressure: a 500 um UO2 kernel at 10.8 Mg/m3 with a 100 um buffer, half of it
open, 10 % FIMA at the end, 1273.15 K, all the fission gas released (0.31 atoms
per fission) and CO from the correlation of Proksch et al.

Two checks:

- the pressure written by the model against Eq. 9.3 and 9.16 of the report,
  evaluated here from the numbers above;
- the tangential stress at the inner surface of each layer against the
  one-dimensional reference of z3st/utils/layered_sphere.py under that
  pressure, on the fluence steps of the case (error in space).
"""

import os

import numpy as np
import yaml

from z3st.utils.layered_sphere import case_history, history_error, plot_history
from z3st.utils.non_regression import case_paths, error_metric, finish, tracked

CASE_DIR, _, OUT_JSON = case_paths(__file__)
TOLERANCE = 1.0e-2

with open(os.path.join(CASE_DIR, "input.yaml")) as f:
    inp = yaml.safe_load(f)
flux = 3.0e17  # (n/(m2 s)) fast_flux of the cards


def pressure(phi):
    """Eq. 9.3 with O/f from Eq. 9.16, against the fluence (Pa)."""
    t = np.asarray(phi, float) / flux
    burnup = np.interp(t, inp["time"], [0.0, 0.01, 0.04, 0.10])
    T = 1273.15
    oxygen = np.minimum((t / 86400.0) ** 2 * 10.0 ** (-0.21 - 8500.0 / T), 0.625)
    molar_volume = 0.27003 / 10800.0                  # (m3 per mole of U)
    free_to_kernel = 0.5 * ((350.0 / 250.0) ** 3 - 1.0)
    return (0.31 + oxygen) * burnup * 8.314462618 * T / (molar_volume * free_to_kernel)


gas = np.loadtxt(os.path.join(CASE_DIR, "output", "particle_gas.csv"), delimiter=",", skiprows=1)
expected = pressure(flux * gas[:, 0])
err_p = float(np.max(np.abs(gas[:, 5] - expected)) / expected.max())
print(f"[INFO] gas pressure: end of life {gas[-1, 5] / 1e6:.3f} MPa (formula {expected[-1] / 1e6:.3f}), "
      f"O/f {gas[-1, 4]:.4f}, history error {err_p:.3e}")

errors = {"history_gas_pressure": error_metric(err_p), "final_gas_pressure": tracked(float(gas[-1, 5]))}

same = case_history(CASE_DIR, pressure=pressure)
for name in same["names"]:
    err = history_error(same, name)
    print(f"[INFO] {name}: history error {err:.3e} on the same steps; "
          f"end of life {same['fe'][name][-1] / 1e6:.2f} MPa (reference {same['ref'][name][-1] / 1e6:.2f})")
    errors[f"history_sigma_tt_{name}"] = error_metric(err)
    errors[f"final_sigma_tt_{name}"] = tracked(same["fe"][name][-1])

plot_history(same, os.path.join(CASE_DIR, "output", "stress_vs_fluence.png"), "Coated particle under its own gas pressure")
finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
