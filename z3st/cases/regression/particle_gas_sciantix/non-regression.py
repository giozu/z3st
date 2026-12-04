#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: particle_gas_sciantix

As verification/mechanics/particle_gas_pressure, with the released fraction of
the fission gas computed by SCIANTIX (``release: sciantix``) at the kernel
temperature and fission rate, in place of a complete release.

There is no closed form for the release. The pass/fail check is that the
pressure stays between its two bounds, no release and complete release
(IAEA-TECDOC-1674, Eq. 9.3 and 9.16, evaluated here). The released fraction,
the pressure and the stresses at the end are protected by the gold.
"""

import os

import numpy as np

from z3st.utils.layered_sphere import case_history
from z3st.utils.non_regression import case_paths, error_metric, finish, tracked

CASE_DIR, _, OUT_JSON = case_paths(__file__)
TOLERANCE = 1.0e-6

gas = np.loadtxt(os.path.join(CASE_DIR, "output", "particle_gas.csv"), delimiter=",", skiprows=1)
t, burnup, T, release, oxygen, p = gas.T


def bound(released):
    molar_volume = 0.27003 / 10800.0                  # (m3 per mole of U)
    free_to_kernel = 0.5 * ((350.0 / 250.0) ** 3 - 1.0)
    o = np.minimum((t / 86400.0) ** 2 * 10.0 ** (-0.21 - 8500.0 / T), 0.625)
    return (released * 0.31 + o) * burnup * 8.314462618 * T / (molar_volume * free_to_kernel)


low, high = bound(0.0), bound(1.0)
outside = float(np.max(np.maximum(np.maximum(low - p, p - high), 0.0)) / high.max())
print(f"[INFO] end of life: release {release[-1]:.4f}, pressure {p[-1] / 1e6:.3f} MPa "
      f"(bounds {low[-1] / 1e6:.3f} and {high[-1] / 1e6:.3f} MPa)")

errors = {
    "pressure_outside_bounds": error_metric(outside),
    "final_release": tracked(float(release[-1])),
    "final_gas_pressure": tracked(float(p[-1])),
}
h = case_history(CASE_DIR, pressure=lambda phi: np.interp(phi, 3.0e17 * t, p))
for name in h["names"]:
    errors[f"final_sigma_tt_{name}"] = tracked(h["fe"][name][-1])
    print(f"[INFO] {name}: tangential stress at the inner surface, end of life {h['fe'][name][-1] / 1e6:.2f} MPa")

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
