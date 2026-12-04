#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: crp6_case4b_creep

Case 4b of the IAEA CRP-6 normal-operation benchmark (IAEA-TECDOC-1674,
Section 9.2, Tables 9.4 and 9.6 to 9.8): IPyC 40 um on SiC 35 um, inner radius
350 um, fast fluence up to 3e25 n/m2 (E > 0.18 MeV). Quarter disk in the
axisymmetric r-z regime, quadratic displacement elements.

The pyrocarbon creeps and does not shrink. With a creep Poisson ratio of 0.5
its stress relaxes to the hydrostatic -25 MPa, and the carbide alone carries
the pressure: 139.34 MPa at its inner surface (Section 9.2.3.5).

Z3ST is compared with the one-dimensional reference solution of
z3st/utils/layered_sphere.py, built from the YAML files of this case. The
compared quantity is the one of the benchmark: the tangential stress at the
inner surface of each layer against the fluence. A history error is the largest
difference over the written steps, relative to the largest stress of the
history. Two references:

- on the fluence steps of the case with backward Euler, the scheme of Z3ST:
  the difference is the error in space, and it is the pass/fail check;
- converged in the fluence (steps twenty times finer, second order): the
  difference adds the time-stepping error of the case, recorded as a tracked
  value. The analytic values of the report are checked on this one.
"""

import os

from z3st.utils.layered_sphere import case_history, history_error, plot_history
from z3st.utils.non_regression import case_paths, error_metric, finish, tracked

CASE_DIR, _, OUT_JSON = case_paths(__file__)
TOLERANCE = 1.0e-2

same = case_history(CASE_DIR)
h = case_history(CASE_DIR, substeps=20, theta=0.5)

# The reference against the values of the report at the end of the relaxation.
ref_end = [h["surface"][n][-1] / 1e6 for n in h["names"]]
assert abs(ref_end[0] + 25.0) < 0.05 and abs(ref_end[1] - 139.34) < 0.05, ref_end

errors = {}
for name in h["names"]:
    err, err_time = history_error(same, name), history_error(h, name)
    print(
        f"[INFO] {name}: history error {err:.3e} on the same steps, {err_time:.3e} against the converged reference; "
        f"end of life {h['fe'][name][-1] / 1e6:.2f} MPa (converged reference {h['ref'][name][-1] / 1e6:.2f})"
    )
    errors[f"history_sigma_tt_{name}"] = error_metric(err)
    errors[f"history_with_time_error_{name}"] = tracked(err_time)
    errors[f"final_sigma_tt_{name}"] = tracked(h["fe"][name][-1])

plot_history(h, os.path.join(CASE_DIR, "output", "stress_vs_fluence.png"), "IAEA CRP-6 benchmark, case 4b")
finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
