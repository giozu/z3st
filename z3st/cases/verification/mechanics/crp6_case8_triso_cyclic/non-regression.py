#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: crp6_case8_triso_cyclic

Case 8 of the IAEA CRP-6 normal-operation benchmark (IAEA-TECDOC-1674,
Section 9.2, Tables 9.5 and 9.6 to 9.8): IPyC 40 um, SiC 35 um, OPyC 40 um, inner radius
350 um, fast fluence up to 3e25 n/m2 (E > 0.18 MeV). Quarter disk in the
axisymmetric r-z regime, quadratic displacement elements.

As case 6 with ten temperature cycles: 873 K, a linear rise to 1273 K, and
back to 873 K. The layers are stress-free at 873 K, the pyrocarbon creep
coefficient follows the temperature (correlation (d) of Table 9.8), its
dimensional change is correlation (c), and the pressure follows Table 9.7. The
report lets the pressure drop over 0.01e25 n/m2 at the end of each cycle and
allows the same for the temperature, which is what the case does. The report
gives curves only (Fig. 9.16): read from them, the IPyC peaks near 228 MPa
around 0.75e25 n/m2 and the SiC goes down to about -410 MPa. The reference
below gives 229.6 and -417.4 MPa.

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

plot_history(h, os.path.join(CASE_DIR, "output", "stress_vs_fluence.png"), "IAEA CRP-6 benchmark, case 8")
finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
