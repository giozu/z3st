#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
"""
Z3ST case: benchmarks/damage/pellet_power_ramp_2D_*

MOX pellet cross-section under a slow rise of the linear heat rate, rim held
at T_s. Two metrics have a hand value, because the intact pellet has the
parabolic temperature profile:

- T at the centre, final step: T_s + q'/(4 pi k);
- hoop stress at the rim at the first loaded step (3.0 kW/m, no damage yet):
  the profile (K dT0 / 4)(3 eta^2 - 1), K = alpha E / (1 - nu).

The damage metrics are tracked(): the first step with D > 0.5 and the damaged
area at the end of the ramp (thin crack with split: rankine, diffuse core
damage with split: amor). The onset is printed beside the Galileo-Rankine
value at the rim and at a depth 2 lc.
"""

import os

import numpy as np

from ramp import LHR_ONSET_BAND, LHR_ONSET_HAND, R, T_S, damaged_area, dT0, read_output, sigma_theta
from z3st.utils.non_regression import finish, metric, tracked

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(CASE_DIR, "output", "non-regression.json")
TOLERANCE = 1e-2

pts, tri, lhr, series = read_output()
x, y = pts[:, 0], pts[:, 1]
r = np.hypot(x, y)
errors = {}

# --.. ..- .-.. .-.. --- temperature at the centre, final step --.. ..- .-.. .-.. ---
T = np.ravel(series("Temperature")[-1])
T_c, T_c_hand = T[r.argmin()], T_S + dT0(lhr[-1])
print(f"[INFO] T centre at {lhr[-1]/1e3:.1f} kW/m: {T_c - 273.15:.2f} C (hand {T_c_hand - 273.15:.2f} C)")
errors["T_centre_final"] = metric(T_c, T_c_hand)

# --.. ..- .-.. .-.. --- rim hoop stress, first loaded step --.. ..- .-.. .-.. ---
# Stress is per cell (xx, xy, ., yx, yy, ...). The cells whose centroid lies
# in the outer 1 % of the radius are averaged after rotation to (r, theta),
# and compared with the hand profile averaged over the same centroids.
k1 = int(np.argmax(lhr > 0))
S = series("Stress")[k1]
cen = pts[tri].mean(1)
rc = np.hypot(cen[:, 0], cen[:, 1])
c, s = cen[:, 0] / rc, cen[:, 1] / rc
sth = S[:, 0] * s * s - 2.0 * S[:, 1] * s * c + S[:, 4] * c * c
rim = rc > 0.99 * R
sth_rim, sth_hand = sth[rim].mean(), sigma_theta(lhr[k1], rc[rim] / R).mean()
print(f"[INFO] sigma_theta at the rim at {lhr[k1]/1e3:.1f} kW/m: {sth_rim/1e6:.1f} MPa (hand {sth_hand/1e6:.1f} MPa)")
errors["sigma_theta_rim"] = metric(sth_rim, sth_hand)

# --.. ..- .-.. .-.. --- damage along the ramp --.. ..- .-.. .-.. ---
Dser = [np.ravel(D) for D in series("Damage")]
onset = np.nan
for q, D in zip(lhr, Dser):
    print(f"[INFO] q' = {q/1e3:5.2f} kW/m  D_max = {D.max():.3f}  area D>0.5 = {100*damaged_area(pts, tri, D):.2f} %")
    if np.isnan(onset) and D.max() > 0.5:
        onset = q
print(f"[INFO] first step with D > 0.5: {onset/1e3:.2f} kW/m. Galileo-Rankine at the rim "
      f"{LHR_ONSET_HAND/1e3:.2f} kW/m, at a depth 2 lc {LHR_ONSET_BAND/1e3:.2f} kW/m")

errors["lhr_onset"] = tracked(onset)
errors["damaged_area_final"] = tracked(damaged_area(pts, tri, Dser[-1]))

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)
