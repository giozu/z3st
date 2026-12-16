#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
# Author: Bianca Funaro
"""
Z3ST case: sandbox/U_hex_shell/IAEA/VP7A
IAEA VP7A free swelling bow (IWGFR/75 EXAMPLE 7A, S/A 67 of EXAMPLE 5 at
100 dpa): one duct clamped at the bottom, dose D0 (1 - r^2/a^2) sin over the
core with the cut-off r = a across the section, S = 0.03 D/100, Q1.
Reference: plane-section beam with the section integral of eps*
(vp7a_reference.py):
    kappa(z) = -int eps* eta dA / I_eta,   w(z) = int_0^z (z - s) kappa(s) ds
  - section-mean bow along e at the core top, LRP and URP, and u_z at the top;
  - core middle: bow of the integrated section rotation (the section mean
    adds the eigenstrain shear there, see vp7a_post.py);
  - von Mises: tracked (gold only).
Q1 sits 0.04-0.06 % below the beam (Q2 in order2/: 2e-6 at the LRP and URP).
The IAEA participants are compared in vp7a_benchmark.py.
"""

import os

from vp7a_post import check_bow

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
STATIONS = {"core_top": 2.5, "LRP": 3.0, "URP": 4.0}   # m, IWGFR/75 EXAMPLE 1
TOLERANCE = 1.0e-3

check_bow(CASE_DIR, STATIONS, TOLERANCE, "IAEA VP7A, Q1: free swelling bow",
          rot_stations={"core_mid": 2.0})
