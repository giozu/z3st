#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
# Author: Bianca Funaro
"""
Z3ST case: sandbox/U_hex_shell/IAEA/VP7A/order2
IAEA VP7A as ../ with second-order displacement (Q2): same beam reference and
stations. Q2 matches the beam to 2e-6 at the LRP and URP and 1.5e-4 at the
core top (kink of the axial dose shape at z = 2.5 m).
"""

import os
import sys

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(CASE_DIR))   # vp7a_post, vp7a_reference; vp7a_dose is ./vp7a_dose.py

from vp7a_post import check_bow  # noqa: E402

STATIONS = {"core_top": 2.5, "LRP": 3.0, "URP": 4.0}   # m, IWGFR/75 EXAMPLE 1
TOLERANCE = 5.0e-4

check_bow(CASE_DIR, STATIONS, TOLERANCE, "IAEA VP7A, Q2: free swelling bow",
          rot_stations={"core_mid": 2.0})
