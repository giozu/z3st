#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
# Author: Bianca Funaro
"""
Z3ST case: sandbox/U_hex_shell/IAEA/VP7A/V0_uniform
VP7A ladder V0: uniform dose D0 = 100 dpa (S = 3 %) on a free duct (Clamp_z
on the base, in-plane rigid modes removed). The duct takes its eigenstrain:
    u = eps* x + rigid motion,   sigma = 0,   eps* = (1 + S)^(1/3) - 1
  - flat-to-flat growth eps* F_out and axial growth eps* H;
  - von Mises max / (E eps*) against zero.
u is linear in x, so Q1 is exact up to round-off.
"""

import os
import sys

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(CASE_DIR))   # vp7a_post, vp7a_reference; vp7a_dose is ./vp7a_dose.py

from vp7a_post import check_free  # noqa: E402

TOLERANCE = 1.0e-6

check_free(CASE_DIR, TOLERANCE)
