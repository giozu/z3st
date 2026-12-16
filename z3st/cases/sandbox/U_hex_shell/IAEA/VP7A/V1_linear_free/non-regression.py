#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
# Author: Bianca Funaro
"""
Z3ST case: sandbox/U_hex_shell/IAEA/VP7A/V1_linear_free
VP7A ladder V1a: dose linear across the flats, D0 (1/2 - eta/F_mid), uniform
along z, free duct (Clamp_z on the base, in-plane rigid modes removed), Q2.
eps* is close to linear in eta, so the duct bends at constant curvature and is
almost stress-free (the cube root of 1 + S leaves a small non-linear part):
    kappa = -int eps* eta dA / I_eta ~ -d eps*/d eta,   w(z) = kappa z^2 / 2
w is measured from the base section (w - w(0)), the base being free to translate.
"""

import os
import sys

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(CASE_DIR))   # vp7a_post, vp7a_reference; vp7a_dose is ./vp7a_dose.py

from vp7a_post import check_bow  # noqa: E402

STATIONS = {"core_top": 2.5, "LRP": 3.0, "URP": 4.0}   # m
TOLERANCE = 1.0e-4

check_bow(CASE_DIR, STATIONS, TOLERANCE, "VP7A ladder V1a: linear dose, free duct, Q2",
          free_base=True, rot_stations={"mid": 2.0})
