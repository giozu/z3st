#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST non-regression script --.. ..- .-.. .-.. ---
# Author: Bianca Funaro
"""
Z3ST case: sandbox/U_hex_shell/IAEA/VP7A/V1_linear_clamped
VP7A ladder V1b: dose linear across the flats, D0 (1/2 - eta/F_mid), with the
axial shape sin(pi (z - 1.5)/1.0) of EXAMPLE 5 over the core; clamped base, Q2.
Beam (vp7a_reference.py), the cantilever of a free curvature:
    kappa(z) = -int eps* eta dA / I_eta,   w(L) = int_0^L (L - z) kappa(z) dz
The z-shape makes eps* incompatible, so small stresses remain at the core;
there the bow is checked on the integrated section rotation (vp7a_post.py).
"""

import os
import sys

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(CASE_DIR))   # vp7a_post, vp7a_reference; vp7a_dose is ./vp7a_dose.py

from vp7a_post import check_bow  # noqa: E402

STATIONS = {"core_top": 2.5, "LRP": 3.0, "URP": 4.0}   # m
TOLERANCE = 5.0e-4

check_bow(CASE_DIR, STATIONS, TOLERANCE, "VP7A ladder V1b: linear dose, core sine, clamped, Q2",
          rot_stations={"core_mid": 2.0})
