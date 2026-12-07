#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Section hook of the IAEA ducts for regime: beam. The section sums are those of
U_hex_shell/beamFEM/beam_timoshenko_fx.py (T, card and
geometry of the IAEA case folder named by the card key ``iaea_case``).
"""

import os
import sys

import numpy as np

U_HEX_SHELL = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                            "..", "..", "U_hex_shell"))
sys.path.insert(0, os.path.join(U_HEX_SHELL, "beamFEM"))
import beam_timoshenko_fx as bt  # noqa: E402

IAEA = bt.IAEA
_CACHE = {}


def iaea(case):
    """(cfg, mat, closed form, section sums on the z levels of the script, height) of an IAEA case."""
    if case not in _CACHE:
        cfg, mat, m, T_field, fr, cf = bt._resolve(os.path.join(IAEA, case))
        _CACHE[case] = cfg, mat, cf, bt.section_sums(mat, m, T_field, fr), fr["H"]
    return _CACHE[case]


def section(z, material):
    """Section data at z (m), see z3st/models/beam_model.py."""
    sec = iaea(material["iaea_case"])[3]
    if z.min() < sec["z"][0] or z.max() > sec["z"][-1] + 1e-9:
        raise ValueError("mesh longer than the IAEA duct")
    return {k: np.interp(z, sec["z"], sec[k]) for k in ("EA", "S", "EI", "GA", "N", "M")}
