#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# sums_beamET: beam_ET section sums at z = 0, 2, 4 m
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
EA (N), Sx, Sy (N m), Kxx, Kyy (N m^2), GA (N), the neutral-axis shift Sy / EA (mm) and max sigma_zz
(MPa) for the const and Sobolev cards (VP1).
"""
import os, sys
import numpy as np, yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/VP1")
import beam_ET as be
from beam1d import case as case_mod
TD = IAEA_3D + "/VP1/1515Ti_Tdependent/1515Ti_Tdep_local.yaml"
for name, card in (("const", None), ("Sobolev", TD)):
    c = case_mod.load_case(be.CASE_DIR)
    if card: c.mat = yaml.safe_load(open(card))
    out = be.solve(c); zs = out["z_s"]; s = out["sums"]
    for z in (0.0, 2.0, 4.0):
        i = int(np.argmin(np.abs(zs - z)))
        print(name, "z=%.1f EA=%.4e Sx=%.3e Sy=%.4e Kxx=%.4e Kyy=%.4e GA=%.4e  shift Sy/EA=%.3f mm  max|sigma_zz|=%.3f MPa" % (z, s["EA"][i], s["Sx"][i], s["Sy"][i], s["Kxx"][i], s["Kyy"][i], s["GA"][i], s["Sy"][i] / s["EA"][i] * 1e3, np.abs(out["sigma_zz_s"][:, i]).max() / 1e6))
