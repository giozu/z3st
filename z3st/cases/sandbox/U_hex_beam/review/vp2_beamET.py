#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# vp2_beamET: beam_ET on VP1 and VP2 with the four cards, E(T) effect and sensitivities
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Bows w (mm) at 2.5, 3.0, 4.0 m, tip rotation (mrad), tip u_z (mm) and sigma_zz (MPa) at z = 3.0 m for
const, Sobolev, alpha_only and E_only cards, compared with the closed form (VP1: 1, 3.25, 12.25 mm;
VP2: x 4/3), and S of the VP2 bow at +-1 % of E, alpha, nu.
"""
import os, sys, json
import numpy as np, yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/VP1")
import beam_ET as be
from beam1d import case as case_mod
IAEA = IAEA_3D + "/VP1/1515Ti_Tdependent"
CARDS = {"const": None, "Sobolev": IAEA + "/1515Ti_Tdep_local.yaml", "alpha_only": IAEA + "/alpha_only/1515Ti_alpha_only.yaml", "E_only": IAEA + "/E_only/1515Ti_E_only.yaml"}
orig = be.card_functions; SC = {"E": 1.0, "A": 1.0}
be.card_functions = lambda mat: (lambda Ef, ef: ((lambda T: SC["E"] * Ef(T)), (lambda T: SC["A"] * ef(T))))(*orig(mat))
def run(case, card, dE=0.0, dA=0.0, dnu=0.0):
    c = case_mod.load_case(ROOT + "/" + case)
    if card: c.mat = yaml.safe_load(open(card))
    c.mat = dict(c.mat); c.mat["nu"] = float(c.mat["nu"]) * (1 + dnu)
    SC["E"], SC["A"] = 1 + dE, 1 + dA
    out = be.solve(c); SC["E"], SC["A"] = 1.0, 1.0
    zs = out["z_s"]; i = lambda z: int(np.argmin(np.abs(zs - z)))
    sg = out["sigma_zz_s"][:, i(3.0)] / 1e6
    return {"w2.5": out["w_y_s"][i(2.5)] * 1e3, "w3.0": out["w_y_s"][i(3.0)] * 1e3, "w4.0": out["w_y_s"][-1] * 1e3, "th": out["theta_y_s"][-1] * 1e3,
            "uz": out["u_z_s"][-1] * 1e3, "sig_max3": float(np.abs(sg).max()), "sig_min3": float(sg.min()), "sig_max3p": float(sg.max())}
res = {}
for case in ("VP1", "VP2"):
    for name, card in CARDS.items():
        res[case + "_" + name] = run(case, card)
        print(case, name, {k: round(v, 6) for k, v in res[case + "_" + name].items()})
cf = {"VP1": (1.0, 3.25, 12.25), "VP2": (4 / 3, 13 / 3, 49 / 3)}
for case in ("VP1", "VP2"):
    r = res[case + "_const"]; c = cf[case]
    print(case, "const vs closed form (um):", [round((r[k] - v) * 1e3, 2) for k, v in zip(("w2.5", "w3.0", "w4.0"), c)], " rel URP %.4f %%" % ((r["w4.0"] / c[2] - 1) * 100))
z3st_q1_urp = json.load(open(HERE + "/output/fig_data_vp2.json"))["Q1"]["w_mm"][2]   # Z3ST VP2 Q1 at 4.0 m (mm), fig_data_vp2.py
print("VP2 Z3ST Q1 vs beam_ET const at URP (um): %.1f" % ((z3st_q1_urp - res["VP2_const"]["w4.0"]) * 1e3))
d = 0.01
print("== S for VP2 (+-1 %), outputs w4.0, w2.5, th")
for card in ("const", "Sobolev"):
    for par, kw in (("E", "dE"), ("alpha", "dA"), ("nu", "dnu")):
        Fp = run("VP2", CARDS[card], **{kw: d}); Fm = run("VP2", CARDS[card], **{kw: -d}); F0 = res["VP2_" + card]
        print(" ", card, "S_" + par, {k: round((Fp[k] - Fm[k]) / (2 * d * F0[k]), 5) for k in ("w4.0", "w2.5", "th")})
r = res
print("VP2 effect of E(T): URP both / alpha_only = %.6f ; E_only / const = %.6f ; both/const = %.5f ; alpha_only/const = %.5f" % (r["VP2_Sobolev"]["w4.0"] / r["VP2_alpha_only"]["w4.0"], r["VP2_E_only"]["w4.0"] / r["VP2_const"]["w4.0"], r["VP2_Sobolev"]["w4.0"] / r["VP2_const"]["w4.0"], r["VP2_alpha_only"]["w4.0"] / r["VP2_const"]["w4.0"]))
print("VP2 effect of E(T) um at URP: both - alpha_only = %.2f ; E_only - const = %.2f" % ((r["VP2_Sobolev"]["w4.0"] - r["VP2_alpha_only"]["w4.0"]) * 1e3, (r["VP2_E_only"]["w4.0"] - r["VP2_const"]["w4.0"]) * 1e3))
print("VP1 effect of E(T): both - alpha_only = %.3f um" % ((r["VP1_Sobolev"]["w4.0"] - r["VP1_alpha_only"]["w4.0"]) * 1e3))
