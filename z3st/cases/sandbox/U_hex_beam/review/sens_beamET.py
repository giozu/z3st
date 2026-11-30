#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# sens_beamET: beam_ET sensitivities S = d ln F / d ln p at +-1 % of E, alpha and nu
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Central differences (+-1 %) of the beam_ET outputs (w mm, u_z mm, theta mrad, max sigma_zz MPa, GA N,
EI N m^2) on VP1 for the constant card and the T-dependent card; p scales E(T) and alpha(T) as a factor
and nu directly. Then the closed-form Timoshenko cantilever shear share and S_nu, S_E, S_l.
Writes output/sens_beamET.json.
"""
import os, sys, copy, json
import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
OUT = os.path.join(HERE, "output")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/VP1")
import beam_ET as be
from beam1d import case as case_mod

TD = IAEA_3D + "/VP1/1515Ti_Tdependent/1515Ti_Tdep_local.yaml"
orig = be.card_functions
SC = {"E": 1.0, "A": 1.0}
def patched(mat):
    Ef, ef = orig(mat)
    return (lambda T: SC["E"] * Ef(T)), (lambda T: SC["A"] * ef(T))
be.card_functions = patched

def run(card, dE=0.0, dA=0.0, dnu=0.0):
    c = case_mod.load_case(be.CASE_DIR)
    if card:
        c.mat = yaml.safe_load(open(card))
    c.mat = dict(c.mat)
    c.mat["nu"] = float(c.mat["nu"]) * (1.0 + dnu)
    SC["E"], SC["A"] = 1.0 + dE, 1.0 + dA
    out = be.solve(c)
    SC["E"], SC["A"] = 1.0, 1.0
    zs = out["z_s"]
    i = lambda z: int(np.argmin(np.abs(zs - z)))
    F = {"w_tip_mm": out["w_y_s"][-1] * 1e3, "w_2.5_mm": out["w_y_s"][i(2.5)] * 1e3, "uz_tip_mm": out["u_z_s"][-1] * 1e3,
         "theta_tip_mrad": out["theta_y_s"][-1] * 1e3,
         "max_abs_sigma_zz_MPa": float(np.abs(out["sigma_zz_s"]).max() / 1e6)}
    s = out["sums"]
    F["GA_N"] = float(s["GA"][0]); F["EI_Nm2"] = float(s["Kyy"][0]); F["EA_N"] = float(s["EA"][0])
    return F

res = {}
d = 0.01
for name, card in (("const", None), ("Sobolev", TD)):
    F0 = run(card)
    print("==", name, {k: round(v, 6) for k, v in F0.items()})
    res[name] = {"F0": F0, "S": {}}
    for par, kw in (("E", "dE"), ("alpha", "dA"), ("nu", "dnu")):
        Fp = run(card, **{kw: +d}); Fm = run(card, **{kw: -d})
        S = {}
        for k in ("w_tip_mm", "w_2.5_mm", "uz_tip_mm", "theta_tip_mrad", "max_abs_sigma_zz_MPa", "GA_N", "EI_Nm2"):
            S[k] = (Fp[k] - Fm[k]) / (2 * d * F0[k]) if abs(F0[k]) > 1e-12 else float("nan")
        res[name]["S"][par] = S
        print("  S_%-5s" % par, {k: round(v, 5) for k, v in S.items()})
json.dump(res, open(OUT + "/sens_beamET.json", "w"), indent=1)

# loaded cantilever: tip force, Timoshenko closed form w = F l^3/(3 EI) + F l/(k_s G A); sensitivities of w to E, nu, length
F0 = res["const"]["F0"]
EI, GA = F0["EI_Nm2"], F0["GA_N"]
print("EI = %.4e, GA = %.4e (k_s 0.5)" % (EI, GA))
nu = 0.3
for l in (4.0, 1.0, 0.5):
    b, s_ = l ** 3 / (3 * EI), l / GA
    w = b + s_
    Sn = (s_ / w) * nu / (1 + nu)          # d ln w / d ln nu, shear part ~ (1 + nu)
    SE = -1.0                              # both parts ~ 1/E
    Sl = (3 * b + s_) / w                  # d ln w / d ln l
    print("l=%.1f m: shear/bending = %.4f, shear share of w = %.4f, S_nu = %.5f, S_E = %.1f, S_l = %.3f, Phi = %.3f" % (l, s_ / b, s_ / w, Sn, SE, Sl, 12 * EI / (GA * l ** 2)))
