#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# chain_beamET: beam_ET chain table: eps*, M*, EI, kappa, bows for the four material cards, and S
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
For const, E_only, alpha_only and both cards on VP1 and VP2, at z = 3.0 m: mean and slope of the
eigenstrain eps* = alpha(T) (T - Tref) (-; slope in 1/m), N*, M* (N, N m), EA, S_y, EI (N, N m, N m^2),
e0, kappa (-, 1/m), and w, theta, u_z (mm, mrad, mm). Ratios to const and S at +-1 % of E and alpha.
Writes output/chain_beamET.json.
"""
import os, sys, json
import numpy as np, yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
OUT = os.path.join(HERE, "output")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/VP1")
import beam_ET as be
from beam1d import case as case_mod
IAEA = IAEA_3D + "/VP1/1515Ti_Tdependent"
CARDS = {"const": None, "E_only": IAEA + "/E_only/1515Ti_E_only.yaml", "alpha_only": IAEA + "/alpha_only/1515Ti_alpha_only.yaml", "both": IAEA + "/1515Ti_Tdep_local.yaml"}
orig = be.card_functions; SC = {"E": 1.0, "A": 1.0}
cap = {}
def patched(mat):
    Ef, ef = orig(mat); E2 = lambda T: SC["E"] * Ef(T); e2 = lambda T: SC["A"] * ef(T); cap["E"], cap["e"] = E2, e2; return E2, e2
be.card_functions = patched
def run(case, card, dE=0.0, dA=0.0):
    c = case_mod.load_case(ROOT + "/" + case)
    if card: c.mat = yaml.safe_load(open(card))
    SC["E"], SC["A"] = 1 + dE, 1 + dA
    out = be.solve(c); SC["E"], SC["A"] = 1.0, 1.0
    zs = out["z_s"]; i = lambda z: int(np.argmin(np.abs(zs - z)))
    s = out["sums"]; k = i(3.0)
    EA, Sy, Kyy = s["EA"][k], s["Sy"][k], s["Kyy"][k]; N, My = s["N"][k], s["My"][k]
    D = np.array([[EA, -Sy], [-Sy, Kyy]]); e = np.linalg.solve(D, np.array([N, My]))
    sec = c.section; T = be.temperature(c); Tz = sec.field(T, np.array([3.0]))[:, 0]
    eps = cap["e"](Tz); dA_ = sec.dA; y = sec.xy[:, 1]
    A = dA_.sum(); em = (dA_ @ eps) / A; yb = (dA_ @ y) / A
    b = (dA_ @ ((y - yb) * (eps - em))) / (dA_ @ ((y - yb) ** 2))
    return {"eps_mean": em, "eps_max": eps.max(), "eps_min": eps.min(), "eps_slope_per_m": b,
            "N_star": N, "M_star": My, "EA": EA, "S_y": Sy, "EI": Kyy, "e0": e[0], "kappa": e[1],
            "w2.5": out["w_y_s"][i(2.5)] * 1e3, "w4.0": out["w_y_s"][-1] * 1e3, "theta_tip": out["theta_y_s"][-1] * 1e3, "uz_tip": out["u_z_s"][-1] * 1e3,
            "M_resultant_max": float(np.abs(out["My_s"]).max())}
res = {}
for case in ("VP1", "VP2"):
    for name, card in CARDS.items(): res[case + "_" + name] = run(case, card)
    keys = list(res[case + "_const"].keys())
    print("=====", case, "at z = 3.0 m (above the core); w, theta, u_z at the stations/tip")
    print("%-16s" % "quantity", " ".join("%14s" % n for n in CARDS))
    for k in keys:
        print("%-16s" % k, " ".join("%14.6e" % res[case + "_" + n][k] for n in CARDS))
    print("ratios to const:")
    for k in keys:
        c0 = res[case + "_const"][k]
        print("%-16s" % k, " ".join("%14.5f" % (res[case + "_" + n][k] / c0 if abs(c0) > 1e-12 else float('nan')) for n in CARDS))
d = 0.01
print("== +-1 % sensitivities S (case VP1 and VP2, cards const and both)")
for case in ("VP1", "VP2"):
    for card in ("const", "both"):
        F0 = res[case + "_" + card]; row = {}
        for par, kw in (("E", "dE"), ("alpha", "dA")):
            Fp = run(case, CARDS[card], **{kw: d}); Fm = run(case, CARDS[card], **{kw: -d})
            row[par] = {k: round((Fp[k] - Fm[k]) / (2 * d * F0[k]), 4) for k in ("eps_mean", "eps_slope_per_m", "N_star", "M_star", "EI", "kappa", "w4.0", "theta_tip")}
        print(case, card); 
        for par in row: print("   S_%-5s" % par, row[par])
json.dump(res, open(OUT + "/chain_beamET.json", "w"), indent=1, default=float)
