#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# appB_check: Appendix B check: VP2 factor C = 4/3, real-wall factor and ring stress
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Thin-wall C = kappa / (alpha dT / D), the same on the real (thick) wall by a grid sum, and the ring
(D_b = E t^3 / (12 (1 - nu^2)), N m) estimate of the corner moment and stress. kappa in 1/m, alpha dT / D
in 1/m, stresses printed in MPa.
"""
import numpy as np
alpha, dT, D, R, t, E, nu = 18e-6, 50.0, 0.150, 0.075, 0.003, 170e9, 0.3
Do = 0.153464101  # outer circumscribed diameter of geometry.yaml
print("D mid-wall from geometry: %.6f m" % (Do - 2 * t / np.sqrt(3)))
# thin wall: C
ss2 = 5 * R ** 3 / 2
print("thin wall: oint s^2 dp = %.6e, VP2 oint theta s dp = %.6e, kappa = %.6e, C = %.5f" % (ss2, 5 * dT * R ** 2 / 3, alpha * 5 * dT * R ** 2 / 3 / ss2, (5 * dT * R ** 2 / 3 / ss2) / (dT / D)))
# real wall: area between the outer and inner hexagons, corners on the y axis, T function of y (= -s) only
def hexa(Rc):
    a = np.deg2rad(90 + 60 * np.arange(6))
    return np.c_[Rc * np.cos(a), Rc * np.sin(a)]
Rm = D / 2
Ro = Rm + t / np.sqrt(3)  # outer circumradius = (D_o/2)
Ri = Rm - t / np.sqrt(3)
def inside(P, Rc):
    # regular hexagon, corners at 90+60k deg; apothem Rc*sqrt(3)/2; test with the 6 edge normals
    ap = Rc * np.sqrt(3) / 2
    ok = np.ones(len(P), bool)
    for k in range(6):
        ang = np.deg2rad(60 * k)  # normals of edges are at 0,60,... deg for corners at 90+60k? corners at 30+60k -> edge normals at 60k
        n = np.array([np.cos(ang), np.sin(ang)])
        ok &= (P @ n) <= ap + 1e-15
    return ok
n = 3000
g = np.linspace(-Ro, Ro, n)
X, Y = np.meshgrid(g, g)
P = np.c_[X.ravel(), Y.ravel()]
wall = inside(P, Ro) & ~inside(P, Ri)
dA = (g[1] - g[0]) ** 2
s = -P[wall, 1]  # s = -y
print("wall area %.4e m^2 (thin %.4e), n cells %d" % (wall.sum() * dA, 6 * R * t, wall.sum()))
Pf = np.clip(2 * s / D + 0.5, 0, 1)
Tm = Pf.mean()   # area mean of P
theta = dT * (Pf - np.average(Pf))
kap = alpha * np.sum(theta * s) / np.sum(s * s)
print("real wall: kappa = %.6e, C = %.5f (thin 1.33333)" % (kap, kap / (alpha * dT / D)))
Pl = np.clip(s / D + 0.5, 0, 1) * 0 + (s / D + 0.5)
thl = dT * (Pl - np.average(Pl))
kl = alpha * np.sum(thl * s) / np.sum(s * s)
print("real wall VP1: kappa = %.6e, C = %.5f" % (kl, kl / (alpha * dT / D)))
# ring
Db = E * t ** 3 / (12 * (1 - nu ** 2)); J = 5 * R ** 3 / 2
H = Db / J * (1 + nu) * alpha * np.sqrt(3) * R * dT
Mc = H * R; sc = 6 * Mc / t ** 2
print("D_b = %.2f N m, J = %.4e m^3, H = %.3f N/m, M_c = %.4f N m/m, sigma_c = %.4f MPa" % (Db, J, H, Mc, sc / 1e6))
print("EA/(D_b/R^2) = %.0f (12(1-nu^2) R^2/t^2 = %.0f)" % (E * t / (Db / R ** 2), 12 * (1 - nu ** 2) * R ** 2 / t ** 2))
print("closed form 2sqrt3/5 Db(1+nu) alpha dT /R = %.4f" % (2 * np.sqrt(3) / 5 * Db * (1 + nu) * alpha * dT / R))
print("tip slope = %.5f rad, w/H = %.3f %%, T_plane slope = %.1f K/m, E alpha dT/6 = %.2f MPa" % (8e-3 * 2, 16.3333 / 4000 * 100, 2 / 3 * dT / R, E * alpha * dT / 6 / 1e6))
import csv, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
w3d = json.load(open(os.path.join(HERE, "output", "fig_data_vp2.json")))   # Z3ST VP2 bows at 2.5, 3.0, 4.0 m (mm), fig_data_vp2.py
q1, q2 = np.array(w3d["Q1"]["w_mm"]), np.array(w3d["Q2"]["w_mm"])
exact = np.array([4 / 3, 13 / 3, 49 / 3])                                   # thin-wall closed form (mm)
avg = np.array([np.mean([float(r["VP2 bow (mm)"]) for r in csv.DictReader(open(os.path.join(HERE, "data", f), encoding="utf-8-sig"))
                         if not r["Participant"].startswith("Linear")]) for f in ("bow_core_top.csv", "bow_LRP.csv", "bow_URP.csv")])   # 11 participants
off = 0.41 * R ** 2 * 8e-3 * 1e6                                            # um
d2 = (exact[2] - q2[2]) * 1e3                                               # Q2 deficit at the URP (um)
print("shear offset scaled from VP1: c kmax = 0.41 R^2 * 8e-3 = %.2f um ; Q2 deficit %.1f um, ratio %.2f ; extra %.1f um" % (off, d2, d2 / off, d2 - off))
# ratio Q1 deficit/Q2 deficit etc
print("rel: Q1 %.2f %.2f %.2f %% ; Q2 %.2f %.2f %.2f %%" % tuple((np.r_[q1, q2] / np.r_[exact, exact] - 1) * 100))
print("vs avg Q1: %.2f %.2f %.2f %% ; Q2 %.2f %.2f %.2f %%" % tuple((np.r_[q1, q2] / np.r_[avg, avg] - 1) * 100))
