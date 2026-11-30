#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# fig_data: IAEA VP1 bow data: Z3ST 3D vs closed form vs participants, with figure coordinates
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Section-mean u_y(z) (mm) of the 3D run VP1/output/vp1_const_fields_3d.h5, the linear-theory bow
w(z) (mm) with kappa_max = alpha dT / D (1/m; 18e-6 1/K, 50 K, 0.150 m), and the participant bows
(mm, data/bow_*.csv) at the stations z = 2.5 (core top), 3.0 (LRP), 4.0 m (URP). Differences are printed in um. The last two lines
are (z m, w mm) coordinates for the figure.
"""
import csv, os
import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))

CASE = IAEA_3D + "/VP1"
CSV = HERE + "/data/"
h5 = h5py.File(CASE + "/output/vp1_const_fields_3d.h5", "r")
x = h5["/Mesh/mesh/geometry"][:]
u = h5["/Function/Displacement/0"][:]

# section mean of u_y on each layer of nodes (same as hex_compute.section_mean_u)
zr = np.round(x[:, 2], 9)
lev, inv = np.unique(zr, return_inverse=True)
cnt = np.bincount(inv)
uy = np.bincount(inv, weights=u[:, 1]) / cnt * 1e3   # mm
ux = np.bincount(inv, weights=u[:, 0]) / cnt * 1e3
print("levels", len(lev), "z range", lev[0], lev[-1], "| mean u_y at top %.4f mm, mean u_x %.2e mm" % (uy[-1], ux[-1]))


def exact(z):
    """Linear-theory bow (mm), Eq. vp1w: kappa_max = 18e-6*50/0.150 per m."""
    k, zb, zt = 18e-6 * 50 / 0.150, 1.5, 2.5
    z = np.asarray(z, float)
    w = np.where((z >= zb) & (z < zt), k * (z - zb) ** 3 / 6, 0.0)
    w = np.where(z >= zt, k / 6 + k / 2 * (z - zt) + k / 2 * (z - zt) ** 2, w)
    return w * 1e3


ST = np.array([2.5, 3.0, 4.0])
print("exact at stations", exact(ST))
print("z3st at stations ", np.interp(ST, lev, uy))
zz = np.arange(0, 4.0001, 0.05)
wz = np.interp(zz, lev, uy)
we = exact(zz)
print("max |z3st - exact| along z (um): %.1f at z=%.2f" % (np.abs(wz - we).max() * 1e3, zz[np.abs(wz - we).argmax()]))

# participants
cols = {}
for st, f in zip(ST, ["bow_core_top.csv", "bow_LRP.csv", "bow_URP.csv"]):
    for r in csv.DictReader(open(CSV + f, encoding="utf-8-sig")):
        cols.setdefault(r["Participant"], []).append(float(r["VP1 bow (mm)"]))
ex = exact(ST)
print("== codes: w (mm) and diff from exact (um)")
for n, v in cols.items():
    print(n, v, [round((a - b) * 1e3, 1) for a, b in zip(v, ex)])
ans = [0.986389, 3.23631, 12.2363]
print("ANSYS diff um", [round((a - b) * 1e3, 1) for a, b in zip(ans, ex)])
print("Z3ST diff um", [round((a - b) * 1e3, 1) for a, b in zip(np.interp(ST, lev, uy), ex)])


def coords(zs, ws):
    return " ".join("(%.2f,%.4f)" % (a, b) for a, b in zip(zs, ws))


print("== COORDS exact"); print(coords(zz, we))
print("== COORDS z3st"); print(coords(zz, wz))
