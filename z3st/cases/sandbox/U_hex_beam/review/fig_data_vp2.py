#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# fig_data_vp2: IAEA VP2 bow data: Z3ST 3D Q1/Q2 vs closed form vs participants, with figure coordinates
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
As fig_data for VP2. The closed form is the VP1 one scaled by C = 4/3 (thin-wall hexagon, Appendix B);
w in mm, kappa in 1/m. Reads VP2/output (Q1) and VP2/order2/output (Q2) 3D HDF5, data/bow_*.csv and
VP2/order2/vp2_corner_summary.json. Prints the participant spread (%) at the stations z = 2.5 (core top), 3.0 (LRP), 4.0 m (URP).
"""
import csv, os, json, statistics as st
import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))

BASE = IAEA_3D + "/VP2"
CSV = HERE + "/data/"

def section_mean(path):
    h5 = h5py.File(path, "r")
    x = h5["/Mesh/mesh/geometry"][:]
    k = [kk for kk in h5["/Function"].keys()]
    u = h5["/Function/Displacement/0"][:]
    zr = np.round(x[:, 2], 9)
    lev, inv = np.unique(zr, return_inverse=True)
    cnt = np.bincount(inv)
    uy = np.bincount(inv, weights=u[:, 1]) / cnt * 1e3
    ux = np.bincount(inv, weights=u[:, 0]) / cnt * 1e3
    return lev, uy, ux, u.shape

def exact(z, C=4.0 / 3):
    k, zb, zt = C * 18e-6 * 50 / 0.150, 1.5, 2.5
    z = np.asarray(z, float)
    w = np.where((z >= zb) & (z < zt), k * (z - zb) ** 3 / 6, 0.0)
    w = np.where(z >= zt, k / 6 + k / 2 * (z - zt) + k / 2 * (z - zt) ** 2, w)
    return w * 1e3

ST = np.array([2.5, 3.0, 4.0])
res = {}
for name, p in (("Q1", BASE + "/output/vp2_fields_3d.h5"), ("Q2", BASE + "/order2/output/vp2_Q2_fields_3d.h5")):
    if not os.path.exists(p):
        print(name, "missing", p); continue
    lev, uy, ux, shp = section_mean(p)
    print(name, shp, "levels", len(lev), "u_y top %.4f mm, u_x top %.2e" % (uy[-1], ux[-1]))
    print("  at stations", np.interp(ST, lev, uy), "diff um", np.round((np.interp(ST, lev, uy) - exact(ST)) * 1e3, 1))
    zz = np.arange(0, 4.0001, 0.05)
    wz = np.interp(zz, lev, uy); we = exact(zz)
    print("  max |z3st - exact| along z (um): %.1f at z=%.2f" % (np.abs(wz - we).max() * 1e3, zz[np.abs(wz - we).argmax()]))
    res[name] = (zz, wz)
print("exact at stations", exact(ST))
with open(os.path.join(HERE, "output", "fig_data_vp2.json"), "w") as fh:   # read by avg10.py, vp2_beamET.py, appB_check.py
    json.dump({n: {"z_m": ST.tolist(), "w_mm": np.interp(ST, zz, wz).tolist()} for n, (zz, wz) in res.items()}, fh, indent=2)

# participants
cols = {}
for s_, f in zip(ST, ["bow_core_top.csv", "bow_LRP.csv", "bow_URP.csv"]):
    for r in csv.DictReader(open(CSV + f, encoding="utf-8-sig")):
        cols.setdefault(r["Participant"], []).append(float(r["VP2 bow (mm)"]))
ex = exact(ST)
print("== codes: VP2 w (mm), diff from exact (um), MAE (um)")
for n, v in cols.items():
    if n.startswith("Linear"):
        print("theory row", n, v); continue
    d = [(a - b) * 1e3 for a, b in zip(v, ex)]
    print("%-12s" % n, v, [round(x, 1) for x in d], "MAE %.0f" % (sum(abs(x) for x in d) / 3))
for k, name in enumerate(("core top", "LRP", "URP")):
    vals = [v[k] for n, v in cols.items() if not n.startswith("Linear")]
    avg = st.mean(vals)
    print(name, "n", len(vals), "min", min(vals), "max", max(vals), "avg %.4f" % avg, "spread %.3f%%" % ((max(vals) - min(vals)) / avg * 100))
for nm, (zz, wz) in res.items():
    d = [(np.interp(s_, zz, wz) - e) * 1e3 for s_, e in zip(ST, ex)]
    print(nm, "MAE %.0f um" % (sum(abs(x) for x in d) / 3))
def coords(zs, ws):
    return " ".join("(%.4f,%.2f)" % (b, a) for a, b in zip(zs, ws))
zz, wz = res["Q1"]
print("== COORDS exact (w,z)"); print(coords(zz, exact(zz)))
print("== COORDS z3st Q1"); print(coords(zz, wz))
if "Q2" in res:
    print("== COORDS z3st Q2"); print(coords(*res["Q2"]))
d = json.load(open(BASE + "/order2/vp2_corner_summary.json"))
print("== corner summary"); print(json.dumps(d)[:3500])
