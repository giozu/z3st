#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# vp2_beamET2: beam_ET VP2 quadrature convergence and sigma_zz at the vertex sample point
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
VP2 bow (mm) against n_gauss = 4, 8, 16, 32 of the section quadrature, and sigma_zz (MPa) of the section
points near the vertex (4.6875 mm along the wall) against E alpha dT / 6. Works on a temporary copy of
VP2/ with the T-dependent card and n_gauss overridden; the case folder is not modified.
"""
import os, sys, shutil, tempfile, yaml
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/VP1")
import beam_ET as be
from beam1d import case as case_mod
src = ROOT + "/VP2"; tmp = os.path.join(tempfile.gettempdir(), "vp2_ng")
card = IAEA_3D + "/VP2/15_15Ti_local.yaml"
def run(ng):
    if os.path.exists(tmp): shutil.rmtree(tmp)
    os.makedirs(tmp)
    for f in ("geometry.yaml", "boundary_conditions.yaml", "mesh.msh", "input.yaml"): shutil.copy(src + "/" + f, tmp)
    d = yaml.safe_load(open(tmp + "/input.yaml")); d["materials"]["steel"] = card; d["section"]["n_gauss"] = ng
    d["case_3d"] = IAEA_3D + "/VP2"
    yaml.safe_dump(d, open(tmp + "/input.yaml", "w"))
    c = case_mod.load_case(tmp); out = be.solve(c); return c, out
for ng in (4, 8, 16, 32):
    c, out = run(ng)
    print("n_gauss %2d: URP %.6f mm (%.2f um from 16.333333), core top %.6f" % (ng, out["w_y_s"][-1] * 1e3, (out["w_y_s"][-1] * 1e3 - 49 / 3) * 1e3, out["w_y_s"][np.argmin(np.abs(out["z_s"] - 2.5))] * 1e3))
c, out = run(4)
zs = out["z_s"]; i = int(np.argmin(np.abs(zs - 3.0)))
xy = c.section.xy; sg = out["sigma_zz_s"][:, i] / 1e6
print("section points:", xy.shape, " max|sigma| %.3f at (x,y) mm = %s" % (np.abs(sg).max(), np.round(xy[np.argmax(np.abs(sg))] * 1e3, 2)))
# points on the wall 1-2 near the vertex (0, R): mid-wall point 4.6875 mm from the vertex, y positive = cold corner
R = 0.075; v = np.array([0.0, R]); u = np.array([np.sqrt(3) / 2, -0.5]); n = np.array([0.5, np.sqrt(3) / 2])
rel = xy - v; s_ = rel @ u; t_ = rel @ n
for d0 in (4.6875e-3,):
    m = (np.abs(s_ - d0) < 1.0e-3) & (np.abs(t_) < 1.6e-3)
    print("points within 1 mm along and in the wall at %.2f mm from the vertex: n=%d, sigma mean %.3f, min %.3f, max %.3f MPa (thickness offsets %s mm)" % (d0 * 1e3, m.sum(), sg[m].mean(), sg[m].min(), sg[m].max(), np.round(np.sort(t_[m]) * 1e3, 2)))
# thick-wall outer corner estimate
E, al, dT, R_o = 170e9, 18e-6, 50.0, 0.075 + 0.003 / np.sqrt(3)
print("thin-wall mid corner %.2f MPa; outer corner of the thick wall (estimate, plane through mean) %.2f MPa" % (E * al * dT / 6 / 1e6, E * al * dT * ((2 / 3) * R_o / R - 0.5) / 1e6))
j = np.where(m)[0][0]
print("beam sample point (x,y) mm = %s, sigma_beam = %.4f MPa" % (np.round(xy[j] * 1e3, 4), sg[j]))
shutil.rmtree(tmp)
