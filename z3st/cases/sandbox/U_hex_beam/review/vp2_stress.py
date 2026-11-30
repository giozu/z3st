#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# vp2_stress: VP2 cell-centre axial stress near the vertex (the 22.31 MPa check)
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
sigma_zz (MPa, Stress component 8, Pa in the file) at the cell centres of the 3D Q1 and Q2 runs in three
bands of z (m), against the thin-wall corner value E alpha dT / 6 (Pa; E = 170 GPa, alpha = 18e-6 1/K,
dT = 50 K) and its linear decay along the wall.
"""
import os, h5py, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
BASE = IAEA_3D + "/VP2"
E, al, dT, R = 170e9, 18e-6, 50.0, 0.075
print("closed form corner: E alpha dT/6 = %.3f MPa ; at 4.6875 mm from the vertex along a wall of length R: x(1 - 2*4.6875/75) = %.3f MPa" % (E * al * dT / 6 / 1e6, E * al * dT / 6 / 1e6 * (1 - 2 * 4.6875 / 75)))
for name, p in (("Q1", BASE + "/output/vp2_fields_3d.h5"), ("Q2", BASE + "/order2/output/vp2_Q2_fields_3d.h5")):
    h5 = h5py.File(p, "r")
    x = h5["/Mesh/mesh/geometry"][:]; topo = h5["/Mesh/mesh/topology"][:]
    s = h5["/Function/Stress/0"][:]
    print(name, "stress shape", s.shape, "topology", topo.shape)
    if s.shape[0] != topo.shape[0]:
        print("  cell count mismatch (Q2 stress layout?)"); continue
    c = x[topo].mean(axis=1)
    szz = s[:, 8] / 1e6
    for zlo, zhi in ((2.99, 3.01), (3.49, 3.51), (3.89, 3.91)):
        m = (c[:, 2] > zlo) & (c[:, 2] < zhi)
        v = szz[m]
        top = np.sort(np.abs(v))[::-1]
        print("  z in (%.2f,%.2f): n=%d, max |szz| = %.3f MPa, top-12 |szz| = %s" % (zlo, zhi, m.sum(), top[0], np.round(top[:12], 2)))
        print("     sum of sigma over the cells (force proxy) = %.4f MPa x n, mean = %.4f" % (v.sum(), v.mean()))
    m = (c[:, 2] > 3.9) & (c[:, 2] < 4.0)
