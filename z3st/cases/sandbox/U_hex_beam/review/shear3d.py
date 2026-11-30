#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# shear3d: 3D shear angle gamma(z) = w' - theta from the HDF5 displacement
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
From the 3D displacement (m) of VP1 and VP2, Q1 and Q2: w(z) = section-mean u_y, theta(z) = -slope of
u_z against y over the section nodes (Euler-Bernoulli u_z = -y w'), gamma = w' - theta (rad, printed in
urad); the integral of gamma over z (m x rad = m, printed in um) is the offset of the bow.
"""
import os, h5py, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
IAEA_3D = os.path.normpath(os.path.join(ROOT, "..", "U_hex_shell", "bowing", "corner-corner", "IAEA"))
B = IAEA_3D
RUNS = {"VP1 Q1": B + "/VP1/output/vp1_const_fields_3d.h5", "VP1 Q2": B + "/VP1/order2/output/vp1_const_Q2_fields_3d.h5",
        "VP2 Q1": B + "/VP2/output/vp2_fields_3d.h5", "VP2 Q2": B + "/VP2/order2/output/vp2_Q2_fields_3d.h5"}
for name, p in RUNS.items():
    if not os.path.exists(p):
        print(name, "missing", p); continue
    h = h5py.File(p, "r"); x = h["/Mesh/mesh/geometry"][:]; u = h["/Function/Displacement/0"][:]
    zr = np.round(x[:, 2], 9); lev, inv = np.unique(zr, return_inverse=True)
    w = np.zeros(len(lev)); th = np.zeros(len(lev))
    for k in range(len(lev)):
        m = inv == k; y = x[m, 1]; uz = u[m, 2]; uy = u[m, 1]
        w[k] = uy.mean()
        b = np.polyfit(y, uz, 1)[0]      # u_z = a + b y over the section nodes
        th[k] = -b                       # EB: u_z = -y w'  ->  theta = w'
    wp = np.gradient(w, lev)
    gam = wp - th
    core = (lev >= 1.5) & (lev <= 2.5)
    print("== %s (%d layers)" % (name, len(lev)))
    for z in (1.0, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0, 3.5, 3.9):
        k = int(np.argmin(np.abs(lev - z)))
        print("   z=%.2f  w'=%.3e rad  theta=%.3e rad  gamma=w'-theta=%.2f urad" % (lev[k], wp[k], th[k], gam[k] * 1e6))
    I = np.trapezoid(gam[(lev >= 1.2) & (lev <= 2.8)], lev[(lev >= 1.2) & (lev <= 2.8)])
    print("   integral of gamma dz over 1.2-2.8 m = %.2f um ; mean gamma in the core (1.6-2.4 m) = %.2f urad ; above the core 3.0-3.5 m: %.2f urad" % (I * 1e6, gam[(lev >= 1.6) & (lev <= 2.4)].mean() * 1e6, gam[(lev >= 3.0) & (lev <= 3.5)].mean() * 1e6))
