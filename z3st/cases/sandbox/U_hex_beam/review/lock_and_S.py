#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# lock_and_S: Closed-form sensitivity of the VP1 bow and Timoshenko locking test
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
S = d ln w / d ln p of the closed-form bow at +-1 % of alpha, dT, D and the core length. Then a
Timoshenko cantilever (L = 4 m, EI = 5.3818e5 N m^2, GA = 4.4135e7 N, unit tip force) with Lagrange P1/P2
for (w, theta), full and reduced shear quadrature: tip deflection over the exact value
F L^3 / (3 EI) + F L / GA.
"""
import numpy as np

# ---- closed-form sensitivity of the VP1 bow (Eq. vp1w), +-1 %
def w(z, alpha=18e-6, dT=50.0, D=0.150, zb=1.5, zt=2.5):
    k = alpha * dT / D; Lc = zt - zb
    if z < zb: return 0.0
    if z < zt: return k * (z - zb) ** 3 / (6 * Lc)
    return k * Lc ** 2 / 6 + k * Lc / 2 * (z - zt) + k / 2 * (z - zt) ** 2
d = 0.01
print("== S of the closed-form bow, +-1 %")
for z in (2.5, 4.0):
    F0 = w(z)
    out = {}
    for name, kw in (("alpha", "alpha"), ("dT", "dT"), ("D", "D")):
        base = dict(alpha=18e-6, dT=50.0, D=0.150)
        p, m = dict(base), dict(base); p[kw] *= 1 + d; m[kw] *= 1 - d
        out[name] = (w(z, **p) - w(z, **m)) / (2 * d * F0)
    # core length at fixed core top: zb shifts
    out["Lc (zb moves)"] = (w(z, zb=2.5 - 1.0 * (1 + d)) - w(z, zb=2.5 - 1.0 * (1 - d))) / (2 * d * F0)
    out["zb (zt fixed=Lc changes)"] = (w(z, zb=1.5 * (1 + d)) - w(z, zb=1.5 * (1 - d))) / (2 * d * F0)
    print("z=%.1f m w=%.4f mm" % (z, F0 * 1e3), {k: round(v, 4) for k, v in out.items()})
# station height itself
for z in (3.0, 4.0):
    print("S_z at z=%.1f: %.3f" % (z, z * (w(z * 1.01) - w(z * 0.99)) / (0.02 * z) / w(z)))

# ---- Timoshenko cantilever, Lagrange P_p for (w, theta), tip force, locking
def gauss(n):
    x, wt = np.polynomial.legendre.leggauss(n); return (x + 1) / 2, wt / 2
def lag(p, xi):
    nodes = np.linspace(0, 1, p + 1)
    N = np.ones((len(xi), p + 1)); dN = np.zeros((len(xi), p + 1))
    for i in range(p + 1):
        for j in range(p + 1):
            if j != i: N[:, i] *= (xi - nodes[j]) / (nodes[i] - nodes[j])
        for k in range(p + 1):
            if k == i: continue
            t = np.ones(len(xi)) / (nodes[i] - nodes[k])
            for j in range(p + 1):
                if j not in (i, k): t *= (xi - nodes[j]) / (nodes[i] - nodes[j])
            dN[:, i] += t
    return N, dN
def solve(n, p, ng_shear, L=4.0, EI=5.3818e5, GA=4.4135e7, F=1.0):
    h = L / n; nn = n * p + 1
    K = np.zeros((2 * nn, 2 * nn))   # dofs: w_0..w_nn-1, th_0..th_nn-1
    xb, wb = gauss(p + 1); Nb, dNb = lag(p, xb)
    xs, ws = gauss(ng_shear); Ns, dNs = lag(p, xs)
    for e in range(n):
        idx = np.arange(e * p, e * p + p + 1)
        Kb = (dNb / h).T @ np.diag(wb * h * EI) @ (dNb / h)
        Ks_ww = (dNs / h).T @ np.diag(ws * h * GA) @ (dNs / h)
        Ks_wt = -(dNs / h).T @ np.diag(ws * h * GA) @ Ns
        Ks_tt = Ns.T @ np.diag(ws * h * GA) @ Ns
        K[np.ix_(idx, idx)] += Ks_ww
        K[np.ix_(idx, nn + idx)] += Ks_wt
        K[np.ix_(nn + idx, idx)] += Ks_wt.T
        K[np.ix_(nn + idx, nn + idx)] += Ks_tt + Kb
    f = np.zeros(2 * nn); f[nn - 1] = F
    free = np.array([i for i in range(2 * nn) if i not in (0, nn)])
    u = np.zeros(2 * nn); u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return u[nn - 1]
L, EI, GA = 4.0, 5.3818e5, 4.4135e7
wex = L ** 3 / (3 * EI) + L / GA
print("== Timoshenko cantilever L=4 m, EI=5.38e5, GA=4.41e7: exact tip %.6e m/N (bending %.6e, shear %.6e)" % (wex, L ** 3 / (3 * EI), L / GA))
print("   ratio w_num / w_exact")
print("   n     P1 full(2) P1 reduced(1)  P2 full(3) P2 reduced(2)")
for n in (1, 2, 4, 8, 16, 32, 64):
    r = [solve(n, 1, 2) / wex, solve(n, 1, 1) / wex, solve(n, 2, 3) / wex, solve(n, 2, 2) / wex]
    print("  %3d  %9.5f  %9.5f  %9.5f  %9.5f" % ((n,) + tuple(r)))
