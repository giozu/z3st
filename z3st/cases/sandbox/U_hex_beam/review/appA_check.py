#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# appA_check: Appendix A check: VP1 closed forms, wall integrals of the hexagon, shear offset
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Linear-theory bow w, slope w', axial u_z (m, rad) of VP1, numerical double integration of the curvature
kappa(z) (1/m), wall integrals on the real hexagon (thin wall, circumradius R = 0.075 m, wall t = 3 mm):
int s^2 dp = 5 R^3 / 2, int theta s dp = 5 dT R^2 / 4, I/A = 5 R^2 / 12 (m^2). gamma = c R^2 kappa' is the
thermal shear angle (rad); alpha dT is a strain, E alpha dT a stress (Pa).
"""
import numpy as np

# VP1 data
alpha, dT, D, R, t = 18e-6, 50.0, 0.150, 0.075, 0.003
E, nu = 170e9, 0.3
zb, zt, H = 1.5, 2.5, 4.0
Lc = zt - zb
kmax = alpha * dT / D
print("kappa_max = %.6e 1/m" % kmax)

# deflection, slope, axial
def w(z):
    z = np.asarray(z, float)
    out = np.where((z >= zb) & (z < zt), kmax * (z - zb) ** 3 / (6 * Lc), 0.0)
    out = np.where(z >= zt, kmax * Lc ** 2 / 6 + kmax * Lc * (z - zt) / 2 + kmax * (z - zt) ** 2 / 2, out)
    return out
def wp(z):
    z = np.asarray(z, float)
    out = np.where((z >= zb) & (z < zt), kmax * (z - zb) ** 2 / (2 * Lc), 0.0)
    out = np.where(z >= zt, kmax * Lc / 2 + kmax * (z - zt), out)
    return out
for z in (2.5, 3.0, 4.0):
    print("z=%.1f  w=%.4f mm  w'=%.5f rad" % (z, w(z) * 1e3, wp(z)))
print("w/H at the tip = %.4f %%" % (w(4.0) / H * 100))
# w by numeric double integration of kappa(z)
zz = np.linspace(0, H, 400001)
kap = np.where(zz < zb, 0.0, np.where(zz < zt, kmax * (zz - zb) / Lc, kmax))
slope = np.concatenate([[0], np.cumsum((kap[1:] + kap[:-1]) / 2 * np.diff(zz))])
defl = np.concatenate([[0], np.cumsum((slope[1:] + slope[:-1]) / 2 * np.diff(zz))])
print("numeric double integration: w(4)=%.5f mm, w(2.5)=%.5f, w(3)=%.5f" % (defl[-1] * 1e3, np.interp(2.5, zz, defl) * 1e3, np.interp(3.0, zz, defl) * 1e3))
# axial
eps0_top = alpha * 125.0
f = np.clip((zz - zb) / Lc, 0, 1)
uz = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(zz))]) * eps0_top
print("eps0 above core = %.4e ; u_z(2.5, 3.0, 4.0) = %.4f %.4f %.4f mm" % (eps0_top, np.interp(2.5, zz, uz) * 1e3, np.interp(3.0, zz, uz) * 1e3, uz[-1] * 1e3))
# u_z referred to 0 C at the core top / URP
Tm = 400 + 125 * f
uz0 = np.concatenate([[0], np.cumsum((Tm[1:] + Tm[:-1]) / 2 * np.diff(zz))]) * alpha
print("u_z referred to 0 C: core top %.3f, URP %.3f mm" % (np.interp(2.5, zz, uz0) * 1e3, uz0[-1] * 1e3))

# wall integrals on the real hexagon, corners on the y axis; s = y (hot-cold axis)
ang = np.deg2rad(90 + 60 * np.arange(7))
X = R * np.cos(ang); Y = R * np.sin(ang)
n = 200001
ss2 = 0.0; thss = 0.0; per = 0.0; ssum = 0.0
for k in range(6):
    p = np.linspace(0, 1, n)
    x = X[k] + (X[k + 1] - X[k]) * p; y = Y[k] + (Y[k + 1] - Y[k]) * p
    seg = np.hypot(X[k + 1] - X[k], Y[k + 1] - Y[k])
    s = y
    theta = dT * s / D
    ss2 += np.trapezoid(s ** 2, p) * seg
    thss += np.trapezoid(theta * s, p) * seg
    per += seg
    ssum += np.trapezoid(s, p) * seg
print("perimeter = %.4f (6R = %.4f); int s dp = %.2e" % (per, 6 * R, ssum))
print("int s^2 dp = %.6e vs 5R^3/2 = %.6e" % (ss2, 5 * R ** 3 / 2))
print("int theta s dp = %.6e vs 5 dT R^2/4 = %.6e" % (thss, 5 * dT * R ** 2 / 4))
print("kappa = alpha * thss/ss2 = %.6e" % (alpha * thss / ss2))
I_over_A = (t * 5 * R ** 3 / 2) / (t * 6 * R)
print("I/A = 5R^2/12 = %.4e m^2 (%.4f R^2)" % (I_over_A, I_over_A / R ** 2))

# thermal shear from the log: gamma = c * kappa', c = 0.41 R^2
for c in (0.41, 5 / 12):
    gam = c * R ** 2 * kmax / Lc
    print("c = %.4f R^2: gamma = %.2f urad, offset gamma*Lc = %.2f um" % (c, gam * 1e6, gam * Lc * 1e6))

# incompatibility strengths of eps* (VP1): d2 eps*/ds dz in the core; slope jumps of f
print("eps*_,sz in the core = alpha*dT/(D*Lc) = %.2e 1/m^2" % (alpha * dT / (D * Lc)))
for dTs, name in ((100, "cold corner"), (125, "centre"), (150, "hot corner")):
    print("slope jump of eps*_,z at the kinks, %s: %.2e 1/m" % (name, alpha * dTs / Lc))
# second-order effects (report): 12.36 and 12.47 against 12.25
print("second order: +%.2f %% (12.36), +%.2f %% (12.47)" % ((12.36 / 12.25 - 1) * 100, (12.47 / 12.25 - 1) * 100))
# Q2 deficit and shear
print("Q2 deficit 13.83 um = %.3f %% of 12.25 mm" % (13.83 / 12250 * 100))
# E alpha dT scale for stress: sigma = E alpha dT (reference only)
print("E alpha dT = %.2f MPa" % (E * alpha * dT / 1e6))
