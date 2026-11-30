#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# thick_exact: Real-wall bow factor of VP2 by exact line integration (1.332854)
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
C = kappa / (alpha dT / D) of the real hexagonal wall (Ro, Ri = R +- t / sqrt(3)), integrating the exact
wall width over y; kappa in 1/m. The URP bow is C x 12.25 mm (mm); the stress is E (kappa s - alpha dT (P - Pm))
in MPa at given y (m).
"""
import numpy as np
alpha, dT, D, R, t, E = 18e-6, 50.0, 0.150, 0.075, 0.003, 170e9
Ro, Ri = R + t / np.sqrt(3), R - t / np.sqrt(3)
def width(y, Rc):
    y = np.abs(y); return np.where(y <= Rc / 2, np.sqrt(3) * Rc, np.where(y <= Rc, 2 * np.sqrt(3) * (Rc - y), 0.0))
n = 4_000_001
y = np.linspace(-Ro, Ro, n); dy = y[1] - y[0]
L = width(y, Ro) - width(y, Ri)
w = np.full(n, dy); w[0] = w[-1] = dy / 2
s = -y
P = np.clip(2 * s / D + 0.5, 0, 1)
A = np.sum(L * w); Pm = np.sum(P * L * w) / A
th = dT * (P - Pm)
I2 = np.sum(s * s * L * w)
kap = alpha * np.sum(th * s * L * w) / I2
print("area %.6e (analytic %.6e)" % (A, 1.5 * np.sqrt(3) * (Ro ** 2 - Ri ** 2)))
print("exact thick wall: C = %.6f  (kappa %.6e) -> URP w = %.4f mm, difference from 16.3333: %.2f um" % (kap / (alpha * dT / D), kap, kap / (alpha * dT / D) * 12.25 , (kap / (alpha * dT / D) * 12.25 - 49 / 3) * 1e3))
# VP1 control
P1 = s / D + 0.5; th1 = dT * (P1 - np.sum(P1 * L * w) / A)
print("VP1 thick wall C = %.6f" % (alpha * np.sum(th1 * s * L * w) / I2 / (alpha * dT / D)))
# stress at the beam's point: need (x,y); use the y of the sample point found in the beam run: y from vp2_beamET2 near 0.0726 + offset
def sigma(yp):
    sp = -yp; Pp = np.clip(2 * sp / D + 0.5, 0, 1); return E * (kap * sp - alpha * dT * (Pp - Pm)) / 1e6
for yp in (0.0726, 0.0735, 0.0746, 0.0767, 0.0733):
    print("closed form (exact thick wall) sigma_zz at y=%.4f m: %.3f MPa" % (yp, sigma(yp)))
print("max over the wall (outer corner y=+Ro): %.3f MPa" % sigma(Ro))
