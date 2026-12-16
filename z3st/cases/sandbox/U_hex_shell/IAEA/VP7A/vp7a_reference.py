# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Beam reference of the free swelling bow, for any dose_field of vp7a_dose.

Plane sections, eigenstrain eps*(x, y, z) on the real hexagonal wall (area A):
    kappa(z) = -int eps* eta dA / I_eta     (1/m)   curvature, positive towards +e
    w(z)     = int_0^z (z - s) kappa(s) ds  (m)     bow along e, clamped at z = 0
    u_z(z)   = int_0^z eps*_mean(s) ds      (m)     axial growth, eps*_mean = int eps* dA / A
eta = x . e is the section coordinate along e; I_eta = int eta^2 dA. Swelling
larger on the inner side (eta < 0) bows the wrapper outwards (+e).
For eps* linear in eta, kappa = -d eps*/d eta exactly.
"""

import numpy as np

import vp7a_dose as vd


def wall_points(n_s=400, n_t=4):
    """Midpoint quadrature of the real wall: xy (n, 2) (m), dA (n,) (m^2).

    Each flat is the trapezoid between the inner and the outer hexagon, split
    into n_s strips along the flat and n_t through the thickness (bilinear map).
    The dose cut-off at r = a runs across the wall, so a dense rule is used.
    """
    a_o = float(vd._geo["D"]) / 2.0                    # outer circumradius (m)
    a_i = a_o - 2.0 * vd.T_WALL / np.sqrt(3.0)         # inner circumradius (m)
    phi0 = np.pi / 2 if vd._geo.get("orientation") == "vertical" else 0.0
    ang = phi0 + np.arange(7) * np.pi / 3
    ring = np.column_stack([np.cos(ang), np.sin(ang)])
    f = (np.arange(n_s) + 0.5) / n_s                    # along the flat
    s = (np.arange(n_t) + 0.5) / n_t                    # inner (0) to outer (1)
    F, S = (v.ravel() for v in np.meshgrid(f, s, indexing="ij"))
    xy, dA = [], []
    for k in range(6):
        Pi0, Pi1, Po0, Po1 = a_i * ring[k], a_i * ring[k + 1], a_o * ring[k], a_o * ring[k + 1]
        P = ((1 - S) * (1 - F))[:, None] * Pi0 + ((1 - S) * F)[:, None] * Pi1 \
            + (S * (1 - F))[:, None] * Po0 + (S * F)[:, None] * Po1
        dP_dF = (1 - S)[:, None] * (Pi1 - Pi0) + S[:, None] * (Po1 - Po0)
        dP_dS = (1 - F)[:, None] * (Po0 - Pi0) + F[:, None] * (Po1 - Pi1)
        jac = np.abs(dP_dF[:, 0] * dP_dS[:, 1] - dP_dF[:, 1] * dP_dS[:, 0])
        xy.append(P)
        dA.append(jac / (n_s * n_t))
    return np.vstack(xy), np.concatenate(dA)


def integrate_twice(z, k):
    """u'' = k along z with u = u' = 0 at z[0] (as post-utils/hex_compute.integrate_twice)."""
    slope = np.concatenate([[0.0], np.cumsum(0.5 * (k[1:] + k[:-1]) * np.diff(z))])
    return np.concatenate([[0.0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * np.diff(z))])


def beam(material, z=None, n_s=400, n_t=4):
    """kappa (1/m), w (m), w_perp (m), u_z (m) on z (m), default 0..H on 4001 points.

    w_perp is the bow normal to e (zero by symmetry for vp7a, uniform and linear).
    """
    H = float(vd._geo["H"])
    z = np.linspace(0.0, H, 4001) if z is None else np.asarray(z, dtype=float)
    xy, dA = wall_points(n_s, n_t)
    eta = xy @ np.array(vd.E_DIR)
    xi = xy @ np.array([-vd.E_DIR[1], vd.E_DIR[0]])    # normal to e in the section
    eps = vd.eps_star((xy[:, 0][:, None], xy[:, 1][:, None], z[None, :]), material)
    eps = np.broadcast_to(eps, (len(dA), len(z)))
    kappa = -(dA * eta) @ eps / np.sum(dA * eta**2)
    kappa_perp = -(dA * xi) @ eps / np.sum(dA * xi**2)
    eps_mean = dA @ eps / dA.sum()
    u_z = np.concatenate([[0.0], np.cumsum(0.5 * (eps_mean[1:] + eps_mean[:-1]) * np.diff(z))])
    return {"z": z, "kappa": kappa, "w": integrate_twice(z, kappa),
            "w_perp": integrate_twice(z, kappa_perp), "u_z": u_z}
