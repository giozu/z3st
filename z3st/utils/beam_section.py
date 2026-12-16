# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Cross-section of ``regime: beam``: quadrature of the wall and section sums.

Section coordinates (x, y) (m), reference axis the geometric centre, beam
axis z. With E = E(T(x, y, z)) (Pa) and eps* the free strain (-)::

    EA = int E dA,  Sa = int E a dA,  Kab = int E a b dA      a, b = x, y
    N* = int E eps* dA (N),  Ma* = -int E eps* a dA (N m)
    GA = k_s int E / (2 (1 + nu)) dA (N)

Ported from cases/sandbox/U_hex_beam/beam/beam_common.py (HexSection,
section_sums) and beam_ET.py (thermal_shear_c).
"""

import numpy as np

SUM_KEYS = ("EA", "Sx", "Sy", "Kxx", "Kyy", "Kxy", "GA", "N", "Mx", "My")


class HexSection:
    """
    Hexagonal duct wall: quadrature points ``xy`` (n, 2) (m), weights ``dA``
    (n,) (m^2), area ``A`` (m^2), mid-wall circumradius ``a_m`` (m).

    D (m) outer corner-to-corner diameter, t (m) wall thickness, corners on
    +-y (``vertical``) or +-x (``flat``). ``wall: real`` integrates the exact
    wall between the outer and inner hexagons, each flat split at 1/4, 1/2, 3/4
    into trapezoids mapped bilinearly, n_gauss x n_gauss Gauss points;
    ``wall: midline`` the thin wall of weight t ds on the mid-wall hexagon.
    A T piecewise linear along the contour is integrated exactly.
    """

    SPLITS = (0.25, 0.5, 0.75)

    def __init__(self, D, t, orientation="flat", wall="real", n_gauss=4):
        if orientation not in ("flat", "vertical"):
            raise ValueError(f"section orientation '{orientation}': flat or vertical expected.")
        a_o = 0.5 * float(D)
        a_i = a_o - 2.0 * float(t) / np.sqrt(3.0)
        if a_i <= 0.0:
            raise ValueError("section: wall thickness t too large for D.")
        self.a_m = 0.5 * (a_o + a_i)
        phi0 = np.pi / 2 if orientation == "vertical" else 0.0
        ang = phi0 + np.arange(7) * np.pi / 3
        ring = np.column_stack([np.cos(ang), np.sin(ang)])
        g, wg = np.polynomial.legendre.leggauss(int(n_gauss))
        f_edges = np.concatenate([[0.0], self.SPLITS, [1.0]])
        xy, dA = [], []
        if wall == "real":
            P_o, P_i = a_o * ring, a_i * ring
            xi, eta = (a.ravel() for a in np.meshgrid(g, g, indexing="ij"))
            w2 = np.outer(wg, wg).ravel()
            # bilinear map, inner face eta = -1, outer face eta = +1
            N = 0.25 * np.array([(1 - xi) * (1 - eta), (1 + xi) * (1 - eta),
                                 (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
            dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
            dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
            for k in range(6):
                for f0, f1 in zip(f_edges[:-1], f_edges[1:]):
                    pi = [P_i[k] + f * (P_i[k + 1] - P_i[k]) for f in (f0, f1)]
                    po = [P_o[k] + f * (P_o[k + 1] - P_o[k]) for f in (f0, f1)]
                    corners = np.array([pi[0], pi[1], po[1], po[0]])
                    J_xi, J_eta = dN_dxi.T @ corners, dN_deta.T @ corners
                    xy.append(N.T @ corners)
                    dA.append(w2 * np.abs(J_xi[:, 0] * J_eta[:, 1] - J_xi[:, 1] * J_eta[:, 0]))
        elif wall == "midline":
            P_m = self.a_m * ring
            for k in range(6):
                for f0, f1 in zip(f_edges[:-1], f_edges[1:]):
                    f = f0 + 0.5 * (g + 1.0) * (f1 - f0)
                    xy.append(P_m[k] + f[:, None] * (P_m[k + 1] - P_m[k]))
                    dA.append(0.5 * (f1 - f0) * wg * np.linalg.norm(P_m[k + 1] - P_m[k]) * float(t))
        else:
            raise ValueError(f"section wall '{wall}': real or midline expected.")
        self.xy, self.dA = np.vstack(xy), np.concatenate(dA)
        self.A = float(self.dA.sum())
        self.perimeter = 6.0 * a_o   # outer contour (m)

    def thermal_shear_c(self, n=2000):
        """
        c (m^2) of the thermal shear angle gamma* = -c dk/dz, k the free
        curvature (1/m), thin wall of mid-wall circumradius R = a_m.

        For a transverse T difference that varies along z, the in-plane free
        thermal displacement per unit alpha g, u_th = ((h^2 - p^2)/2, h p),
        changes with z; with no shear flow in the wall the warping
        Phi' = -u_th . t along the contour closes, and its plane fit on h shifts
        the section rotation from the slope of the section mean::

            c = oint Phi h ds / oint h^2 ds     (regular hexagon: c = 0.410 R^2)

        Uniform E is assumed in c.
        """
        R = self.a_m
        ang = np.arange(7) * np.pi / 3
        P = R * np.column_stack([np.cos(ang), np.sin(ang)])
        s = (np.arange(n) + 0.5) / n
        X = np.vstack([a + np.outer(s, b - a) for a, b in zip(P[:-1], P[1:])])
        t = np.repeat((P[1:] - P[:-1]) / R, n, axis=0)
        ds = R / n
        h, p = X[:, 0], X[:, 1]
        Phi = -np.cumsum((0.5 * (h**2 - p**2) * t[:, 0] + h * p * t[:, 1]) * ds)
        Phi -= Phi.mean()
        return float(np.sum(Phi * h) / np.sum(h**2))


def make_section(cfg):
    """The section of the ``section:`` block of geometry.yaml."""
    cfg = dict(cfg)
    shape = str(cfg.pop("shape", "hex")).lower()
    if shape != "hex":
        raise ValueError(f"section shape '{shape}': only 'hex' is implemented.")
    return HexSection(cfg["D"], cfg["t"], cfg.get("orientation", "flat"),
                      cfg.get("wall", "real"), cfg.get("n_gauss", 4))


def section_sums(sec, T, E_fun, nu_fun, eps_fun, k_s):
    """
    Section sums (SUM_KEYS) of ``sec`` for the temperature T (K), array
    (n_pts, n_z) on the section points ``sec.xy`` at n_z heights.
    E_fun, nu_fun, eps_fun take and return numpy arrays of T; k_s (-) the
    shear coefficient. Each entry is an array (n_z,).
    """
    E = np.broadcast_to(E_fun(T), T.shape)
    G = E / (2.0 * (1.0 + np.broadcast_to(nu_fun(T), T.shape)))
    Ee = E * eps_fun(T)
    x, y, dA = sec.xy[:, 0], sec.xy[:, 1], sec.dA
    return {"EA": dA @ E, "Sx": (dA * x) @ E, "Sy": (dA * y) @ E,
            "Kxx": (dA * x * x) @ E, "Kyy": (dA * y * y) @ E, "Kxy": (dA * x * y) @ E,
            "GA": k_s * (dA @ G),
            "N": dA @ Ee, "Mx": -(dA * x) @ Ee, "My": -(dA * y) @ Ee}


def free_curvature(s):
    """Free (u_z', theta_x', theta_y') = D^-1 r* of the sums s, shape (n_z, 3)."""
    D = np.moveaxis(np.array([[s["EA"], -s["Sx"], -s["Sy"]],
                              [-s["Sx"], s["Kxx"], s["Kxy"]],
                              [-s["Sy"], s["Kxy"], s["Kyy"]]]), -1, 0)
    r = np.stack([s["N"], s["Mx"], s["My"]], axis=-1)[..., None]
    return np.linalg.solve(D, r)[..., 0]
