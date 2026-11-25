# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Computation of the U_hex_shell post-processing (no figures): reading of the z3st
fields, local frame of the hexagonal wall, section integrals, curvature and bow,
the closed forms (Radial, VP1, VP1Tdep, VP2) and the analysis of a run.

Figures: hex_plot.py. Command line and post.yaml: hex_post.py.
"""

import importlib
import os
import sys

import h5py
import matplotlib
import numpy as np  # noqa: E402
import yaml  # noqa: E402

# import z3st applies its plot style (utils/plotstyle), which turns the titles into no-ops unless
# Z3ST_PLOT_TITLES is set: the figures of this folder name their case in the title
os.environ.setdefault("Z3ST_PLOT_TITLES", "1")

from z3st.utils.utils_extract_xdmf import extract_field_xdmf  # noqa: E402
from z3st.utils.writer import _von_mises as von_mises  # noqa: E402

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)   # U_hex_shell
RESULTS = os.path.join(ROOT, "results")   # results and comparisons of every subfolder
COMPASS = {90: "nord", 30: "nord-est", 330: "sud-est", 270: "sud", 210: "sud-west", 150: "nord-west"}
CURVATURE = ("rotation", "gauss")   # post.yaml 'curvature', the first is the default
RUN_COLORS = ("tab:blue", "tab:orange", "tab:green", "tab:purple")


# --. reading --..
def _tensor(a):
    """(n, k*k) -> (n, 3, 3), a 2x2 tensor padded with zeros."""
    k = int(round(np.sqrt(a.shape[1])))
    out = np.zeros((len(a), 3, 3))
    out[:, :k, :k] = a.reshape(-1, k, k)
    return out


def _pad3(a):
    out = np.zeros((len(a), 3))
    out[:, :a.shape[1]] = a
    return out


def import_case(name, case_dir):
    """Module ``name`` of ``case_dir``: two case folders may hold a module of the
    same name (VP1/vp1_temperature.py and VP1/z_uniform/vp1_temperature.py)."""
    case_dir = os.path.abspath(case_dir)
    if case_dir in sys.path:
        sys.path.remove(case_dir)
    sys.path.insert(0, case_dir)
    mod = sys.modules.get(name)
    if mod is not None and os.path.dirname(os.path.abspath(getattr(mod, "__file__", "") or "")) != case_dir:
        del sys.modules[name]
    return importlib.import_module(name)


def load_z3st(xdmf, temperature="field", case_dir=ROOT):
    """Mesh and fields of the last step: X, cells (VTK order), u (nodes), T (nodes),
    S and E (cell 3x3 tensors, DG0)."""
    x, y, z, u = extract_field_xdmf(xdmf, "Displacement")
    S = _tensor(extract_field_xdmf(xdmf, "Stress", return_coords=False))
    E = _tensor(extract_field_xdmf(xdmf, "Strain", return_coords=False))
    with h5py.File(os.path.splitext(xdmf)[0] + ".h5", "r") as h:   # the topology is not returned by extract_field_xdmf
        cells = h["Mesh/mesh/topology"][:]
        has_T = "Temperature" in h["Function"]
    T = extract_field_xdmf(xdmf, "Temperature", return_coords=False).ravel() if has_T else None
    X = _pad3(np.stack([x, y, z], axis=1))
    u = _pad3(u)
    if temperature != "field":
        module, func = temperature.rsplit(".", 1)
        T = np.asarray(getattr(import_case(module, case_dir), func)(X.T), dtype=float)
        T = np.broadcast_to(T, (len(X),)).copy()
    return {"X": X, "cells": cells, "u": u, "T": T, "S": S, "E": E}


def load_material(path):
    """Card values; E may be a module.func hook, and a card with an eigenstrain
    hook has no alpha (T-dependent card, 'vp1' only)."""
    with open(path) as fh:
        m = yaml.safe_load(fh)
    out = {k: m[k] if isinstance(m[k], str) else float(m[k]) for k in ("E", "nu", "alpha", "T_ref") if k in m}
    for k in ("k", "eigenstrain", "expansion_law"):
        out[k] = m.get(k)
    return out


def card_hook(path):
    """Function of a card hook, module.func of the z3st package (materials.steel_1515Ti_Tdep.E_Sobolev)."""
    module, func = path.rsplit(".", 1)
    with matplotlib.rc_context():   # import z3st applies its plot style (rcParams)
        return getattr(importlib.import_module(f"z3st.{module}"), func)


# --. geometry and local frame --..
def frame(d):
    """Hexagon geometry from the mesh, and the local frame of nodes and cells."""
    X, cells = d["X"], d["cells"]
    r = np.hypot(X[:, 0], X[:, 1])
    corner = X[np.argmax(r)]
    a0 = np.arctan2(corner[1], corner[0]) % (np.pi / 3)

    def local(p):
        sector = np.floor(((np.arctan2(p[:, 1], p[:, 0]) - a0) % (2 * np.pi)) / (np.pi / 3)).astype(int) % 6
        phi_n = a0 + sector * np.pi / 3 + np.pi / 6
        n = np.stack([np.cos(phi_n), np.sin(phi_n), 0 * phi_n], axis=1)
        t = np.stack([-np.sin(phi_n), np.cos(phi_n), 0 * phi_n], axis=1)
        a = (p * n).sum(1)
        return {"sector": sector, "n": n, "t": t, "a": a, "s": (p * t).sum(1), "z": p[:, 2]}

    nodes, cent = local(X), local(X[cells].mean(axis=1))
    a_in, a_out = nodes["a"].min(), nodes["a"].max()
    a_mid = 0.5 * (a_in + a_out)
    L_mid = 2 * a_mid * np.tan(np.pi / 6)
    for f in (nodes, cent):
        f["xi"] = f["a"] - a_mid
        f["s_frac"] = f["s"] / (f["a"] * np.tan(np.pi / 6))
        f["p"] = (f["sector"] + 0.5 * (f["s_frac"] + 1)) * L_mid
    names = []
    for m in range(6):
        deg = int(round(np.degrees(a0 + m * np.pi / 3 + np.pi / 6))) % 360
        names.append(COMPASS.get(deg, f"normal {deg}°"))
    z = X[:, 2]
    return {"nodes": nodes, "cells": cent, "a0": a0, "t": a_out - a_in, "a_mid": a_mid,
            "L_mid": L_mid, "D": 2 * r.max(), "z0": z.min(), "H": np.ptp(z),
            "is_3d": cells.shape[1] == 8, "flats": names}


def perimeter_point(fr, p, xi=0.0):
    """x, y and outward normal of the perimeter coordinate p at wall position xi."""
    m = np.floor(p / fr["L_mid"]).astype(int) % 6
    s_frac = 2 * (p / fr["L_mid"] - np.floor(p / fr["L_mid"])) - 1
    phi_n = fr["a0"] + m * np.pi / 3 + np.pi / 6
    a = fr["a_mid"] + xi
    s = s_frac * a * np.tan(np.pi / 6)
    n = np.stack([np.cos(phi_n), np.sin(phi_n)], axis=-1)
    return a * n[:, 0] - s * n[:, 1], a * n[:, 1] + s * n[:, 0], n


# --. section integrals (2x2x2 Gauss on trilinear hexahedra, VTK order) --..
_REF = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                 [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=float)
_G = 0.5 + np.array([-1, 1]) * 0.5 / np.sqrt(3)
GAUSS_POINTS = np.array([[a, b, c] for a in _G for b in _G for c in _G])


def shape_functions():
    xi = GAUSS_POINTS[:, None, :]
    lin = np.where(_REF[None] == 1, xi, 1 - xi)            # (g, n, 3)
    N = lin.prod(axis=2)
    dN = np.empty((len(GAUSS_POINTS), 8, 3))
    sgn = np.where(_REF == 1, 1.0, -1.0)
    for k in range(3):
        others = [j for j in range(3) if j != k]
        dN[:, :, k] = sgn[None, :, k] * lin[:, :, others].prod(axis=2)
    return N, dN


def sections(d, fr):
    """Per z-layer: height, inertia tensor and int eps_zz dx, dy (dx, dy from
    the layer centroid), with eps_zz = du_z/dz of the nodal u at the Gauss
    points."""
    X, cells = d["X"], d["cells"]
    N, dN = shape_functions()
    Xc = X[cells]
    J = np.einsum("gnk,cnd->cgdk", dN, Xc)
    w = np.abs(np.linalg.det(J)) / len(GAUSS_POINTS)
    xg = np.einsum("gn,cnd->cgd", N, Xc)
    dNdz = np.einsum("gnk,cgk->cgn", dN, np.linalg.inv(J)[..., 2])

    layers, inv = levels(fr["cells"]["z"])
    dz = np.bincount(inv, weights=np.ptp(Xc[:, :, 2], axis=1)) / np.bincount(inv)
    L = lambda v: np.bincount(inv, weights=v) / dz
    A = L(w.sum(1))
    cx, cy = L((w * xg[..., 0]).sum(1)) / A, L((w * xg[..., 1]).sum(1)) / A
    dx = xg[..., 0] - cx[inv][:, None]
    dy = xg[..., 1] - cy[inv][:, None]
    I = np.empty((len(layers), 2, 2))
    I[:, 0, 0], I[:, 1, 1] = L((w * dx * dx).sum(1)), L((w * dy * dy).sum(1))
    I[:, 0, 1] = I[:, 1, 0] = L((w * dx * dy).sum(1))
    ezz = np.einsum("cgn,cn->cg", dNdz, d["u"][cells, 2])
    m_eps = np.stack([L((w * ezz * dx).sum(1)), L((w * ezz * dy).sum(1))], axis=1)
    return {"z": layers, "I": I, "m_eps": m_eps}


def rotations(d):
    """Per plane of nodes: z and the slopes g of the plane fit of u_z,
    u_z = c + g . (x - x_c, y - y_c), each node weighted by its share of the
    cell faces (V / 8 h of every cell around it). Needs a mesh extruded
    along z: the same nodes in x, y on every plane."""
    X, cells, uz = d["X"], d["cells"], d["u"][:, 2]
    planes, inv = levels(X[:, 2])
    if len(set(np.bincount(inv))) != 1:
        raise ValueError("curvature 'rotation' needs a mesh extruded along z (equal node planes): use 'gauss'")
    _, dN = shape_functions()
    Xc = X[cells]
    V = np.abs(np.linalg.det(np.einsum("gnk,cnd->cgdk", dN, Xc))).sum(1) / len(GAUSS_POINTS)
    h = np.ptp(Xc[:, :, 2], axis=1)
    wn = np.bincount(cells.ravel(), weights=np.repeat(V / (8 * h), 8), minlength=len(X))
    P = lambda v: np.bincount(inv, weights=wn * v)
    W = P(np.ones(len(X)))
    dx, dy = X[:, 0] - (P(X[:, 0]) / W)[inv], X[:, 1] - (P(X[:, 1]) / W)[inv]
    A = np.stack([np.stack([P(dx * dx), P(dx * dy)], -1), np.stack([P(dx * dy), P(dy * dy)], -1)], 1)
    g = np.linalg.solve(A, np.stack([P(dx * uz), P(dy * uz)], -1)[..., None])[..., 0]
    return planes, g


def axis_curvature(d, fr, method="rotation"):
    """u'' of the axis per z-layer, (z, (n, 2)):
    rotation  slope of the section rotations, -dg/dz between consecutive node planes;
    gauss     -I^-1 int eps_zz (dx, dy) dA with eps_zz from the nodal u (sections)."""
    if method == "rotation":
        z, g = rotations(d)
        return 0.5 * (z[1:] + z[:-1]), -np.diff(g, axis=0) / np.diff(z)[:, None]
    if method == "gauss":
        sec = sections(d, fr)
        return sec["z"], -np.einsum("lij,lj->li", np.linalg.inv(sec["I"]), sec["m_eps"])
    raise ValueError(f"curvature: {method}, expected one of {CURVATURE}")


def integrate_twice(z, k):
    """u'' = k along z with u = u' = 0 at z[0]."""
    slope = np.concatenate([[0.0], np.cumsum(0.5 * (k[1:] + k[:-1]) * np.diff(z))])
    return np.concatenate([[0.0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * np.diff(z))])


def chord(z, u):
    """u measured from the straight line through its two ends."""
    return u - (u[0] + (u[-1] - u[0]) * (z - z[0]) / (z[-1] - z[0]))


def levels(v):
    """Distinct values of v (rounded to 1e-9) and the index of every entry among them."""
    return np.unique(np.round(v, 9), return_inverse=True)


def level_mean(v, values):
    """Distinct values of v and the mean of ``values``, (n,) or (n, k), on each."""
    lev, inv = levels(v)
    cnt = np.bincount(inv)
    if values.ndim == 1:
        return lev, np.bincount(inv, weights=values) / cnt
    return lev, np.stack([np.bincount(inv, weights=c) / cnt for c in values.T], axis=1)


def section_mean_u(f, u):
    """Mean in-plane displacement of the nodes of each section, at every node (u_z left 0)."""
    _, inv = levels(f["z"])
    out = np.zeros_like(u)
    out[:, :2] = level_mean(f["z"], u[:, :2])[1][inv]
    return out


# --. closed forms --..
class Radial:
    """Through-wall gradient: inner flux q, outer T_o, k(T) linear. No bow;
    along s the thick cylinder of the same perimeter and thickness, and the
    slab sigma_ss in the middle half of each flat."""

    bows = False

    def __init__(self, mat, bcs, fr):
        th = {bc["type"]: bc for bc in bcs["thermal"]["steel"]}
        self.q = -float(th["Neumann"]["flux"])              # (W/m2) into the wall
        self.T_o = float(th["Dirichlet"]["temperature"])
        k = card_hook(mat["k"])
        self.k0, self.k1 = k(self.T_o), k(self.T_o + 1.0) - k(self.T_o)
        self.mat = mat
        self.t = fr["t"]
        self.Rc = 3 * fr["L_mid"] / np.pi                   # same mid-wall perimeter 6 L
        self.a, self.b = self.Rc - self.t / 2, self.Rc + self.t / 2
        self.plane_strain = not fr["is_3d"]

    def _T(self, phi):
        """Kirchhoff inverse: int_{T_o}^{T} k = phi, k linear."""
        if abs(self.k1) < 1e-14:
            return self.T_o + phi / self.k0
        return self.T_o + (-self.k0 + np.sqrt(self.k0**2 + 2 * self.k1 * phi)) / self.k1

    def cylinder(self, xi):
        """Thick cylinder at r = Rc + xi (Timoshenko & Goodier, sec. 150)."""
        E, nu, al, Tr = (self.mat[k] for k in ("E", "nu", "alpha", "T_ref"))
        a, b = self.a, self.b
        rr = np.linspace(a, b, 4001)
        th = self._T(self.q * a * np.log(b / rr)) - Tr
        Ir = np.concatenate([[0.0], np.cumsum(0.5 * (th[1:] * rr[1:] + th[:-1] * rr[:-1]) * np.diff(rr))])
        Ib = Ir[-1]
        r = self.Rc + np.atleast_1d(xi)
        thr, Irr = np.interp(r, rr, th), np.interp(r, rr, Ir)
        c = E * al / (1 - nu)
        s_r = c / r**2 * ((r**2 - a**2) / (b**2 - a**2) * Ib - Irr)
        s_t = c / r**2 * ((r**2 + a**2) / (b**2 - a**2) * Ib + Irr - thr * r**2)
        s_z = c * ((2 * nu if self.plane_strain else 2.0) / (b**2 - a**2) * Ib - thr)
        e_r = (s_r - nu * (s_t + s_z)) / E + al * thr
        e_t = (s_t - nu * (s_r + s_z)) / E + al * thr
        e_z = (s_z - nu * (s_r + s_t)) / E + al * thr
        vm = np.sqrt(0.5 * ((s_r - s_t)**2 + (s_t - s_z)**2 + (s_z - s_r)**2))
        return {"vm": vm, "ss": s_t, "eps_ss": e_t, "eps_zz": e_z, "eps_nn": e_r, "u_n": r * e_t}

    def slab_ss(self, xi):
        """Slab: sigma_ss = alpha E / (1 - nu) (T_mean - T(xi))."""
        E, nu, al = self.mat["E"], self.mat["nu"], self.mat["alpha"]
        x = np.linspace(-self.t / 2, self.t / 2, 2001)
        T = self._T(self.q * (self.t / 2 - x))
        return al * E / (1 - nu) * (T.mean() - np.interp(xi, x, T))

    def references(self, fr, z, layers):
        """Along-s reference curves, per panel key: list of (label, style, p, v)."""
        if fr["is_3d"] and min(z - fr["z0"], fr["z0"] + fr["H"] - z) < 0.2 * fr["H"]:
            return {}, "closed forms valid far from the ends only: FEM only at this height"
        p = np.linspace(0, 6 * fr["L_mid"], 601)
        out = {}
        for side, (xi_c, xi_n) in layers.items():
            cyl_c, cyl_n = self.cylinder(xi_c), self.cylinder(xi_n)
            for key in ("vm", "ss", "eps_ss", "eps_zz", "eps_nn"):
                out.setdefault(key, []).append((f"cylinder, {side}", side, p, np.full_like(p, cyl_c[key][0])))
            out.setdefault("u_n", []).append((f"cylinder, {side}", side, p, np.full_like(p, cyl_n["u_n"][0])))
            window = np.abs(2 * (p / fr["L_mid"] % 1) - 1) < 0.5
            out["ss"].append((f"slab (|s| < L/4), {side}", "slab", p,
                              np.where(window, self.slab_ss(xi_c), np.nan)))
        return out, (f"closed forms: cylinder R = {self.Rc * 1e3:.2f} mm (same perimeter), "
                     f"t = {self.t * 1e3:.2f} mm, same q and T_o; slab = flat far from the vertices")

    def kappa(self, z):
        return np.zeros_like(z)

    def w(self, z):
        return np.zeros_like(z)


class VP1:
    """T linear across the section, from T1 (cold corner) to T2 (hot corner),
    as in IAEA VP1 / VTB hex_duct_linear."""

    bows = True

    def __init__(self, module, mat, case_dir, fr):
        self.m = import_case(module, case_dir)
        self.mat = mat
        self.e = -np.array([np.cos(self.m.PHI_HOT), np.sin(self.m.PHI_HOT)])   # towards the cold corner
        self.Rc = 3 * fr["L_mid"] / np.pi
        self._zz = np.linspace(fr["z0"], fr["z0"] + fr["H"], 40001)

    def kappa(self, z):
        return self.mat["alpha"] * (self.m.T2(z) - self.m.T1(z)) / self.m.D

    def w(self, z):
        return np.interp(z, self._zz, integrate_twice(self._zz, self.kappa(self._zz)))

    def u_z(self, z):
        zz = self._zz
        th = 0.5 * (self.m.T1(zz) + self.m.T2(zz)) - self.mat["T_ref"]
        uz = np.concatenate([[0.0], np.cumsum(0.5 * (th[1:] + th[:-1]) * np.diff(zz))]) * self.mat["alpha"]
        return np.interp(z, zz, uz)

    def _linear_at(self, z):
        """T linear in (x, y, z) around z: T1 and T2 constant along z there."""
        return all(abs(f(z + 1e-3) - f(z - 1e-3)) < 1e-9 for f in (self.m.T1, self.m.T2))

    def _free(self, x, y, z):
        """Stress-free solution of a linear T: theta and u at (x, y, z)."""
        T = lambda X, Y: float(np.ravel(self.m.T_vp1(np.array([[X], [Y], [z]])))[0])
        h = 1e-3
        th0 = T(0.0, 0.0) - self.mat["T_ref"]
        g = np.array([(T(h, 0.0) - T(-h, 0.0)) / (2 * h), (T(0.0, h) - T(0.0, -h)) / (2 * h), 0.0])
        P = np.stack([x, y, np.full_like(x, z)], axis=1)
        th = th0 + P @ g
        u = self.mat["alpha"] * (th[:, None] * P - 0.5 * (P**2).sum(1)[:, None] * g)
        return th, u

    def references(self, fr, z, layers):
        if not self._linear_at(z) or z - fr["z0"] < 0.2 * fr["H"]:
            return {}, "no closed form at this height (clamp zone or axial ramp): FEM only"
        al = self.mat["alpha"]
        p = np.linspace(0, 6 * fr["L_mid"], 601)
        x0, y0, _ = perimeter_point(fr, p, 0.0)
        ang = np.arctan2(y0, x0)                              # cylinder at the same polar angle
        out = {}
        for side, (xi_c, xi_n) in layers.items():
            x, y, _ = perimeter_point(fr, p, xi_c)
            th, _ = self._free(x, y, z)
            for key, v in (("vm", 0 * th), ("ss", 0 * th), ("eps_ss", al * th),
                           ("eps_zz", al * th), ("eps_nn", al * th)):
                out.setdefault(key, []).append((f"hexagon closed form, {side}", "hex", p, v))
            x, y, n = perimeter_point(fr, p, xi_n)
            _, u = self._free(x, y, z)
            u0 = self._free(np.zeros(1), np.zeros(1), z)[1][0, :2]          # section centre
            out.setdefault("u_n", []).append((f"hexagon closed form, {side}", "hex", p,
                                              ((u[:, :2] - u0) * n).sum(1)))
            for xi, keys in ((xi_c, ("vm", "ss", "eps_ss", "eps_zz", "eps_nn")), (xi_n, ("u_n",))):
                r = self.Rc + xi
                th, u = self._free(r * np.cos(ang), r * np.sin(ang), z)
                vals = {"vm": 0 * th, "ss": 0 * th, "eps_ss": al * th, "eps_zz": al * th, "eps_nn": al * th,
                        "u_n": (u[:, 0] - u0[0]) * np.cos(ang) + (u[:, 1] - u0[1]) * np.sin(ang)}
                for key in keys:
                    out[key].append((f"cylinder, {side}", side, p, vals[key]))
        return out, (f"closed forms (T linear: stress-free far from the clamp, rigid motion of the base zone "
                     f"not included); cylinder R = {self.Rc * 1e3:.2f} mm (same perimeter) at the same polar angle")


class VP1Tdep(VP1):
    """VP1 with a T-dependent card (E(T) hook, eigenstrain hook in place of
    alpha), as VP1/1515Ti_Tdependent/non-regression.py: on each section
    eps_th(T) of the mid-wall line is fitted by plane sections, eps ~ a + b.(x, y),
    weighted by E(T) ds; kappa = -b.e, u_z = int a dz. For constant alpha and E
    it is the VP1 closed form. Thermal part of the hook only (no swelling, no
    imposed creep in VP1)."""

    def __init__(self, module, mat, case_dir, fr):
        super().__init__(module, mat, case_dir, fr)
        E = card_hook(mat["E"])
        eps_th = card_hook(mat["eigenstrain"].rsplit(".", 1)[0] + ".thermal_strain")
        law = mat["expansion_law"] or "Sobolev"   # native default of steel_1515Ti_Tdep.eigenstrain
        p = (np.arange(6 * 400) + 0.5) * fr["L_mid"] / 400       # mid-wall line, 400 points a flat
        x, y, _ = perimeter_point(fr, p, 0.0)
        A = np.stack([np.ones_like(x), x, y], axis=1)
        self._zk = np.linspace(fr["z0"], fr["z0"] + fr["H"], 4001)
        c = np.empty((len(self._zk), 3))
        for i, z in enumerate(self._zk):
            T = self.m.T_vp1(np.array([x, y, np.full_like(x, z)]))
            w = E(T)
            c[i] = np.linalg.solve(A.T @ (w[:, None] * A), A.T @ (w * eps_th(T, mat["T_ref"], law)))
        self._a, self._k = c[:, 0], -c[:, 1:] @ self.e

    def kappa(self, z):
        return np.interp(z, self._zk, self._k)

    def u_z(self, z):
        uz = np.concatenate([[0.0], np.cumsum(0.5 * (self._a[1:] + self._a[:-1]) * np.diff(self._zk))])
        return np.interp(z, self._zk, uz)

    def references(self, fr, z, layers):
        return {}, "T-dependent card: eps_th(T) not linear in x, no stress-free solution along s: FEM only"


class VP2(VP1):
    """VP1 closed form times the section factor C of the VP2 temperature
    (IAEA VP2): kappa = alpha int theta h dp / int h^2 dp = C alpha (T2 - T1) / D,
    h along the hot-corner direction, p the mid-wall perimeter of the mesh.
    For T1 on the cold half, T2 on the hot half, linear between, C = 4/3
    (IWGFR/75 AT1BOW). The section-mean T is (T1 + T2) / 2: u_z as VP1."""

    def __init__(self, module, mat, case_dir, fr):
        super().__init__(module, mat, case_dir, fr)
        p = np.linspace(0.0, 6 * fr["L_mid"], 60001)
        x, y, _ = perimeter_point(fr, p, 0.0)
        h = x * np.cos(self.m.PHI_HOT) + y * np.sin(self.m.PHI_HOT)
        g = self.m.section_shape(h)
        self.C = float(np.trapezoid((g - np.trapezoid(g, p) / p[-1]) * h, p) / np.trapezoid(h**2, p) * self.m.D)
        if abs(self.C - 4.0 / 3.0) > 1e-3:
            raise ValueError(f"VP2 section factor C = {self.C:.5f}, expected 4/3: geometry.yaml and the mesh differ")

    def kappa(self, z):
        return self.C * super().kappa(z)

    def references(self, fr, z, layers):
        return {}, "T not linear in (x, y): no stress-free closed form, FEM only"


def closed_form(cfg, mat, case_dir, fr):
    """Closed form of post.yaml 'closed_form': none | radial | vp1:<module> | vp2:<module>."""
    kind = str(cfg.get("closed_form", "none"))
    if kind == "none":
        return None
    if kind == "radial":
        with open(os.path.join(case_dir, cfg["boundary_conditions"])) as fh:
            return Radial(mat, yaml.safe_load(fh), fr)
    name, _, module_path = kind.partition(":")
    mod_dir, module = os.path.split(os.path.normpath(os.path.join(case_dir, module_path)))
    if name == "vp1":
        return (VP1 if "alpha" in mat else VP1Tdep)(module, mat, mod_dir, fr)
    if name == "vp2":
        return VP2(module, mat, mod_dir, fr)
    raise ValueError(f"closed_form: {kind}, expected none | radial | vp1:<module> | vp2:<module>")


# --. analysis --..
def analyse(d, support="free", closed=None, curvature=CURVATURE[0]):
    """FEM quantities of one dataset, projected on the closed-form bowing
    direction when there is one; curvature: rotation | gauss (axis_curvature)."""
    fr = frame(d)
    c = fr["cells"]
    S, E = d["S"], d["E"]
    res = {"frame": fr, "support": support, "data": d, "closed": closed,
           "vm": von_mises(S),
           "ss": np.einsum("ci,cij,cj->c", c["t"], S, c["t"]),
           "eps_ss": np.einsum("ci,cij,cj->c", c["t"], E, c["t"]),
           "eps_nn": np.einsum("ci,cij,cj->c", c["n"], E, c["n"]),
           "eps_zz": E[:, 2, 2],
           "u_n": ((d["u"] - section_mean_u(fr["nodes"], d["u"])) * fr["nodes"]["n"]).sum(1)}
    if not fr["is_3d"]:
        return res
    z_sec, kap = axis_curvature(d, fr, curvature)
    if closed is not None and closed.bows:
        e = closed.e
    else:
        k_max = kap[np.argmax(np.linalg.norm(kap, axis=1))]
        e = k_max / np.linalg.norm(k_max) if np.linalg.norm(k_max) > 1e-9 else np.array([1.0, 0.0])
    zn, ubar = level_mean(fr["nodes"]["z"], d["u"])
    w = ubar[:, :2] @ e
    res.update({"e": e, "e_perp": np.array([-e[1], e[0]]), "z_sec": z_sec, "kappa": kap @ e,
                "z_nodes": zn, "u_bar": ubar, "w": w if support == "clamped" else chord(zn, w)})
    return res


def check_same_case(runs, ref, T_tol):
    """Exit unless every analyse result of ``runs`` {label: res} has the mesh,
    the nodal T (within T_tol, K) and the bowing direction of ``ref``: results
    of different cases are never compared."""
    for lab, r in runs.items():
        if not (np.array_equal(r["data"]["cells"], ref["data"]["cells"]) and np.allclose(r["data"]["X"], ref["data"]["X"])):
            sys.exit(f"{lab}: mesh differs from the reference run")
        dT = np.abs(r["data"]["T"] - ref["data"]["T"]).max()
        if dT > T_tol:
            sys.exit(f"T of {lab} and the reference differ by up to {dT:.2e} K (> {T_tol} K): not the same case")
        if not np.allclose(r["e"], ref["e"], atol=1e-6):   # w of every run along the same direction
            sys.exit(f"{lab}: bowing direction {r['e']} differs from the reference run {ref['e']}")


def max_stresses(res):
    fr, c = res["frame"], res["frame"]["cells"]
    C = res["data"]["X"][res["data"]["cells"]].mean(axis=1)
    szz = res["data"]["S"][:, 2, 2]
    out = {}
    for name, v, k in (("von Mises", res["vm"], np.argmax(res["vm"])),
                       ("sigma_ss max", res["ss"], np.argmax(res["ss"])),
                       ("sigma_ss min", res["ss"], np.argmin(res["ss"])),
                       ("|sigma_zz| max", szz, np.argmax(np.abs(szz)))):
        p = c["p"][k] % fr["L_mid"]
        out[name] = {"MPa": float(v[k] * 1e-6), "x_m": float(C[k, 0]), "y_m": float(C[k, 1]),
                     "z_m": float(C[k, 2]), "flat": fr["flats"][c["sector"][k]],
                     "s_mm": float(c["s"][k] * 1e3), "xi_mm": float(c["xi"][k] * 1e3),
                     "to_vertex_mm": float(min(p, fr["L_mid"] - p) * 1e3)}
    return out


def stations(res, cfg_z=None):
    fr = res["frame"]
    if cfg_z:
        return np.array(cfg_z, dtype=float)
    return fr["z0"] + fr["H"] * np.array([0.25, 0.5, 0.75, 1.0])


def beam_table(runs, zs):
    """Closed form and every run at the stations zs; a run with a closed form
    other than that of the first run also gets its own closed-form values."""
    cf = runs[0][1]["closed"]
    rows = []
    for z in zs:
        row = {"z_m": float(z)}
        if cf is not None:
            row["w_closed_mm"] = float(cf.w(np.array([z]))[0] * 1e3)
            row["kappa_closed"] = float(cf.kappa(np.array([z]))[0])
        for label, r in runs:
            row[f"w_{label}_mm"] = float(np.interp(z, r["z_nodes"], r["w"]) * 1e3)
            row[f"kappa_{label}"] = float(np.interp(z, r["z_sec"], r["kappa"]))
            if r["closed"] is not None and r["closed"] is not cf:
                row[f"w_closed_{label}_mm"] = float(r["closed"].w(np.array([z]))[0] * 1e3)
                row[f"kappa_closed_{label}"] = float(r["closed"].kappa(np.array([z]))[0])
        rows.append(row)
    return rows


def _closed_forms(runs):
    """Distinct closed forms of the runs: (label of the first run with it, closed form, colour)."""
    out = []
    for (label, r), color in zip(runs, RUN_COLORS):
        if r["closed"] is not None and all(r["closed"] is not c for _, c, _ in out):
            out.append((label, r["closed"], color))
    return out
