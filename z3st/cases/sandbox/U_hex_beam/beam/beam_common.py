#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# beam_common: what beam_ET and beam_EB read in the same way (case, wall section, card, T, sums, BCs, mesh)
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Case files, hexagonal wall, material card, temperature, section sums (D, r*), boundary conditions and 1D mesh
shared by beam_ET (Timoshenko) and beam_EB (Euler-Bernoulli), so that the two differ only in the beam model.
No beam model and no shear here; neither beam_ET nor beam_EB imports the other.
"""

import importlib
import os
from types import SimpleNamespace

import numpy as np
import yaml
from dolfinx.io import gmsh as gmshio
from mpi4py import MPI

CASE_DIR = os.getcwd()   # default case folder: the current one, as python -m z3st
COMP = {"u_z": 0, "w_x": 1, "w_y": 2, "theta_x": 3, "theta_y": 4}


class HexSection:
    """Quadrature points xy (n_pts, 2) (m), weights dA (m^2), A (m^2), I_xx = int y^2, I_yy = int x^2 (m^4) of the wall.

    wall = "real": the annulus of thickness t (exact integrals); "midline": the thin wall on the mid-wall contour,
    weight t ds (same A = 6 a_m t, I of the thin wall 5 a_m^3 t / 2), as the IAEA closed forms."""

    SPLITS = (0.25, 0.5, 0.75)   # fractions along each flat where the wall is split

    def __init__(self, D, t, orientation="flat", n_gauss=4, wall="real"):
        a_o = 0.5 * float(D)
        a_i = a_o - 2.0 * float(t) / np.sqrt(3.0)
        self.a_m = 0.5 * (a_o + a_i)                             # mid-wall circumradius (m)
        phi0 = np.pi / 2 if orientation == "vertical" else 0.0   # first corner on +y or +x
        ang = phi0 + np.arange(7) * np.pi / 3
        ring = np.column_stack([np.cos(ang), np.sin(ang)])       # unit corners, closed
        P_o, P_i = a_o * ring, a_i * ring
        g, wg = np.polynomial.legendre.leggauss(n_gauss)
        xi, eta = (a.ravel() for a in np.meshgrid(g, g, indexing="ij"))
        w2 = np.outer(wg, wg).ravel()
        # bilinear map of each trapezoid: inner face eta = -1, outer face eta = +1
        N = 0.25 * np.array([(1 - xi) * (1 - eta), (1 + xi) * (1 - eta), (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
        dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
        dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
        f_edges = np.concatenate([[0.0], self.SPLITS, [1.0]])
        xy, dA = [], []
        for k in range(6):
            for f0, f1 in zip(f_edges[:-1], f_edges[1:]):
                pi = [P_i[k] + f * (P_i[k + 1] - P_i[k]) for f in (f0, f1)]
                po = [P_o[k] + f * (P_o[k + 1] - P_o[k]) for f in (f0, f1)]
                corners = np.array([pi[0], pi[1], po[1], po[0]])
                J_xi, J_eta = dN_dxi.T @ corners, dN_deta.T @ corners
                xy.append(N.T @ corners)
                dA.append(w2 * np.abs(J_xi[:, 0] * J_eta[:, 1] - J_xi[:, 1] * J_eta[:, 0]))
        self.xy, self.dA = np.vstack(xy), np.concatenate(dA)
        if wall == "midline":   # thin wall: weight t ds on the mid-wall hexagon (circumradius a_m), the IAEA closed forms
            P_m = self.a_m * ring
            xy, dA = [], []
            for k in range(6):
                for f0, f1 in zip(f_edges[:-1], f_edges[1:]):
                    f = f0 + 0.5 * (g + 1.0) * (f1 - f0)     # Gauss points along the segment of the flat, fraction of the side
                    xy.append(P_m[k] + f[:, None] * (P_m[k + 1] - P_m[k]))
                    dA.append(0.5 * (f1 - f0) * wg * np.linalg.norm(P_m[k + 1] - P_m[k]) * float(t))   # t ds (m^2)
            self.xy, self.dA = np.vstack(xy), np.concatenate(dA)
        elif wall != "real":
            raise ValueError(f"wall = {wall!r}: real or midline expected")
        self.A = float(self.dA.sum())
        self.I_xx = float(np.sum(self.dA * self.xy[:, 1] ** 2))
        self.I_yy = float(np.sum(self.dA * self.xy[:, 0] ** 2))

    def field(self, fun, z):
        """fun(x) at the quadrature points and the heights z, shape (n_pts, len(z)); fun takes x = (x, y, z) arrays."""
        z = np.atleast_1d(np.asarray(z, dtype=float))
        x = (self.xy[:, 0][:, None], self.xy[:, 1][:, None], z[None, :])
        return np.broadcast_to(fun(x), (len(self.dA), len(z)))


def load_case(case_dir=CASE_DIR):
    """The case files of case_dir (input, geometry, boundary_conditions, card), the section and the stations."""
    case_dir = os.path.abspath(case_dir)

    def load(name):
        with open(os.path.join(case_dir, name)) as fh:
            return yaml.safe_load(fh)

    inp = load("input.yaml")
    geo = load(inp.get("geometry_path", "geometry.yaml"))
    mat_name, mat_path = next(iter(inp["materials"].items()))
    H = float(geo["H"])
    stations = {"bottom": 0.0, "top": H}
    stations.update({k: float(v) for k, v in (geo.get("stations") or {}).items()})
    sec = HexSection(float(geo["D"]), float(geo["t"]), geo.get("orientation", "flat"),
                     inp.get("section", {}).get("n_gauss", 4), geo.get("wall", "real"))
    return SimpleNamespace(dir=case_dir, inp=inp, geo=geo, bcs=load(inp.get("boundary_conditions_path", "boundary_conditions.yaml")),
                           mat_name=mat_name, mat_path=os.path.normpath(os.path.join(case_dir, mat_path)),
                           mat=load(mat_path), H=H, stations=stations, section=sec)


def mechanical(c, kind):
    """The mechanical entries of one type (Dirichlet, Neumann, Contact, Body)."""
    return [bc for bc in (c.bcs.get("mechanical", {}).get(c.mat_name) or []) if bc.get("type") == kind]


def parse_bcs(c):
    """Dirichlet {comp: {region: value}} and loads [(region, comp, value)], as in beam1d."""
    fix = {k: {} for k in COMP}
    loads = []
    for bc in mechanical(c, "Dirichlet"):
        r = bc["region"]
        for k, val in zip(("w_x", "w_y", "u_z"), bc.get("displacement") or []):
            if val is not None:
                fix[k][r] = float(val)
        for k, val in zip(("theta_x", "theta_y"), bc.get("rotation") or []):
            if val is not None:
                fix[k][r] = float(val)
    for bc in mechanical(c, "Neumann"):
        r = bc["region"]
        loads += [(r, k, float(F)) for k, F in zip(("w_x", "w_y", "u_z"), bc.get("force") or [])]
        loads += [(r, k, float(m)) for k, m in zip(("theta_x", "theta_y"), bc.get("moment") or [])]
    if mechanical(c, "Contact"):
        raise NotImplementedError("Contact: no contact mode in the code to solve this boundary condition")
    if mechanical(c, "Body"):
        raise NotImplementedError("Body (gravity): not implemented")
    return fix, loads


def card_hook(path):
    """Function of a card hook, module.func of the z3st package."""
    module, func = path.rsplit(".", 1)
    return getattr(importlib.import_module(f"z3st.{module}"), func)


def alpha_function(alpha):
    """alpha(T) (1/K) from the card entry: a number or a secant table {T: [K], value: [1/K]}."""
    if isinstance(alpha, dict):
        T_tab, a_tab = np.asarray(alpha["T"], dtype=float), np.asarray(alpha["value"], dtype=float)
        return lambda T: np.interp(T, T_tab, a_tab)
    return lambda T: float(alpha) + 0.0 * T


def card_functions(mat):
    """E(T) (Pa) and eps*(T) (-) of the card, T in K, numpy in and out."""
    E = mat["E"]
    E_fun = card_hook(E) if isinstance(E, str) else (lambda T, E=float(E): E + 0.0 * T)
    T_ref = float(mat["T_ref"])
    if "alpha" in mat:
        alpha = alpha_function(mat["alpha"])
        eps_fun = lambda T: alpha(T) * (T - T_ref)   # noqa: E731
    else:
        for key in ("swelling_law", "axial_creep_law"):
            if str(mat.get(key) or "none").lower() != "none":
                raise NotImplementedError(f"card {key} = {mat[key]}: only the thermal strain of the eigenstrain hook is used")
        th, law = card_hook(mat["eigenstrain"].rsplit(".", 1)[0] + ".thermal_strain"), mat.get("expansion_law") or "Sobolev"
        eps_fun = lambda T: th(T, T_ref, law)   # noqa: E731
    return E_fun, eps_fun


def temperature(c):
    """T(x) (K) of the case, x = (x, y, z) numpy arrays: the expression of the thermal entry (the z3st syntax,
    evaluated with eval on numpy arrays: the case input is trusted)."""
    entries = c.bcs.get("thermal", {}).get(c.mat_name, [])
    if len(entries) != 1 or entries[0]["type"] != "expression":
        raise ValueError(f"thermal: {c.mat_name}: one entry of type expression expected (the whole wall)")
    expr = entries[0]["temperature"]

    def T(x):
        X, Y, Z = np.broadcast_arrays(*x)
        return np.broadcast_to(eval(expr, {"__builtins__": {}, "np": np}, {"x": X, "y": Y, "z": Z}), X.shape)
    return T


def section_sums(sec, T, E_fun, eps_fun, z):
    """EA, Sx, Sy, Kxx, Kyy, Kxy, N, Mx, My at the heights z (arrays of len(z)).

    N = int E eps* dA, Mx = -int E eps* x dA, My = -int E eps* y dA (the r* of the module docstring).
    """
    Tz = sec.field(T, z)
    E = E_fun(Tz)
    Ee = E * eps_fun(Tz)
    dA = sec.dA
    EA = dA @ E
    return {"EA": EA, "Sx": (dA * sec.xy[:, 0]) @ E, "Sy": (dA * sec.xy[:, 1]) @ E,
            "Kxx": (dA * sec.xy[:, 0] ** 2) @ E, "Kyy": (dA * sec.xy[:, 1] ** 2) @ E,
            "Kxy": (dA * sec.xy[:, 0] * sec.xy[:, 1]) @ E,
            "N": dA @ Ee, "Mx": -(dA * sec.xy[:, 0]) @ Ee, "My": -(dA * sec.xy[:, 1]) @ Ee}


def load_mesh(c, path):
    """Mesh and vertex tags of mesh.msh, checked against nz and the stations of geometry.yaml."""
    d = gmshio.read_from_msh(path, MPI.COMM_SELF, rank=0, gdim=1)
    msh, ft = d.mesh, d.facet_tags
    n_el = msh.topology.index_map(1).size_local
    if n_el != int(c.geo["nz"]):
        raise ValueError(f"{path}: {n_el} elements, nz = {c.geo['nz']} in geometry.yaml (re-run gmsh)")
    tags = {name: g.tag for name, g in d.physical_groups.items() if g.dim == 0}
    x = msh.geometry.x[:, 0]
    for name, zc in c.stations.items():
        v = ft.find(tags[name]) if name in tags else []
        if len(v) != 1 or not np.isclose(x[v[0]], zc):
            raise ValueError(f"{path}: station '{name}' at z = {zc} m is not a tagged vertex (check mesh.geo)")
    msh.topology.create_connectivity(0, 1)
    return msh, ft, tags


def sample_heights(z, H, n=801):
    """Heights z_s (m) of the post-processing, the same in beam_EB and beam_ET: the mesh nodes z (m, sorted)
    plus n equispaced heights on [0, H] (m), dropping those within 1e-9 m of a node (np.gradient in beam_EB
    divides by the spacing, a near-repeat gives a spacing of round-off). Returns zs sorted, increasing.
    """

    # post-processing at the heights z_s (stations and the mesh nodes included)
    zfill = np.linspace(0.0, H, n)
    zfill = zfill[np.abs(zfill[:, None] - z).min(axis=1) > 1e-9]   # no repeat of a node: np.gradient divides by the spacing
    zs = np.sort(np.concatenate([z, zfill]))
    return zs
