#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# beam_ET: IAEA VP1 Timoshenko beam with E(T) and alpha(T) hooks (FEniCSx)
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
One coupled beam in dolfinx for a card with E(T) and alpha(T): the case files,
exact hexagonal section and temperature of beam1d, the 1D gmsh mesh and the
solver of beam_fx.

Unknowns u = (u_z, w_x, w_y, theta_x, theta_y), P2 each, on mesh.msh. The
section strain at (x, y), reference axis the geometric centre, is

    eps = u_z' - x theta_x' - y theta_y' = B . e,   B = (1, -x, -y),  e = (u_z', theta_x', theta_y')

Section sums at the height z, E = E(T(x, y, z)) (Pa), G = E / (2 (1 + nu)),
eps* the free thermal strain (-), over the wall A_w (m^2):

    D = int E B B^T dA = [[EA, -Sx, -Sy], [-Sx, Kxx, Kxy], [-Sy, Kxy, Kyy]]
    r* = int E eps* B dA = (N*, -int E eps* x dA, -int E eps* y dA)
    GA = K_SHEAR int G dA

with EA = int E, Sa = int E a, Kab = int E a b. Weak form, a, b = x, y:

    int (D e(u)) . e(v) + GA sum_a (w_a' - theta_a)(v_w_a' - v_theta_a) dz
        = int r* . e(v) + sum_a (q_a v_w_a) dz + point forces and moments

The coefficients are evaluated at the Gauss points of the form (a quadrature
element of the same degree). For a constant card S = 0, D is diagonal and the
free bow is Euler-Bernoulli (the shear force vanishes): beam1d. With E(T) the
E-weighted centroid is off the reference axis, so S != 0 and u_z couples to theta.

Card (the card of input.yaml, or --card):
    E          number (Pa) or string path module.func of the z3st package, E(T), T in K
    nu         (-)
    alpha      number (1/K) or table {T: [K], value: [1/K]}, secant from T_ref:
               eps* = alpha(T) (T - T_ref)
    eigenstrain, expansion_law   (instead of alpha; swelling_law and axial_creep_law
               must be none) only the module of eigenstrain is used:
               eps* = <module>.thermal_strain(T, T_ref, law) (-), law = expansion_law
    T_ref      (K);  rho (kg/m^3) for gravity

Boundary conditions as beam1d (Dirichlet displacement and rotation at any
station, Neumann force and moment, Body gravity). Not implemented: Contact.

Run from VP1 with U_hex_beam on PYTHONPATH (Allrun_ET):
    python beam_ET.py [--card CARD.yaml] [--tag NAME]
Writes output/fields_ET[_NAME].npz.
"""

import argparse
import importlib
import os
from types import SimpleNamespace

import basix
import basix.ufl
import numpy as np
import ufl
import yaml
from dolfinx import fem
from petsc4py import PETSc

from beam1d import case as case_mod
from beam1d import thermal
from beam_fx import evaluate, load_mesh, solve_linear

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(CASE_DIR, "output")

K_SHEAR = 0.5       # shear coefficient of a thin-walled closed tube (as beam_timoshenko_fx)
N_QUAD = 4          # quadrature degree of the forms (3 Gauss points)
COMP = {"u_z": 0, "w_x": 1, "w_y": 2, "theta_x": 3, "theta_y": 4}


def card_hook(path):
    """Function of a card hook, module.func of the z3st package."""
    module, func = path.rsplit(".", 1)
    return getattr(importlib.import_module(f"z3st.{module}"), func)


def card_functions(mat):
    """E(T) (Pa) and eps*(T) (-) of the card, T in K, numpy in and out."""
    E = mat["E"]
    E_fun = card_hook(E) if isinstance(E, str) else (lambda T, E=float(E): E + 0.0 * T)
    T_ref = float(mat["T_ref"])
    if "alpha" in mat:
        alpha = thermal.alpha_function(mat["alpha"])
        eps_fun = lambda T: alpha(T) * (T - T_ref)   # noqa: E731
    else:
        for key in ("swelling_law", "axial_creep_law"):
            if str(mat.get(key) or "none").lower() != "none":
                raise NotImplementedError(f"card {key} = {mat[key]}: only the thermal strain of the eigenstrain hook is used")
        th, law = card_hook(mat["eigenstrain"].rsplit(".", 1)[0] + ".thermal_strain"), mat.get("expansion_law") or "Sobolev"
        eps_fun = lambda T: th(T, T_ref, law)   # noqa: E731
    return E_fun, eps_fun


def temperature(c):
    """T(x) (K) of the case, x = (x, y, z); thermal.build also wants a card alpha, here only T is used."""
    return thermal.build(SimpleNamespace(**{**vars(c), "mat": {**c.mat, "alpha": 0.0}}), c.section)[0]


def section_sums(sec, T, E_fun, eps_fun, nu, z):
    """EA, Sx, Sy, Kxx, Kyy, Kxy, GA, N, Mx, My at the heights z (arrays of len(z)).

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
            "GA": K_SHEAR * EA / (2.0 * (1.0 + nu)),
            "N": dA @ Ee, "Mx": -(dA * sec.xy[:, 0]) @ Ee, "My": -(dA * sec.xy[:, 1]) @ Ee}


def quadrature_space(msh, degree):
    """Quadrature-element space of the forms, the Gauss points of each cell and their heights z (n_cells, n_q)."""
    qe = basix.ufl.quadrature_element("interval", degree=degree)
    Q = fem.functionspace(msh, qe)
    pts, _ = basix.make_quadrature(basix.CellType.interval, degree)
    cells = msh.topology.index_map(1).size_local
    x = msh.geometry.x[:, 0]
    nodes = msh.geometry.dofmaps[0][:cells]
    z = x[nodes[:, :1]] + pts[None, :, 0] * (x[nodes[:, 1:2]] - x[nodes[:, :1]])
    return Q, z


def parse_bcs(c):
    """Dirichlet {comp: {region: value}}, loads [(region, comp, value)], line loads q_a (N/m), per beam1d.case."""
    fix = {k: {} for k in COMP}
    loads = []
    for bc in case_mod.mechanical(c, "Dirichlet"):
        r = bc["region"]
        for k, val in zip(("w_x", "w_y", "u_z"), bc.get("displacement") or []):
            if val is not None:
                fix[k][r] = float(val)
        for k, val in zip(("theta_x", "theta_y"), bc.get("rotation") or []):
            if val is not None:
                fix[k][r] = float(val)
    for bc in case_mod.mechanical(c, "Neumann"):
        r = bc["region"]
        loads += [(r, k, float(F)) for k, F in zip(("w_x", "w_y", "u_z"), bc.get("force") or [])]
        loads += [(r, k, float(m)) for k, m in zip(("theta_x", "theta_y"), bc.get("moment") or [])]
    if case_mod.mechanical(c, "Contact"):
        raise NotImplementedError("Contact pads: not in beam_ET")
    g = np.zeros(3)
    for bc in case_mod.mechanical(c, "Body"):
        g += np.asarray(bc.get("gravity") or [0.0, 0.0, 0.0], dtype=float)
    q = float(c.mat.get("rho", 0.0)) * c.section.A * g
    return fix, loads, {"w_x": q[0], "w_y": q[1], "u_z": q[2]}


def solve(c):
    """Solve the case c (beam1d.case.load_case, c.mat the card); returns the fields at the heights z_s."""
    sec, nu = c.section, float(c.mat["nu"])
    E_fun, eps_fun = card_functions(c.mat)
    T = temperature(c)
    fix, loads, q = parse_bcs(c)

    msh, ft, tags = load_mesh(c, os.path.join(c.dir, "mesh.msh"))
    Q, zq = quadrature_space(msh, N_QUAD)
    k = {}
    for key, val in section_sums(sec, T, E_fun, eps_fun, nu, zq.ravel()).items():
        k[key] = fem.Function(Q)
        k[key].x.array[Q.dofmap.list.ravel()] = val   # val in the order of zq.ravel(): cell by cell

    V = fem.functionspace(msh, basix.ufl.element("Lagrange", "interval", 2, shape=(5,)))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    e = lambda f: ufl.as_vector([f[0].dx(0), f[3].dx(0), f[4].dx(0)])   # noqa: E731
    D = ufl.as_matrix([[k["EA"], -k["Sx"], -k["Sy"]], [-k["Sx"], k["Kxx"], k["Kxy"]], [-k["Sy"], k["Kxy"], k["Kyy"]]])
    rstar = ufl.as_vector([k["N"], k["Mx"], k["My"]])
    dx = ufl.Measure("dx", domain=msh, metadata={"quadrature_degree": N_QUAD})
    shear = sum((u[i].dx(0) - u[j]) * (v[i].dx(0) - v[j]) for i, j in ((1, 3), (2, 4)))
    a = (ufl.dot(D * e(u), e(v)) + k["GA"] * shear) * dx
    L = ufl.dot(rstar, e(v)) * dx
    for name, val in q.items():
        L += fem.Constant(msh, PETSc.ScalarType(val)) * v[COMP[name]] * dx

    dofs = lambda comp, r: fem.locate_dofs_topological(V.sub(COMP[comp]), 0, ft.find(tags[r]))   # noqa: E731
    bcs = [fem.dirichletbc(PETSc.ScalarType(val), dofs(comp, r), V.sub(COMP[comp]))
           for comp, d in fix.items() for r, val in d.items()]
    pts = [(dofs(comp, r)[0], F) for r, comp, F in loads]
    sol = fem.Function(V)
    sol.x.array[:] = solve_linear(a, L, bcs, pts).array

    # post-processing at the heights z_s (stations and the mesh nodes included)
    z = np.sort(msh.geometry.x[:, 0])
    zs = np.unique(np.concatenate([np.linspace(0.0, c.H, 801), z]))
    out = {"z": z, "z_s": zs}
    Vd = fem.functionspace(msh, ("DG", 1))
    for name, i in COMP.items():
        f = sol.sub(i).collapse()
        out[f"{name}_s"] = evaluate(f, f.function_space, zs)
    d = {name: evaluate(sol.sub(i).dx(0), Vd, zs) for name, i in (("u_z", 0), ("theta_x", 3), ("theta_y", 4))}
    s = section_sums(sec, T, E_fun, eps_fun, nu, zs)
    ez, kx, ky = d["u_z"], d["theta_x"], d["theta_y"]
    out["N_s"] = s["EA"] * ez - s["Sx"] * kx - s["Sy"] * ky - s["N"]
    out["Mx_s"] = -s["Sx"] * ez + s["Kxx"] * kx + s["Kxy"] * ky - s["Mx"]
    out["My_s"] = -s["Sy"] * ez + s["Kxy"] * kx + s["Kyy"] * ky - s["My"]
    out["Qx_s"] = s["GA"] * (evaluate(sol.sub(1).dx(0), Vd, zs) - out["theta_x_s"])
    out["Qy_s"] = s["GA"] * (evaluate(sol.sub(2).dx(0), Vd, zs) - out["theta_y_s"])
    Tz = sec.field(T, zs)
    x, y = sec.xy[:, 0][:, None], sec.xy[:, 1][:, None]
    out["sigma_zz_s"] = E_fun(Tz) * (ez[None, :] - x * kx[None, :] - y * ky[None, :] - eps_fun(Tz))   # (Pa), (n_pts, n_z)
    out["sums"] = s
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--card", help="material card replacing the one of input.yaml")
    ap.add_argument("--tag", default="", help="suffix of output/fields_ET_<tag>.npz")
    args = ap.parse_args()
    c = case_mod.load_case(CASE_DIR)
    if args.card:
        with open(args.card) as fh:
            c.mat, c.mat_path = yaml.safe_load(fh), os.path.abspath(args.card)
    out = solve(c)
    zs = out["z_s"]
    print(f"[INFO] Case      : {c.dir}")
    print(f"[INFO] Card      : {c.mat_path}")
    print(f"[INFO] Mesh      : {len(out['z']) - 1} elements, P2, shear coefficient {K_SHEAR}")
    for name in ("core_top", "LRP", "top"):
        i = int(np.argmin(np.abs(zs - c.stations[name])))
        print(f"[INFO] {name:9s} : w_y = {out['w_y_s'][i] * 1e3:.6f} mm, w_x = {out['w_x_s'][i] * 1e3:.2e} mm, "
              f"u_z = {out['u_z_s'][i] * 1e3:.6f} mm")
    print(f"[INFO] Tip       : theta_y(H) = {out['theta_y_s'][-1] * 1e3:.6f} mrad")
    print(f"[INFO] Resultants: max |M_x|, |M_y| = {np.abs(out['Mx_s']).max():.2e}, "
          f"{np.abs(out['My_s']).max():.2e} N m, max |N| = {np.abs(out['N_s']).max():.2e} N, "
          f"max |S_y| = {np.abs(out['sums']['Sy']).max():.2e} N m")
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, f"fields_ET{'_' + args.tag if args.tag else ''}.npz")
    np.savez(path, **{k: v for k, v in out.items() if k != "sums"}, **{f"sum_{k}": v for k, v in out["sums"].items()})
    print(f"[INFO] Fields    : {path}")


if __name__ == "__main__":
    main()
