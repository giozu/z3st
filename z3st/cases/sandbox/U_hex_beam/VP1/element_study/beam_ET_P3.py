#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# beam_ET_P3: beam_ET with selectable element degrees (w_x, w_y and theta, u_z), for the element study
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Copy of ../../beam/beam_ET.py (rest of the code unchanged) for element_study.py: the degree of w_a (DEG_W) and of
u_z, theta_a (DEG_TH) are module constants; DEG_W = DEG_TH = 2 is the P2 beam_ET.

One coupled beam in dolfinx for a card with E(T) and alpha(T), self-contained:
it reads the case files (input, geometry, boundary_conditions, card), reads
the 1D mesh CASE_DIR/mesh.msh (nz elements on [0, H] along x, the stations as named physical points),
builds the exact hexagonal wall and the temperature, and solves.

Unknowns u = (u_z, w_x, w_y, theta_x, theta_y), of degree DEG_TH (u_z, theta_a) and DEG_W (w_a), on mesh.msh. The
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
free bow is Euler-Bernoulli (the shear force vanishes): beam_EB. With E(T) the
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

Run (called by element_study.py), CASE_DIR the folder of the case files, default the folder of this file:
    python beam_ET.py [CASE_DIR] [--card CARD.yaml] [--tag NAME]
Writes CASE_DIR/output/fields_ET[_NAME].npz.

Section (HexSection): the undeformed wall between the outer hexagon of
circumradius a_o = D/2 and the inner one a_i = a_o - 2 t / sqrt(3), corners on
+-y ('vertical') or +-x ('flat'), the numbers z3st meshes the 3D wall from.
Each flat is split at 1/4, 1/2, 3/4 into trapezoids, Gauss-Legendre along the
flat and through the wall (bilinear map), so the integrals of a T piecewise
linear along the contour are exact.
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
from dolfinx import fem, geometry
from dolfinx.fem import petsc as fpetsc
from dolfinx.io import gmsh as gmshio
from mpi4py import MPI
from petsc4py import PETSc

CASE_DIR = os.path.dirname(os.path.abspath(__file__))

DEG_W = 3           # degree of w_x, w_y
DEG_TH = 2          # degree of u_z, theta_x, theta_y
K_SHEAR = 0.5       # shear coefficient of a thin-walled closed tube (as beam_timoshenko_fx)
N_QUAD = 4          # quadrature degree of the forms (3 Gauss points)
COMP = {"u_z": 0, "w_x": 1, "w_y": 2, "theta_x": 3, "theta_y": 4}


class HexSection:
    """Quadrature points xy (n_pts, 2) (m), weights dA (m^2), A (m^2), I_xx = int y^2, I_yy = int x^2 (m^4) of the wall."""

    SPLITS = (0.25, 0.5, 0.75)   # fractions along each flat where the wall is split

    def __init__(self, D, t, orientation="flat", n_gauss=4):
        a_o = 0.5 * float(D)
        a_i = a_o - 2.0 * float(t) / np.sqrt(3.0)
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
                     inp.get("section", {}).get("n_gauss", 4))
    return SimpleNamespace(dir=case_dir, geo=geo, bcs=load(inp.get("boundary_conditions_path", "boundary_conditions.yaml")),
                           mat_name=mat_name, mat_path=os.path.normpath(os.path.join(case_dir, mat_path)),
                           mat=load(mat_path), H=H, stations=stations, section=sec)


def mechanical(c, kind):
    """The mechanical entries of one type (Dirichlet, Neumann, Contact, Body)."""
    return [bc for bc in (c.bcs.get("mechanical", {}).get(c.mat_name) or []) if bc.get("type") == kind]


def alpha_function(alpha):
    """alpha(T) (1/K) from the card entry: a number or a secant table {T: [K], value: [1/K]}."""
    if isinstance(alpha, dict):
        T_tab, a_tab = np.asarray(alpha["T"], dtype=float), np.asarray(alpha["value"], dtype=float)
        return lambda T: np.interp(T, T_tab, a_tab)
    return lambda T: float(alpha) + 0.0 * T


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


def evaluate(expr, V, zq):
    """expr (UFL) interpolated into V and evaluated at the heights zq."""
    f = fem.Function(V)
    f.interpolate(fem.Expression(expr, V.element.interpolation_points))
    msh = V.mesh
    pts = np.column_stack([zq, np.zeros_like(zq), np.zeros_like(zq)])
    tree = geometry.bb_tree(msh, msh.topology.dim)
    cells = geometry.compute_colliding_cells(msh, geometry.compute_collisions_points(tree, pts), pts)
    return f.eval(pts, np.array([cells.links(i)[0] for i in range(len(zq))])).ravel()


def solve_linear(a, L, bcs, loads):
    """Solve a = L with the Dirichlet bcs and point loads [(dof, value)] added to the vector (MUMPS)."""
    a, L = fem.form(a), fem.form(L)
    A = fpetsc.assemble_matrix(a, bcs)
    A.assemble()
    b = fpetsc.assemble_vector(L)
    fpetsc.apply_lifting(b, [a], [bcs])
    b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
    for dof, F in loads:
        b.setValue(dof, F, addv=PETSc.InsertMode.ADD_VALUES)
    b.assemble()
    fpetsc.set_bc(b, bcs)
    ksp = PETSc.KSP().create(MPI.COMM_SELF)
    ksp.setOperators(A)
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    ksp.getPC().setFactorSolverType("mumps")
    x = A.createVecRight()
    ksp.solve(b, x)
    if ksp.getConvergedReason() < 0:
        raise RuntimeError(f"MUMPS failed (reason {ksp.getConvergedReason()}): a mechanism in the supports?")
    return x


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
    """Dirichlet {comp: {region: value}}, loads [(region, comp, value)], line loads q_a (N/m), as in beam1d."""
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
        raise NotImplementedError("Contact pads: not in beam_ET")
    g = np.zeros(3)
    for bc in mechanical(c, "Body"):
        g += np.asarray(bc.get("gravity") or [0.0, 0.0, 0.0], dtype=float)
    q = float(c.mat.get("rho", 0.0)) * c.section.A * g
    return fix, loads, {"w_x": q[0], "w_y": q[1], "u_z": q[2]}


def solve(c):
    """Solve the case c (load_case, c.mat the card); returns the fields at the heights z_s."""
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

    P = lambda d: basix.ufl.element("Lagrange", "interval", d)   # noqa: E731
    V = fem.functionspace(msh, basix.ufl.mixed_element([P(DEG_TH), P(DEG_W), P(DEG_W), P(DEG_TH), P(DEG_TH)]))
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

    def dofs(comp, r):
        if r not in tags:
            raise KeyError(f"region '{r}' is not a station of geometry.yaml ({sorted(tags)})")
        return fem.locate_dofs_topological(V.sub(COMP[comp]), 0, ft.find(tags[r]))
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
    ap.add_argument("case_dir", nargs="?", default=CASE_DIR, help="folder of the case files (default: that of this file)")
    ap.add_argument("--card", help="material card replacing the one of input.yaml")
    ap.add_argument("--tag", default="", help="suffix of output/fields_ET_<tag>.npz")
    args = ap.parse_args()
    c = load_case(args.case_dir)
    if args.card:
        with open(args.card) as fh:
            c.mat, c.mat_path = yaml.safe_load(fh), os.path.abspath(args.card)
    out = solve(c)
    zs = out["z_s"]
    print(f"[INFO] Case      : {c.dir}")
    print(f"[INFO] Card      : {c.mat_path}")
    out_dir = os.path.join(c.dir, "output")
    print(f"[INFO] Mesh      : {len(out['z']) - 1} elements, P{DEG_W}/P{DEG_TH}, shear coefficient {K_SHEAR}")
    for name in ("core_top", "LRP", "top"):
        i = int(np.argmin(np.abs(zs - c.stations[name])))
        print(f"[INFO] {name:9s} : w_y = {out['w_y_s'][i] * 1e3:.6f} mm, w_x = {out['w_x_s'][i] * 1e3:.2e} mm, "
              f"u_z = {out['u_z_s'][i] * 1e3:.6f} mm")
    print(f"[INFO] Tip       : theta_y(H) = {out['theta_y_s'][-1] * 1e3:.6f} mrad")
    print(f"[INFO] Resultants: max |M_x|, |M_y| = {np.abs(out['Mx_s']).max():.2e}, "
          f"{np.abs(out['My_s']).max():.2e} N m, max |N| = {np.abs(out['N_s']).max():.2e} N, "
          f"max |S_y| = {np.abs(out['sums']['Sy']).max():.2e} N m")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"fields_ET{'_' + args.tag if args.tag else ''}.npz")
    np.savez(path, **{k: v for k, v in out.items() if k != "sums"}, **{f"sum_{k}": v for k, v in out["sums"].items()})
    print(f"[INFO] Fields    : {path}")


if __name__ == "__main__":
    main()
