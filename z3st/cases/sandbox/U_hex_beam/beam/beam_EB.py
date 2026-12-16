#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# beam_EB: IAEA VP1 Euler-Bernoulli beam with E(T) and alpha(T) hooks, cubic Hermite elements
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
The beam_ET model without shear (theta_a = w_a'), discretised with the cubic
Hermite element of beam1d instead of P2 with a shear penalty. Same case files,
card, section sums and boundary conditions as beam_ET (both read them with beam_common.py);
the 1D mesh CASE_DIR/mesh.msh gives the nodes and the stations.

Unknowns per node (u_z, w_x, w_y, theta_x, theta_y), theta_a = w_a' (rad): u_z
is P2 in the element (one more dof at mid-element, so that N = 0 holds for a
free beam with eps0*(z) varying), w_a is cubic Hermite in (w_a, w_a'). The section
strain at (x, y) is

    eps = u_z' - x w_x'' - y w_y'' = B . e,   B = (1, -x, -y),  e = (u_z', w_x'', w_y'')

and with D and r* the section sums of beam_ET (E = E(T(x, y, z)), Pa),

    int (D e(u)) . e(v) dz = int r* . e(v) dz + point forces and moments

The coefficients are evaluated at N_GAUSS Gauss points per element. Hermite is
exact for a cantilever with a tip force at any mesh; C1 across the nodes.
Dolfinx has no Hermite element usable on non-uniform meshes, so the assembly is
numpy, dense (5 (nz + 1) + nz unknowns).

Run:  python beam_EB.py [CASE_DIR] [--card CARD.yaml] [--tag NAME]
Writes CASE_DIR/output/fields_EB[_NAME].npz, the keys of beam_ET's fields_ET. Signs as the 3D stress on the section of
normal +z: N = int sigma_zz dA, Q_a = int sigma_za dA (N), M_a = -int sigma_zz a dA (N m), a = x, y; from equilibrium
Q_a = -dM_a/dz (beam_ET: Q_a = GA (w_a' - theta_a - gamma*_a)).
"""

import argparse
import os

import numpy as np
import yaml

import beam_common
from beam_common import CASE_DIR, COMP, card_functions, load_case, load_mesh, parse_bcs, section_sums, temperature, sample_heights

N_GAUSS = 3         # Gauss points per element


def hermite(xi, h):
    """Cubic Hermite shape functions of (w_i, w_i', w_j, w_j') at xi in [0, 1], element length h (m).

    Returns N, dN/dz, d2N/dz2, each (4, len(xi)).
    """
    N = np.array([1 - 3 * xi**2 + 2 * xi**3, h * (xi - 2 * xi**2 + xi**3), 3 * xi**2 - 2 * xi**3, h * (-xi**2 + xi**3)])
    d1 = np.array([(-6 * xi + 6 * xi**2) / h, 1 - 4 * xi + 3 * xi**2, (6 * xi - 6 * xi**2) / h, -2 * xi + 3 * xi**2])
    d2 = np.array([(-6 + 12 * xi) / h**2, (-4 + 6 * xi) / h, (6 - 12 * xi) / h**2, (-2 + 6 * xi) / h])
    return N, d1, d2


def quadratic(xi, h):
    """P2 shape functions of u_z at the nodes i, j and the mid-point m, and their d/dz, each (3, len(xi))."""
    N = np.array([(2 * xi - 1) * (xi - 1), xi * (2 * xi - 1), 4 * xi * (1 - xi)])
    d1 = np.array([(4 * xi - 3) / h, (4 * xi - 1) / h, (4 - 8 * xi) / h])
    return N, d1


def element_rows(xi, h):
    """Rows of e = (u_z', w_x'', w_y'') and of w_x, w_y against the 11 element dofs, shape (3, n, 11) and (2, n, 11).

    Element dofs: u_z (i, j, mid), then (w_x, w_x') at i and j, then (w_y, w_y') at i and j.
    """
    N, _, d2 = hermite(xi, h)
    n = len(xi)
    E = np.zeros((3, n, 11))
    W = np.zeros((2, n, 11))
    E[0, :, 0:3] = quadratic(xi, h)[1].T
    for a, off in ((1, 3), (2, 7)):
        E[a, :, off:off + 4] = d2.T
        W[a - 1, :, off:off + 4] = N.T
    return E, W


def dof_map(i, n_nodes):
    """Global dofs of the 11 element dofs of the element (i, i + 1): 5 per node (u_z, w_x, w_y, theta_x, theta_y),
    then the mid-element u_z of each element at 5 n_nodes + i."""
    g = lambda comp, node: 5 * node + COMP[comp]   # noqa: E731
    return [g("u_z", i), g("u_z", i + 1), 5 * n_nodes + i,
            g("w_x", i), g("theta_x", i), g("w_x", i + 1), g("theta_x", i + 1),
            g("w_y", i), g("theta_y", i), g("w_y", i + 1), g("theta_y", i + 1)]


def solve(c):
    """Solve the case c (load_case, c.mat the card); returns the fields at the heights z_s, as beam_ET."""
    sec = c.section
    E_fun, eps_fun = card_functions(c.mat)
    T = temperature(c)
    fix, loads = parse_bcs(c)

    msh, _, _ = load_mesh(c, os.path.join(c.dir, "mesh.msh"))
    z = np.sort(msh.geometry.x[:, 0])
    n_el, n_dof = len(z) - 1, 5 * len(z) + len(z) - 1
    node = lambda r: int(np.argmin(np.abs(z - c.stations[r])))   # noqa: E731
    xg, wg = np.polynomial.legendre.leggauss(N_GAUSS)
    xg, wg = 0.5 * (xg + 1.0), 0.5 * wg

    K = np.zeros((n_dof, n_dof))
    F = np.zeros(n_dof)
    for i in range(n_el):
        h = z[i + 1] - z[i]
        zq = z[i] + xg * h
        s = section_sums(sec, T, E_fun, eps_fun, zq)
        E, _ = element_rows(xg, h)
        dofs = dof_map(i, len(z))
        Ke, Fe = np.zeros((11, 11)), np.zeros(11)
        for p in range(N_GAUSS):
            D = np.array([[s["EA"][p], -s["Sx"][p], -s["Sy"][p]],
                          [-s["Sx"][p], s["Kxx"][p], s["Kxy"][p]],
                          [-s["Sy"][p], s["Kxy"][p], s["Kyy"][p]]])
            r = np.array([s["N"][p], s["Mx"][p], s["My"][p]])
            Bp = E[:, p, :]
            Ke += wg[p] * h * Bp.T @ D @ Bp
            Fe += wg[p] * h * Bp.T @ r
        K[np.ix_(dofs, dofs)] += Ke
        F[dofs] += Fe
    for r, comp, val in loads:
        F[5 * node(r) + COMP[comp]] += val

    fixed = {5 * node(r) + COMP[comp]: val for comp, d in fix.items() for r, val in d.items()}
    free = np.array([d for d in range(n_dof) if d not in fixed])
    u = np.zeros(n_dof)
    for d, val in fixed.items():
        u[d] = val
    rhs = F[free] - K[np.ix_(free, list(fixed))] @ u[list(fixed)]
    u[free] = np.linalg.solve(K[np.ix_(free, free)], rhs)

    # post-processing at the heights z_s (stations and the mesh nodes included)
    zs= sample_heights(z, c.H, 801)
    el = np.clip(np.searchsorted(z, zs, side="right") - 1, 0, n_el - 1)
    out = {"z": z, "z_s": zs}
    cols = {k: np.zeros(len(zs)) for k in ("u_z", "w_x", "w_y", "theta_x", "theta_y", "ez", "kx", "ky")}
    for i in np.unique(el):
        m = el == i
        h = z[i + 1] - z[i]
        xi = (zs[m] - z[i]) / h
        E, W = element_rows(xi, h)
        _, d1, _ = hermite(xi, h)
        ue = u[dof_map(i, len(z))]
        cols["u_z"][m] = quadratic(xi, h)[0].T @ ue[0:3]
        cols["w_x"][m], cols["w_y"][m] = W[0] @ ue, W[1] @ ue
        cols["theta_x"][m], cols["theta_y"][m] = d1.T @ ue[3:7], d1.T @ ue[7:11]
        cols["ez"][m], cols["kx"][m], cols["ky"][m] = E[0] @ ue, E[1] @ ue, E[2] @ ue
    for name in COMP:
        out[f"{name}_s"] = cols[name]
    s = section_sums(sec, T, E_fun, eps_fun, zs)
    ez, kx, ky = cols["ez"], cols["kx"], cols["ky"]
    out["N_s"] = s["EA"] * ez - s["Sx"] * kx - s["Sy"] * ky - s["N"]
    out["Mx_s"] = -s["Sx"] * ez + s["Kxx"] * kx + s["Kxy"] * ky - s["Mx"]
    out["My_s"] = -s["Sy"] * ez + s["Kxy"] * kx + s["Kyy"] * ky - s["My"]
    out["Qx_s"], out["Qy_s"] = -np.gradient(out["Mx_s"], zs), -np.gradient(out["My_s"], zs)   # Q_a = int sigma_za dA (3D)
    Tz = sec.field(T, zs)
    x, y = sec.xy[:, 0][:, None], sec.xy[:, 1][:, None]
    out["sigma_zz_s"] = E_fun(Tz) * (ez[None, :] - x * kx[None, :] - y * ky[None, :] - eps_fun(Tz))   # (Pa), (n_pts, n_z)
    out["sums"] = s
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("case_dir", nargs="?", default=CASE_DIR, help="folder of the case files (default: the current folder)")
    ap.add_argument("--card", help="material card replacing the one of input.yaml")
    ap.add_argument("--tag", default="", help="suffix of output/fields_EB_<tag>.npz")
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
    print(f"[INFO] Mesh      : {len(out['z']) - 1} elements, u_z P2, w Hermite (Euler-Bernoulli, no shear)")
    for name in c.stations:
        i = int(np.argmin(np.abs(zs - c.stations[name])))
        print(f"[INFO] {name:9s} : w_y = {out['w_y_s'][i] * 1e3:.6f} mm, w_x = {out['w_x_s'][i] * 1e3:.2e} mm, "
              f"u_z = {out['u_z_s'][i] * 1e3:.6f} mm")
    print(f"[INFO] Tip       : theta_y(H) = {out['theta_y_s'][-1] * 1e3:.6f} mrad")
    print(f"[INFO] Resultants: max |M_x|, |M_y| = {np.abs(out['Mx_s']).max():.2e}, "
          f"{np.abs(out['My_s']).max():.2e} N m, max |N| = {np.abs(out['N_s']).max():.2e} N, "
          f"max |S_y| = {np.abs(out['sums']['Sy']).max():.2e} N m")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"fields_EB{'_' + args.tag if args.tag else ''}.npz")
    np.savez(path, **{k: v for k, v in out.items() if k != "sums"}, **{f"sum_{k}": v for k, v in out["sums"].items()})
    print(f"[INFO] Fields    : {path}")


if __name__ == "__main__":
    main()
