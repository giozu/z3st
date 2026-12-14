#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST script --.. ..- .-.. .-.. ---
"""
Element order and stress read-out: linear elasticity with a known solution
---------------------------------------------------------------------------

Plane-strain elasticity on the unit square, solved with dolfinx alone. The
displacement is imposed on the whole boundary and the body force is the one
that makes

    u = (sin(pi x) sin(pi y), sin(2 pi x) cos(pi y))

the exact solution. For Lagrange degree 1 and 2, on triangles (P1, P2) and
quadrilaterals (Q1, Q2), and on a sequence of meshes, the script measures:

- the relative L2 error of the displacement and of the stress;
- the error of the stress reported in three ways: at the cell centres (DG0
  interpolation), at the nodes by interpolation into continuous linear
  functions (the value of one of the cells that share the node), and at the
  nodes by L2 projection onto the same space.

The reported errors are root-mean-square values over the cells or nodes of
the Frobenius norm of the stress error, divided by the largest norm of the
exact stress.

Writes results/stress_convergence.txt and two figures.
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ufl
from dolfinx import fem, mesh
from dolfinx.fem.petsc import LinearProblem
from mpi4py import MPI

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
FIGURES = os.path.normpath(os.path.join(HERE, *[".."] * 4, "docs", "source", "images", "studies", "element_order"))

E, nu = 1.0, 0.3
lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
N_VALUES = (4, 8, 16, 32, 64)
ELEMENTS = (("tri", 1, "P1"), ("tri", 2, "P2"), ("quad", 1, "Q1"), ("quad", 2, "Q2"))
LU = {"ksp_type": "preonly", "pc_type": "lu"}


def eps(u):
    return ufl.sym(ufl.grad(u))


def sigma(u):
    return lam * ufl.tr(eps(u)) * ufl.Identity(2) + 2 * mu * eps(u)


def run(cell, degree, n):
    cell_type = mesh.CellType.triangle if cell == "tri" else mesh.CellType.quadrilateral
    domain = mesh.create_unit_square(MPI.COMM_WORLD, n, n, cell_type)
    V = fem.functionspace(domain, ("Lagrange", degree, (2,)))
    x = ufl.SpatialCoordinate(domain)
    u_exact = ufl.as_vector(
        [ufl.sin(ufl.pi * x[0]) * ufl.sin(ufl.pi * x[1]), ufl.sin(2 * ufl.pi * x[0]) * ufl.cos(ufl.pi * x[1])]
    )
    dx = ufl.dx(metadata={"quadrature_degree": 8})

    u_boundary = fem.Function(V)
    u_boundary.interpolate(
        lambda X: np.vstack(
            [np.sin(np.pi * X[0]) * np.sin(np.pi * X[1]), np.sin(2 * np.pi * X[0]) * np.cos(np.pi * X[1])]
        )
    )
    domain.topology.create_connectivity(1, 2)
    boundary_dofs = fem.locate_dofs_topological(V, 1, mesh.exterior_facet_indices(domain.topology))

    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    tag = f"{cell}{degree}_{n}_"
    uh = LinearProblem(
        ufl.inner(sigma(u), eps(v)) * ufl.dx,
        ufl.inner(-ufl.div(sigma(u_exact)), v) * dx,
        bcs=[fem.dirichletbc(u_boundary, boundary_dofs)],
        petsc_options_prefix="u_" + tag,
        petsc_options=LU,
    ).solve()

    def l2(e):
        return np.sqrt(fem.assemble_scalar(fem.form(ufl.inner(e, e) * dx)))

    def point_error(space, s_h):
        """RMS over the dofs of the stress error, over the largest exact stress."""
        s_exact = fem.Function(space)
        s_exact.interpolate(fem.Expression(sigma(u_exact), space.element.interpolation_points))
        exact = s_exact.x.array.reshape(-1, 4)
        err = np.linalg.norm(s_h.x.array.reshape(-1, 4) - exact, axis=1)
        return np.sqrt(np.mean(err**2)) / np.linalg.norm(exact, axis=1).max()

    out = {
        "dofs": 2 * V.dofmap.index_map.size_global,
        "u": l2(uh - u_exact) / l2(u_exact),
        "stress": l2(sigma(uh) - sigma(u_exact)) / l2(sigma(u_exact)),
    }

    cells = fem.functionspace(domain, ("DG", 0, (2, 2)))
    s_cells = fem.Function(cells)
    s_cells.interpolate(fem.Expression(sigma(uh), cells.element.interpolation_points))
    out["cells"] = point_error(cells, s_cells)

    nodes = fem.functionspace(domain, ("Lagrange", 1, (2, 2)))
    s_interp = fem.Function(nodes)
    s_interp.interpolate(fem.Expression(sigma(uh), nodes.element.interpolation_points))
    out["interpolated"] = point_error(nodes, s_interp)

    p, q = ufl.TrialFunction(nodes), ufl.TestFunction(nodes)
    s_proj = LinearProblem(
        ufl.inner(p, q) * ufl.dx,
        ufl.inner(sigma(uh), q) * ufl.dx,
        petsc_options_prefix="s_" + tag,
        petsc_options=LU,
    ).solve()
    out["projected"] = point_error(nodes, s_proj)
    return out


KEYS = ("u", "stress", "cells", "interpolated", "projected")
data = {}
lines = [
    "Relative errors, manufactured plane-strain elasticity on the unit square.",
    "u, stress: L2 norms. cells, interpolated, projected: stress read at the cell centres,",
    "interpolated at the nodes, L2-projected to the nodes (RMS over the points).",
    "A line 'order' is log2 of the ratio with the mesh above.",
]
for cell, degree, name in ELEMENTS:
    lines += ["", f"{name}", f"{'n':>4s} {'dofs':>7s} " + " ".join(f"{k:>13s}" for k in KEYS)]
    previous = None
    for n in N_VALUES:
        r = run(cell, degree, n)
        data[name, n] = r
        lines.append(f"{n:4d} {r['dofs']:7d} " + " ".join(f"{r[k]:13.3e}" for k in KEYS))
        print(f"{name} " + lines[-1], flush=True)
        if previous:
            lines.append(f"{'order':>12s} " + " ".join(f"{np.log2(previous[k] / r[k]):13.2f}" for k in KEYS))
        previous = r

os.makedirs(RESULTS, exist_ok=True)
with open(os.path.join(RESULTS, "stress_convergence.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")

os.makedirs(FIGURES, exist_ok=True)
COLOURS = {"P1": "#D55E00", "P2": "#0072B2", "Q1": "#E69F00", "Q2": "#009E73"}

fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
for ax, key, title in zip(axes, ("u", "stress"), ("Displacement", "Stress")):
    for _, _, name in ELEMENTS:
        ax.loglog(
            [data[name, n]["dofs"] for n in N_VALUES],
            [data[name, n][key] for n in N_VALUES],
            "o-",
            color=COLOURS[name],
            label=name,
        )
    ax.set_xlabel("Degrees of freedom (-)")
    ax.set_ylabel("Relative L2 error (-)")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(FIGURES, "error_vs_dofs.png"), dpi=200)

fig, axes = plt.subplots(1, 4, figsize=(14, 3.8), sharey=True)
STYLES = (("cells", "s-", "#009E73", "cell centres"), ("interpolated", "o-", "#D55E00", "nodes, interpolated"),
          ("projected", "^-", "#0072B2", "nodes, projected"))
for ax, (_, _, name) in zip(axes, ELEMENTS):
    for key, style, colour, label in STYLES:
        ax.loglog([1 / n for n in N_VALUES], [data[name, n][key] for n in N_VALUES], style, color=colour, label=label)
    ax.set_xlabel("Cell size h (-)")
    ax.set_title(name)
    ax.grid(True, which="both", alpha=0.3)
axes[0].set_ylabel("Stress error at the points (-)")
axes[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIGURES, "stress_readout.png"), dpi=200)
print(f"[INFO] written {os.path.join(RESULTS, 'stress_convergence.txt')} and two figures in {FIGURES}")
