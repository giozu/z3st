#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- Z3ST script --.. ..- .-.. .-.. ---
"""
Element order and thermal stress: a free body with a harmonic temperature
--------------------------------------------------------------------------

A free unit square in plane strain with an imposed temperature field, solved
with dolfinx alone. Rigid motion is removed at two corners. The temperature
is interpolated into Lagrange degree 1, as in Z3ST.

A harmonic temperature produces no stress in a free, simply connected body in
plane strain apart from the out-of-plane component, so the in-plane stress of
the exact solution is zero. Two fields are used: T = x, which the degree-1
space represents exactly, and T = x^2 - y^2.

For displacement degree 1 and 2, triangles and quadrilaterals, the script
reports the in-plane stress divided by E alpha DeltaT, with DeltaT the range
of the temperature: its L2 norm, its largest value at the cell centres and its
largest value at the nodes (interpolation into continuous linear functions).

Writes results/thermal_consistency.txt and one figure.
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

E, nu, alpha = 1.0, 0.3, 1.0
lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
N_VALUES = (4, 8, 16, 32, 64)
ELEMENTS = (("tri", 1, "P1"), ("tri", 2, "P2"), ("quad", 1, "Q1"), ("quad", 2, "Q2"))
FIELDS = {"T = x": lambda X: X[0], "T = x^2 - y^2": lambda X: X[0] ** 2 - X[1] ** 2}


def eps(u):
    return ufl.sym(ufl.grad(u))


def run(cell, degree, n, temperature):
    cell_type = mesh.CellType.triangle if cell == "tri" else mesh.CellType.quadrilateral
    domain = mesh.create_unit_square(MPI.COMM_WORLD, n, n, cell_type)
    T = fem.Function(fem.functionspace(domain, ("Lagrange", 1)))
    T.interpolate(temperature)
    V = fem.functionspace(domain, ("Lagrange", degree, (2,)))
    identity = ufl.Identity(2)

    def sigma(u):
        e = eps(u) - alpha * T * identity
        return lam * ufl.tr(e) * identity + 2 * mu * e

    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    a = ufl.inner(lam * ufl.tr(eps(u)) * identity + 2 * mu * eps(u), eps(v)) * ufl.dx
    L = ufl.inner((2 * lam + 2 * mu) * alpha * T * identity, eps(v)) * ufl.dx

    origin = fem.locate_dofs_geometrical(V, lambda X: np.isclose(X[0], 0) & np.isclose(X[1], 0))
    Vy, _ = V.sub(1).collapse()
    corner = fem.locate_dofs_geometrical((V.sub(1), Vy), lambda X: np.isclose(X[0], 1) & np.isclose(X[1], 0))
    bcs = [fem.dirichletbc(np.zeros(2), origin, V), fem.dirichletbc(fem.Function(Vy), corner, V.sub(1))]
    uh = LinearProblem(
        a, L, bcs=bcs, petsc_options_prefix=f"t_{cell}{degree}_{n}_", petsc_options={"ksp_type": "preonly", "pc_type": "lu"}
    ).solve()

    scale = E * alpha * (T.x.array.max() - T.x.array.min())
    out = {"L2": np.sqrt(fem.assemble_scalar(fem.form(ufl.inner(sigma(uh), sigma(uh)) * ufl.dx))) / scale}
    for key, element in (("cells", ("DG", 0, (2, 2))), ("nodes", ("Lagrange", 1, (2, 2)))):
        W = fem.functionspace(domain, element)
        s = fem.Function(W)
        s.interpolate(fem.Expression(sigma(uh), W.element.interpolation_points))
        out[key] = np.abs(s.x.array).max() / scale
    return out


data = {}
lines = [
    "Free unit square, plane strain, harmonic temperature interpolated into degree 1.",
    "The exact in-plane stress is zero. Values are |stress| / (E alpha DeltaT):",
    "L2 norm, largest component at the cell centres, largest component at the nodes.",
]
for field, temperature in FIELDS.items():
    for cell, degree, name in ELEMENTS:
        lines += ["", f"{field}, {name}", f"{'n':>4s} {'L2':>11s} {'cells':>11s} {'nodes':>11s}"]
        for n in N_VALUES:
            r = run(cell, degree, n, temperature)
            data[field, name, n] = r
            lines.append(f"{n:4d} {r['L2']:11.2e} {r['cells']:11.2e} {r['nodes']:11.2e}")
            print(f"{field:14s} {name} " + lines[-1], flush=True)

os.makedirs(RESULTS, exist_ok=True)
with open(os.path.join(RESULTS, "thermal_consistency.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")

os.makedirs(FIGURES, exist_ok=True)
COLOURS = {"P1": "#D55E00", "P2": "#0072B2", "Q1": "#E69F00", "Q2": "#009E73"}
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, field in zip(axes, FIELDS):
    for _, _, name in ELEMENTS:
        ax.loglog(
            [1 / n for n in N_VALUES],
            [max(data[field, name, n]["nodes"], 1e-16) for n in N_VALUES],
            "o-",
            color=COLOURS[name],
            label=name,
        )
    ax.set_xlabel("Cell size h (-)")
    ax.set_title(field)
    ax.grid(True, which="both", alpha=0.3)
axes[0].set_ylabel(r"Largest nodal stress / ($E \alpha \Delta T$) (-)")
axes[0].legend()
fig.tight_layout()
fig.savefig(os.path.join(FIGURES, "thermal_consistency.png"), dpi=200)
print(f"[INFO] written {os.path.join(RESULTS, 'thermal_consistency.txt')} and one figure in {FIGURES}")
