#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Diagnostics for studies/dry_storage_rod_2D.

One row per converged step in ``output/history.csv``: gas state from the rod
pressure model and the clad hoop stress (average over the wall, and in the cells
along the inner surface). ``__main__`` calls ``per_step(problem, step, t)`` after every step.
"""

import os

import dolfinx
import ufl
from mpi4py import MPI

_CSV = os.path.join(os.path.dirname(__file__), "output", "history.csv")
_HEADER = ("step,time_y,T_K,gas_moles,free_volume_cm3,pressure_MPa,"
           "hoop_wall_MPa,hoop_inner_MPa,gap_um,axial_wall_MPa,creep_hoop_pct\n")
YEAR = 365.25 * 86400.0
_run_started = False


def _assemble(problem, expr):
    return problem.mesh.comm.allreduce(dolfinx.fem.assemble_scalar(dolfinx.fem.form(expr)), op=MPI.SUM)


def per_step(problem, step, t):
    one = dolfinx.fem.Constant(problem.mesh, dolfinx.default_scalar_type(1.0))
    dx = problem.dx_tags[problem.label_map["clad"]]
    ds_in = problem.ds_tags[problem.label_map["inner_2"]]
    ds_fuel = problem.ds_tags[problem.label_map["lateral_1"]]
    hoop = problem.stress["clad"][1, 1]                       # (r, theta, z) ordering
    r_def = ufl.SpatialCoordinate(problem.mesh)[0] + problem.u[0]

    hoop_wall = _assemble(problem, hoop * dx) / _assemble(problem, one * dx)
    # Cell value of the hoop stress in the cells along the inner surface. With creep
    # the stress is meaningful as a cell value only: the creep strain is constant in
    # each cell, so a stress evaluated on the surface itself carries the variation of
    # the total strain across the cell (tens of MPa at a few per cent of creep strain).
    Q = dolfinx.fem.functionspace(problem.mesh, ("DG", 0))
    hoop_cell = dolfinx.fem.Function(Q)
    hoop_cell.interpolate(dolfinx.fem.Expression(hoop, Q.element.interpolation_points),
                          cells0=problem.cell_tags.find(problem.label_map["clad"]))
    hoop_inner = _assemble(problem, hoop_cell * ds_in) / _assemble(problem, one * ds_in)
    gap = (_assemble(problem, r_def * ds_in) / _assemble(problem, one * ds_in)
           - _assemble(problem, r_def * ds_fuel) / _assemble(problem, one * ds_fuel))

    axial_wall = _assemble(problem, problem.stress["clad"][2, 2] * dx) / _assemble(problem, one * dx)
    creep_hoop = 0.0
    if "clad" in getattr(problem, "eps_cr", {}):
        creep_hoop = _assemble(problem, problem.eps_cr["clad"][1, 1] * dx) / _assemble(problem, one * dx)

    if problem.mesh.comm.rank != 0:
        return
    global _run_started
    with open(_CSV, "a" if _run_started else "w") as f:
        if not _run_started:
            f.write(_HEADER)
            _run_started = True
        f.write(f"{step},{t / YEAR:.6f},{problem.rod_gas_temperature:.3f},{problem.rod_gas_moles:.6e},"
                f"{problem.rod_free_volume * 1e6:.5f},{problem.rod_pressure / 1e6:.5f},"
                f"{hoop_wall / 1e6:.4f},{hoop_inner / 1e6:.4f},{gap * 1e6:.3f},"
                f"{axial_wall / 1e6:.4f},{100 * creep_hoop:.5f}\n")
