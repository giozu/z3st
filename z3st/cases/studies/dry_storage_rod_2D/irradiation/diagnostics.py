#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Diagnostics of the irradiation stage: one row per step in output/history.csv and, at
every step, output/discharge.yaml with the state the storage stage starts from (the
file left by the last step is the discharge state).

Permanent deformations are taken from the strains that survive cooling and unloading:
the fuel swelling (volume average, a third of it per direction) and the clad creep
hoop strain (volume average).
"""
import os
import sys

import dolfinx
import numpy as np
import yaml
from mpi4py import MPI

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import rod  # noqa: E402

_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
_HEADER = ("step,time_days,burnup_MWdkgHM,T_fuel_max_K,pressure_MPa,free_volume_cm3,gap_um,"
           "contact_pressure_MPa,fgr,gas_swelling_pct,clad_creep_hoop_pct\n")
_run_started = False


def _assemble(problem, expr):
    return problem.mesh.comm.allreduce(dolfinx.fem.assemble_scalar(dolfinx.fem.form(expr)), op=MPI.SUM)


def per_step(problem, step, t):
    card = problem.materials["fuel"]
    burnup = problem.material_mean(problem.burnup, "fuel")
    produced = problem.material_mean(problem.fg_fields["produced"], "fuel")       # at/m3, Xe + Kr
    released = problem.material_mean(problem.fg_fields["released"], "fuel")
    gas_swelling = problem.material_mean(problem.gas_swelling, "fuel")
    swelling = (gas_swelling + float(card["swelling_rate"]) * burnup
                - float(card["densification_dv"]) * (1.0 - np.exp(-burnup / float(card["densification_bu"]))))

    one = dolfinx.fem.Constant(problem.mesh, dolfinx.default_scalar_type(1.0))
    dx = problem.dx_tags[problem.label_map["clad"]]
    creep_hoop = 0.0
    if "clad" in getattr(problem, "eps_cr", {}):
        creep_hoop = _assemble(problem, problem.eps_cr["clad"][1, 1] * dx) / _assemble(problem, one * dx)
    T_max = problem.mesh.comm.allreduce(float(problem.T.x.array.max()), op=MPI.MAX)

    if problem.mesh.comm.rank != 0:
        return
    fgr = released / produced if produced > 0.0 else 0.0
    gap = float(getattr(problem, "_last_gap", float("nan")))
    p_contact = float(getattr(problem, "_last_pressure", 0.0))

    global _run_started
    with open(os.path.join(_OUT, "history.csv"), "a" if _run_started else "w") as f:
        if not _run_started:
            f.write(_HEADER)
            _run_started = True
        f.write(f"{step},{t / 86400.0:.3f},{burnup:.4f},{T_max:.2f},{problem.rod_pressure / 1e6:.4f},"
                f"{problem.rod_free_volume * 1e6:.4f},{gap * 1e6:.3f},{p_contact / 1e6:.4f},{fgr:.6f},"
                f"{100 * gas_swelling:.4f},{100 * creep_hoop:.5f}\n")

    state = {
        "burnup_MWdkgHM": float(burnup),
        "time_days": float(t / 86400.0),
        "fission_gas_produced_mol": float(produced * rod.V_FUEL / rod.N_A),
        "fission_gas_released_mol": float(released * rod.V_FUEL / rod.N_A),
        "fission_gas_release_fraction": float(fgr),
        "helium_fill_mol": float(rod.N_FILL),
        "fuel_swelling_volume": float(swelling),          # dV/V: solid + gas - densification
        "fuel_gas_swelling_volume": float(gas_swelling),
        "clad_creep_hoop_strain": float(creep_hoop),
        "pressure_at_power_Pa": float(problem.rod_pressure),
        "fuel_temperature_max_K": float(T_max),
    }
    with open(os.path.join(_OUT, "discharge.yaml"), "w") as f:
        f.write("# State at the end of the irradiation stage (rod totals; strains are volume averages).\n")
        yaml.safe_dump(state, f, sort_keys=False)
