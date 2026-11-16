#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Inputs for studies/dry_storage_rod_2D: a spent fuel rod over 100 years of dry storage.

    python3 make_inputs.py <uo2|mox> <release fraction> [ref|low] [best|upper|none]
                           [none|asreceived|irradiated] [end time in years]

Writes input.yaml, boundary_conditions.yaml, fuel.yaml and clad.yaml. Every assumption of
the case is in this file.

What is imposed
- Temperature: uniform, T(t) = max(100, 400 - 3 t[years]) °C on the clad outer
  surface and on the pellet surface (no decay heat, so the rod is isothermal).
- Gas in the rod: n(t) = n0 + f * He(t) * m_fuel / N_A, with He(t) the helium
  produced by alpha decay after discharge (table below) and f the fraction of it
  that reaches the free volume.
- n0 (fill gas + fission gas at discharge) is not known for a generic rod: it is
  set so that the clad hoop stress at the 400 °C peak is 61 MPa, the value of the
  ENIGMA dry storage example (Rossiter, Nucl. Eng. Technol. 43 (2011) 489, p. 496:
  PWR UO2 at 47 MWd/kgU). A placeholder, to be replaced by a computed discharge state.
- Free volume: 20 cm3 cold for the whole rod, split into the meshed pellet-clad
  gap (scaled from the modelled height to the rod length) and a plenum.
- Outside the rod: 0.1 MPa.
- Fuel lattice swelling from alpha damage (materials.fuel_swelling.
  alpha_lattice_swelling): Raynaud-Einziger best estimate, upper limit, or none.
  The dose follows the same helium table: dpa = He * 1750 displacements per alpha
  decay / atoms per gram of oxide, uniform in the pellet. The 1750 is the value
  quoted by Wiss et al., J. Nucl. Mater. 451 (2014) 198; atoms per gram are those
  of fresh oxide (3 N_A / 270), which neglects the fission products (about 2 %).
  The correlation is for UO2 and is used for MOX too.

- End caps: the gas pressure pulls the clad axially, traction
  p Ri^2 / (Ro^2 - Ri^2) on its top surface. The axial effect of the outside
  pressure (0.4 MPa) is neglected.
- Clad creep (optional): the law of Herranz and Feria, Prog. Nucl. Energy 52
  (2010) 634, Eqs. 14-17 and Table 3, fitted on tests of pressurised Zircaloy-4
  tubes (stress-relieved):
      hoop strain rate [%/h] = 1/2 a s^b exp(-c / T) exp(-d F) t^-0.5,
  s hoop stress in MPa, T in K, F fast fluence in n/cm2, t in hours. Two sets:
  "asreceived" (a = 6e4, b = 1.84, d = 0) and "irradiated" (a = 300, b = 2.95,
  d = 2.8e-22, used here at F = 9e21 n/cm2, the top of the fitted range). The
  irradiated set was fitted at 121 MPa and above; below that the authors use the
  as-received one. Fitted range: 350-420 °C, 55-225 MPa, up to 16000 h; the case
  goes beyond it in time and in temperature.
  The law is turned into a von Mises one for a closed-end tube (equivalent
  stress = sqrt(3)/2 hoop stress, hoop rate = sqrt(3)/2 equivalent rate) and used
  as time-hardening Norton creep (creep_time_exponent = -0.5), time counted from
  the start of storage.

What is not in the case yet: decay heat.
"""
import sys

import numpy as np
import yaml

from z3st.utils.utils_load import generate_power_history

YEAR = 365.25 * 86400.0
R_GAS, N_A = 8.314462618, 6.02214076e23

# --. geometry (generic 17x17-type rod; must match mesh.geo and geometry.yaml) --..
R_FUEL, R_CLAD_IN, R_CLAD_OUT = 4.096e-3, 4.18e-3, 4.75e-3   # m
HEIGHT, ROD_LENGTH = 0.010, 3.66                              # m: modelled slice, active length
RHO_FUEL = 10.4e3                                             # kg/m3
V_FREE_COLD = 20.0e-6                                         # m3
P_OUT = 0.1e6                                                 # Pa
HOOP_PEAK = 61.0e6                                            # Pa, sets n0
DISPLACEMENTS_PER_ALPHA = 1750.0
ATOMS_PER_GRAM = 3.0 * N_A / 270.0                            # fresh oxide
CREEP = {"asreceived": (6.0e4, 1.84, 15000.0, 0.0), "irradiated": (300.0, 2.95, 15000.0, 2.8e-22)}  # a, b, c, d
FAST_FLUENCE = 9.0e21                                         # n/cm2
LATTICE = {"best": (3.528e-3, 8.492), "upper": (4.642e-3, 28.077)}   # A, B of da/a0 = A(1-exp(-B dpa))

# --. history --..
T_POINTS_Y = [0, 1, 5, 10, 20, 40, 60, 80, 100]
N_STEPS = [4, 4, 2, 2, 4, 4, 4, 4]                            # intervals per segment
# With creep the strain grows as sqrt(t) at first: steps quadratic in time over the
# first year, then finer than above (time-discretisation error about 1 % on the
# creep strain of the fastest case).
T_POINTS_Y_CREEP = [(k / 20.0) ** 2 for k in range(21)] + [5, 10, 20, 40, 60, 80, 100]
N_STEPS_CREEP = [1] * 20 + [16, 10, 10, 10, 5, 4, 4]


def temperature(t_years):
    return np.maximum(100.0, 400.0 - 3.0 * t_years) + 273.15


# --. helium from alpha decay after discharge, atoms per gram of oxide --..
# ref: pin-cell depletion and decay (Monte Carlo transport); low: same fuels from a
# fuel-cycle code with neural-network cross sections, taken as the lower estimate.
HE_T = [0.0, 0.1, 0.3, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0]
HE = {
    ("uo2", "ref"): [0.000e+00, 1.368e+16, 3.652e+16, 8.694e+16, 1.260e+17, 2.070e+17, 3.317e+17,
                     5.651e+17, 7.795e+17, 9.779e+17, 1.336e+18, 1.654e+18, 1.943e+18],
    ("mox", "ref"): [0.000e+00, 5.474e+16, 1.469e+17, 3.563e+17, 5.287e+17, 9.027e+17, 1.473e+18,
                     2.512e+18, 3.439e+18, 4.279e+18, 5.764e+18, 7.068e+18, 8.249e+18],
    ("uo2", "low"): [0.000e+00, 1.107e+16, 2.903e+16, 6.832e+16, 9.848e+16, 1.569e+17, 2.479e+17,
                     4.207e+17, 5.808e+17, 7.224e+17, 1.001e+18, 1.244e+18, 1.474e+18],
    ("mox", "low"): [0.000e+00, 4.900e+16, 1.295e+17, 3.113e+17, 4.626e+17, 7.731e+17, 1.260e+18,
                     2.160e+18, 2.990e+18, 3.711e+18, 5.126e+18, 6.358e+18, 7.518e+18],
}   # uo2: 4.5 wt% at 55 GWd/tHM; mox: 8 at.% Pu at 40 GWd/tHM


def main():
    fuel, release = sys.argv[1], float(sys.argv[2])
    source = sys.argv[3] if len(sys.argv) > 3 else "ref"
    swelling = sys.argv[4] if len(sys.argv) > 4 else "best"
    creep = sys.argv[5] if len(sys.argv) > 5 else "none"
    t_end = float(sys.argv[6]) if len(sys.argv) > 6 else 100.0     # shorter runs for tests

    points_y, n_steps = (T_POINTS_Y, N_STEPS) if creep == "none" else (T_POINTS_Y_CREEP, N_STEPS_CREEP)
    keep = sum(1 for y in points_y if y <= t_end + 1e-12)
    points_y, n_steps = points_y[:keep], n_steps[:keep - 1]
    t_points = [y * YEAR for y in points_y]
    times, _, _ = generate_power_history(t_points, [0.0] * len(t_points), n_steps=n_steps, filename=None)
    years = times / YEAR
    T = temperature(years)

    m_fuel = RHO_FUEL * np.pi * R_FUEL**2 * ROD_LENGTH * 1e3                       # g of oxide
    scale = ROD_LENGTH / HEIGHT
    v_gap_cold = np.pi * (R_CLAD_IN**2 - R_FUEL**2) * ROD_LENGTH
    v_plenum = V_FREE_COLD - v_gap_cold
    assert v_plenum > 0.0

    # n0 from the thin-wall hoop stress at the peak temperature, on the cold free volume
    thickness, r_mid = R_CLAD_OUT - R_CLAD_IN, 0.5 * (R_CLAD_IN + R_CLAD_OUT)
    p_peak = HOOP_PEAK * thickness / r_mid + P_OUT
    n0 = p_peak * V_FREE_COLD / (R_GAS * T[0])
    he = np.interp(years, HE_T, HE[(fuel, source)])                               # atoms/g, all of it
    n_he = release * he * m_fuel / N_A
    dose = he * DISPLACEMENTS_PER_ALPHA / ATOMS_PER_GRAM                          # dpa
    moles = n0 + n_he

    solver = {"solver": "linear", "linear_solver": "direct_mumps", "rtol": 1.0e-8,
              "stag_tol": 1.0e-7, "convergence": "rel_norm"}
    inp = {
        "mesh_path": "mesh.msh",
        "geometry_path": "geometry.yaml",
        "boundary_conditions_path": "boundary_conditions.yaml",
        "materials": {"fuel": "fuel.yaml", "clad": "clad.yaml"},
        "regime": "axisymmetric",
        "solver_settings": {"max_iters": 60, "relax_T": 1.0, "relax_u": 1.0},
        "models": {
            "thermal": True,
            "mechanical": True,
            "rod_pressure": {
                "gas_moles": [float(f"{x:.8e}") for x in moles],
                "plenum_volume": float(f"{v_plenum:.6e}"),
                "gap_volume": {"outer_surface": "inner_2", "inner_surface": "lateral_1",
                               "clad_top_surface": "top_2", "fuel_top_surface": "top_1",
                               "axial_scale": float(scale)},
            },
        },
        "mechanical": dict(solver),
        "thermal": dict(solver, analysis="stationary"),
        "lhr": [0.0] * len(t_points),
        "time": [float(t) for t in t_points],
        "n_steps": n_steps,
        "output": {"format": "xdmf"},
    }
    T_list = [float(f"{x:.4f}") for x in T]
    bcs = {
        "thermal": {
            "fuel": [{"type": "Dirichlet", "region": "lateral_1", "temperature": T_list}],
            "clad": [{"type": "Dirichlet", "region": "outer_2", "temperature": T_list}],
        },
        "mechanical": {
            "fuel": [
                {"type": "Clamp_x", "region": "axis_1"},
                {"type": "Clamp_y", "region": "bottom_1"},
                {"type": "Neumann", "region": "lateral_1", "traction": "rod_pressure"},
                {"type": "Neumann", "region": "top_1", "traction": "rod_pressure"},
            ],
            "clad": [
                {"type": "Clamp_y", "region": "bottom_2"},
                {"type": "Neumann", "region": "inner_2", "traction": "rod_pressure"},
                {"type": "Neumann", "region": "top_2", "traction": "rod_pressure",
                 "scale": float(-R_CLAD_IN**2 / (R_CLAD_OUT**2 - R_CLAD_IN**2))},
                {"type": "Neumann", "region": "outer_2", "traction": -P_OUT},
            ],
        },
    }
    fuel_card = {
        "name": "spent oxide fuel (elastic)",
        "E": 200.0e9, "nu": 0.345,
        "k": 3.0,              # irrelevant here: no heat source, uniform temperature
        "cp": 280.0, "rho": RHO_FUEL, "alpha": 1.1e-5,
        "T_ref": 293.15, "T_initial": 673.15,
    }
    if swelling != "none":
        a_max, rate = LATTICE[swelling]
        fuel_card.update({
            "eigenstrain": "materials.fuel_swelling.alpha_lattice_swelling",
            "alpha_dose": [float(f"{x:.6e}") for x in dose],
            "lattice_swelling_max": a_max, "lattice_swelling_rate": rate,
        })
    clad_card = {
        "name": "zircaloy-4",
        "E": 99.3e9, "nu": 0.37, "k": 17.0, "alpha": 7.5e-6, "cp": 350.0, "rho": 6500.0,
        "T_ref": 293.15, "T_initial": 673.15,
    }
    if creep != "none":
        a, b, c, d = CREEP[creep]
        # %/h, MPa, h  →  1/s, Pa, s; hoop → von Mises (closed-end tube)
        A0 = ((2.0 / np.sqrt(3.0)) ** (b + 1.0) * 0.01 * 0.5 * a * 1.0e-6**b / 60.0
              * np.exp(-d * FAST_FLUENCE))
        clad_card.update({
            "creep": "norton", "creep_A0": float(f"{A0:.6e}"), "creep_n": b,
            "creep_Q": float(f"{c * R_GAS:.6e}"), "creep_time_exponent": -0.5,
        })
    head = (f"# Written by make_inputs.py: fuel = {fuel}, release fraction = {release:g}, "
            f"helium source = {source}, lattice swelling = {swelling}, clad creep = {creep}. "
            f"Do not edit by hand.\n")
    for name, data in (("input.yaml", inp), ("boundary_conditions.yaml", bcs), ("fuel.yaml", fuel_card),
                       ("clad.yaml", clad_card)):
        with open(name, "w") as f:
            f.write(head)
            yaml.safe_dump(data, f, sort_keys=False)

    print(f"{fuel}, f = {release:g}, {source}: {len(times)} steps to {years[-1]:.0f} y; "
          f"fuel {m_fuel:.0f} g, gap {v_gap_cold*1e6:.2f} cm3 + plenum {v_plenum*1e6:.2f} cm3; "
          f"n0 = {n0:.4e} mol, helium added at 100 y = {n_he[-1]:.4e} mol; "
          f"swelling {swelling}, dose at 100 y = {dose[-1]:.3f} dpa; creep {creep}")


if __name__ == "__main__":
    main()
