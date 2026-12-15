#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Inputs for studies/dry_storage_rod_2D: a spent fuel rod over 100 years of dry storage.

    python3 make_inputs.py <uo2|mox> <release fraction> [ref|low] [best|upper|none]
                           [none|asreceived|irradiated] [end time in years]
                           [placeholder|computed|computed_feria] [years in the pool]

Writes input.yaml, boundary_conditions.yaml, fuel.yaml, clad.yaml, geometry.yaml and
mesh_args.txt (the radii for gmsh). Every assumption of the case is in this file and in
rod.py.

What is imposed
- Temperature: uniform, T(t) = max(100, 400 - 3 t[years]) °C on the clad outer
  surface and on the pellet surface (no decay heat, so the rod is isothermal).
- Gas in the rod: n(t) = n0 + f * He(t) * m_fuel / N_A, with He(t) the helium
  produced by alpha decay after discharge (table below) and f the fraction of it
  that reaches the free volume.
- Start of storage, two options.
  "placeholder": the rod as fabricated (gap 80 um, free volume 17.5 cm3 cold) and n0
  set so that the clad hoop stress at the 400 °C peak is 61 MPa, the value of the
  ENIGMA dry storage example (Rossiter, Nucl. Eng. Technol. 43 (2011) 489, p. 496:
  PWR UO2 at 47 MWd/kgU). Storage starts at discharge.
  "computed": the state left by the irradiation stage (irradiation/, file
  discharge_<fuel>.yaml; "computed_feria" reads discharge_<fuel>_feria.yaml, the
  irradiation with the power history of Feria et al. 2020). n0 is the helium fill plus the fission gas released; the
  pellet radius grows by a third of the fuel swelling and the clad radii by the clad
  creep hoop strain, so the gap is the one of the irradiated rod; the plenum loses
  the volume taken by the longer fuel stack. Storage starts after some years in the
  pool (default 5), which are not simulated: the helium and the dose of those years
  are already there at the start.
- Free volume: the meshed pellet-clad gap (scaled from the modelled height to the
  rod length) plus a plenum.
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
  "asreceived" (a = 6e4, b = 1.84, d = 0) and "irradiated" (a = 300, b = 2.95, d =
  2.8e-22), with F the fluence at discharge of rod.py (UO2 9.6e21, MOX 7.5e21
  n/cm2; the top of the fitted range is 9e21). Fitted range: 350-420 °C, 55-225
  MPa (121-225 for the irradiated set), up to 16000 h (1000 h irradiated); the
  case goes beyond it in time and in temperature. Which set below 121 MPa: the
  authors switch to the as-received set there, for want of data on irradiated
  cladding, and call the result conservative for the strain. The case takes the
  irradiated set as reference and the as-received set as a bound: the EDF law
  (Bouffioux 2005, Table 2 of Herranz and Feria), one law continuous in fluence
  fitted on the same tests, gives at 60 MPa, 400 °C and 9e21 n/cm2 about twice the
  strain of the irradiated set and 1/13 of the as-received one. For hydride
  reorientation the irradiated set is also the conservative one: slower creep
  keeps the stress higher.
  The law is turned into a von Mises one for a closed-end tube (equivalent
  stress = sqrt(3)/2 hoop stress, hoop rate = sqrt(3)/2 equivalent rate) and used
  as time-hardening Norton creep (creep_time_exponent = -0.5), time counted from
  the start of storage.

What is not in the case yet: decay heat.
"""
import os
import sys

import numpy as np
import yaml

from z3st.utils.utils_load import generate_power_history

import rod
from rod import HEIGHT, M_FUEL, N_A, R_GAS, RHO_FUEL, ROD_LENGTH

YEAR = 365.25 * 86400.0

P_OUT = 0.1e6                                                 # Pa
HOOP_PEAK = 61.0e6                                            # Pa, sets n0 of the placeholder start
POOL_YEARS = 5.0                                              # computed start: time in the pool
DISPLACEMENTS_PER_ALPHA = 1750.0
ATOMS_PER_GRAM = 3.0 * N_A / 270.0                            # fresh oxide
CREEP = {"asreceived": (6.0e4, 1.84, 15000.0, 0.0), "irradiated": (300.0, 2.95, 15000.0, 2.8e-22)}  # a, b, c, d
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
}   # uo2: 4.5 wt% at 55 GWd/tHM; mox: 8 at.% Pu at 40 GWd/tHM. The UO2 rod of rod.py is
    # discharged at 50.7 MWd/kgU: its table is used unchanged, a slight overestimate.


def main():
    fuel, release = sys.argv[1], float(sys.argv[2])
    source = sys.argv[3] if len(sys.argv) > 3 else "ref"
    swelling = sys.argv[4] if len(sys.argv) > 4 else "best"
    creep = sys.argv[5] if len(sys.argv) > 5 else "none"
    t_end = float(sys.argv[6]) if len(sys.argv) > 6 else 100.0     # shorter runs for tests
    start = sys.argv[7] if len(sys.argv) > 7 else "placeholder"
    computed = start.startswith("computed")
    pool = (float(sys.argv[8]) if len(sys.argv) > 8 else POOL_YEARS) if computed else 0.0

    points_y, n_steps = (T_POINTS_Y, N_STEPS) if creep == "none" else (T_POINTS_Y_CREEP, N_STEPS_CREEP)
    keep = sum(1 for y in points_y if y <= t_end + 1e-12)
    points_y, n_steps = points_y[:keep], n_steps[:keep - 1]
    t_points = [y * YEAR for y in points_y]
    times, _, _ = generate_power_history(t_points, [0.0] * len(t_points), n_steps=n_steps, filename=None)
    years = times / YEAR
    T = temperature(years)

    m_fuel = M_FUEL                                                               # g of oxide
    r_fuel, r_clad_in, r_clad_out = rod.R_FUEL, rod.R_CLAD_IN, rod.R_CLAD_OUT
    stack, v_plenum = ROD_LENGTH, rod.V_PLENUM_FAB
    if computed:
        suffix = start[len("computed"):]
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"discharge_{fuel}{suffix}.yaml")
        with open(path) as f:
            discharge = yaml.safe_load(f)
        growth = discharge["fuel_swelling_volume"] / 3.0
        creep_down = discharge["clad_creep_hoop_strain"]
        r_fuel = rod.R_FUEL * (1.0 + growth)
        r_clad_in = rod.R_CLAD_IN * (1.0 + creep_down)
        r_clad_out = r_clad_in + (rod.R_CLAD_OUT - rod.R_CLAD_IN)                 # wall thickness kept
        stack = ROD_LENGTH * (1.0 + growth)
        v_plenum = rod.V_PLENUM_FAB - np.pi * r_clad_in**2 * (stack - ROD_LENGTH)
        if r_clad_in - r_fuel < 1.0e-6:
            raise SystemExit(f"cold gap at discharge {1e6 * (r_clad_in - r_fuel):.1f} um: pellet and clad "
                             "are in contact, which the storage stage does not model.")
    scale = stack / HEIGHT
    v_gap_cold = np.pi * (r_clad_in**2 - r_fuel**2) * stack
    v_free_cold = v_plenum + v_gap_cold
    assert v_plenum > 0.0

    if computed:
        n0 = discharge["helium_fill_mol"] + discharge["fission_gas_released_mol"]
    else:
        # n0 from the thin-wall hoop stress at the peak temperature, on the cold free volume
        thickness, r_mid = r_clad_out - r_clad_in, 0.5 * (r_clad_in + r_clad_out)
        p_peak = HOOP_PEAK * thickness / r_mid + P_OUT
        n0 = p_peak * v_free_cold / (R_GAS * T[0])
    he_t, he_table = list(HE_T), list(HE[(fuel, source)])                         # atoms/g, all of it
    if years[-1] + pool > he_t[-1]:                # beyond the table: the slope of its last interval
        slope = (he_table[-1] - he_table[-2]) / (he_t[-1] - he_t[-2])
        he_table.append(he_table[-1] + slope * (years[-1] + pool - he_t[-1]))
        he_t.append(years[-1] + pool)
    he = np.interp(years + pool, he_t, he_table)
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
    if computed:
        # The gap of the irradiated rod is a few microns: fuel swelling and thermal
        # expansion can close it, so pellet-clad contact is on.
        inp["models"]["contact"] = {"surface_a": "lateral_1", "surface_b": "inner_2",
                                    "penalty_stiffness": 5.0e13,
                                    "initial_gap": float(f"{r_clad_in - r_fuel:.6e}")}
        inp["solver_settings"] = {"max_iters": 200, "relax_T": 1.0, "relax_u": 0.3, "relax_adaptive": True,
                                  "relax_aitken": True, "relax_growth": 1.1, "relax_shrink": 0.6,
                                  "relax_min": 0.03, "relax_max": 0.9}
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
                 "scale": float(-r_clad_in**2 / (r_clad_out**2 - r_clad_in**2))},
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
              * np.exp(-d * rod.FAST_FLUENCE[fuel]))
        clad_card.update({
            "creep": "norton", "creep_A0": float(f"{A0:.6e}"), "creep_n": b,
            "creep_Q": float(f"{c * R_GAS:.6e}"), "creep_time_exponent": -0.5,
        })
    labels = {"bottom_1": 1, "bottom_2": 2, "lateral_1": 3, "outer_2": 4, "inner_2": 5, "top_2": 6,
              "top_1": 7, "axis_1": 8, "fuel": 1, "clad": 2}
    geometry = {"name": "spent_fuel_rod_segment", "geometry_type": "cyl-cyl", "inner_radius_1": 0.0,
                "outer_radius_1": float(f"{r_fuel:.7e}"), "inner_radius_2": float(f"{r_clad_in:.7e}"),
                "outer_radius_2": float(f"{r_clad_out:.7e}"), "Lz": HEIGHT, "labels": labels}
    head = (f"# Written by make_inputs.py: fuel = {fuel}, release fraction = {release:g}, "
            f"helium source = {source}, lattice swelling = {swelling}, clad creep = {creep}, "
            f"start = {start}. Do not edit by hand.\n")
    for name, data in (("input.yaml", inp), ("boundary_conditions.yaml", bcs), ("fuel.yaml", fuel_card),
                       ("clad.yaml", clad_card), ("geometry.yaml", geometry)):
        with open(name, "w") as f:
            f.write(head)
            yaml.safe_dump(data, f, sort_keys=False)
    with open("mesh_args.txt", "w") as f:                    # radii for gmsh, see Allrun
        f.write(f"-setnumber r_1_o {r_fuel:.7e} -setnumber r_2_i {r_clad_in:.7e} "
                f"-setnumber r_2_o {r_clad_out:.7e}\n")

    # Check against post-irradiation data: rod internal pressure at 25 °C of 17x17 PWR
    # rods at 50-58 MWd/kgU, 3.1-4.2 MPa (Machiels et al. 2017, in Feria et al., Ann.
    # Nucl. Energy 140 (2020) 107148, Fig. 3).
    p_cold = n0 * R_GAS * 298.15 / v_free_cold
    print(f"{fuel}: rod pressure at 25 °C at the start {p_cold / 1e6:.2f} MPa "
          f"(17x17 PWR rods at 50-58 MWd/kgU, measured: 3.1-4.2 MPa)")
    print(f"{fuel}, f = {release:g}, {source}: {len(times)} steps to {years[-1]:.0f} y; "
          f"start {start}" + (f" after {pool:g} y in the pool" if computed else "") + "; "
          f"fuel {m_fuel:.0f} g, gap {1e6 * (r_clad_in - r_fuel):.1f} um = {v_gap_cold*1e6:.2f} cm3 "
          f"+ plenum {v_plenum*1e6:.2f} cm3; "
          f"n0 = {n0:.4e} mol, decay helium in the gas at the end = {n_he[-1]:.4e} mol; "
          f"swelling {swelling}, dose at 100 y = {dose[-1]:.3f} dpa; creep {creep}")


if __name__ == "__main__":
    main()
