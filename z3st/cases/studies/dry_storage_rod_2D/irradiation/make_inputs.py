#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Irradiation stage of studies/dry_storage_rod_2D: the rod slice through its power
history up to the discharge burnup, with fission gas behaviour from SCIANTIX. It gives
the state at discharge that the storage stage starts from.

    python3 make_inputs.py <uo2|mox> [fumex|feria]

Writes input.yaml, boundary_conditions.yaml, fuel.yaml, clad.yaml and the two SCIANTIX
input files. Every assumption of the stage is in this file and in ../rod.py.

What is assumed
- The rod and its irradiation are those of FUMEX-II case 27(2c) (IAEA-TECDOC-1687,
  Table 14), see ../rod.py.
- One slice stands for the whole rod: no axial power profile, rod-average power.
- Power: one constant level per cycle, the cycle-average rating that follows from the
  cycle length and burnup of the table (26.8 kW/m for 469 days, then 24.5 kW/m), after
  a 20-day ramp. With "feria" the history is instead that of Feria et al. (2020), see
  ../rod.py: 19.5, 18.5 and 9 kW/m, to the same discharge burnup. The shape within a cycle (Fig. 4 of the report) and the outage
  between cycles are not modelled. All the power is taken as heat in the fuel (the
  report gives 97.5 %).
- Discharge at the end of cycle 2 for UO2 (50.7 MWd/kgU). MOX follows the same
  history up to 40 MWd/kgHM.
- Coolant: 15.5 MPa, the mean of inlet and outlet temperature (309 °C), heat transfer
  coefficient 3.5e4 W/m2K.
- Rod inner pressure: computed (models.rod_pressure) from the helium fill only. The
  fission gas released is not added to the gas during irradiation; it is at discharge.
- Fuel: UO2 properties for both fuels (thermal conductivity, expansion, elasticity).
  MOX differs in SCIANTIX only (iFuelMatrix = 2, plutonium content and vector).
  Solid swelling 7e-4 per MWd/kgU, densification 0.23 % (from the report), gas
  swelling from SCIANTIX. The dishes are not meshed: their volume is added to the
  plenum and the fuel density is smeared over the cylinder.
- Clad: thermal and irradiation creep (Norton) as in regression/fg_test_2D, fast flux
  from the report at the mean rating. No irradiation growth, no corrosion.
- UO2: 4.5 % U235 and 10 um grains (the report has 8 % and large grains, meant for an
  advanced fuel). MOX: 8 % Pu over heavy metal in depleted uranium, the plutonium
  vector of the inventory behind the helium tables of the storage stage.
"""
import os
import sys

import yaml

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import rod  # noqa: E402

DAY = 86400.0
T_COOLANT, P_COOLANT = 0.5 * (rod.T_COOLANT_IN + rod.T_COOLANT_OUT), rod.P_COOLANT
U_VECTOR = {"uo2": "0.0 4.5 0.0 0.0 95.5", "mox": "0.0 0.25 0.0 0.0 99.75"}
PU_VECTOR, PU_FRACTION = "2.348 57.015 26.951 6.069 7.616", 0.08

SETTINGS = """1    #    iGrainGrowth (0= no grain growth, 1= Ainscough et al. (1973), 2= Van Uffelen et al. (2013))
1    #    iFissionProductDiffusivity (0= constant value, 1= Turnbull et al. (1988))
2    #    iDiffusionSolver (1= SDA with quasi-stationary hypothesis, 2= SDA without quasi-stationary hypothesis)
1    #    iIntraGranularBubbleBehavior (1= Pizzocri et al. (2018))
1    #    iResolutionRate (0= constant value, 1= Turnbull (1971), 2= Losonen (2000), 3= thermal resolution, Cognini et al. (2021))
1    #    iTrappingRate (0= constant value, 1= Ham (1958))
1    #    iNucleationRate (0= constant value, 1= Olander, Wongsawaeng (2006))
1    #    iOutput (1= default output files)
2    #    iGrainBoundaryVacancyDiffusivity (0= constant value, 1= Reynolds and Burton (1979), 2= White (2004))
1    #    iGrainBoundaryBehaviour (0= no grain boundary bubbles, 1= Pastore et al (2013))
0    #    iGrainBoundaryMicroCracking (0= no model considered, 1= Barani et al. (2017), 2= Cappellari et al. (2025))
{matrix}    #    iFuelMatrix (0= UO2, 1= UO2 + HBS, 2= MOX)
0    #    iGrainBoundaryVenting (0= no model considered, 1= Pizzocri et al., D6.4 (2020), H2020 Project INSPYRE, 2 = Claisse and Van Uffelen (2015), 3= Pagani et al.(2025))
0    #    iRadioactiveFissionGas (0= not considered)
0    #    iHelium (0= not considered)
0    #    iHeDiffusivity (0= null value, 1= limited lattice damage, Luzzi et al. (2018), 2= significant lattice damage, Luzzi et al. (2018))
0    #    iGrainBoundarySweeping (0= no model considered, 1= TRANSURANUS swept volume model)
0    #    iHighBurnupStructureFormation (0= no model considered, 1= fraction of HBS-restructured volume from Barani et al. (2020))
0    #    iHighBurnupStructurePorosity (0= no evolution of HBS porosity, 1= HBS porosity evolution based on Spino et al. (2006) data)
0    #    iHeliumProductionRate (0= zero production rate, 1= helium from ternary fissions, 2= linear with burnup (FR))
0    #    iStoichiometryDeviation (0= not considered, 1= Cox et al. 1986, 2= Bittel et al. 1969, 3= Abrefah et al. 1994, 4= Imamura et al. 1997, 5= Langmuir-based approach)
0    #    iBubbleDiffusivity (0= not considered, 1= volume diffusivity)
0    #    iChromiumSolubility
0    #    iDensification (0 = not considered, 1 = Fit from Van Uffelen, P. (2002), PhD thesis.)
0    #    iReleaseMode (0 = coalescence by White (2004), saturation threshold of fractional coverage Pastore et al (2013), 1= coalescence by Pastore et al (2013), Cappellari et al. (2025))
"""

INITIAL = """5.0e-06                        # Grain_radius[0] (initial grain radius (m))
0.0 0.0 0.0 0.0 0.0 0.0        # Initial_composition_Xe (initial Xe (at/m3): produced, intragranular, in solution, in bubbles, grain boundary, released)
0.0 0.0 0.0 0.0 0.0 0.0        # Initial_composition_Kr (initial Kr (at/m3): produced, intragranular, in solution, in bubbles, grain boundary, released)
0.0 0.0 0.0 0.0 0.0 0.0        # Initial_composition_He (initial He (at/m3): produced, intragranular, in solution, in bubbles, grain boundary, released)
0.0 0.0                        # Initial_intragranular_bubbles (initial intragranular bubble concentration (bub/m3), radius (m))
0.0                            # Burn_up[0] (initial fuel burn-up (MWd/kgUO2))
0.0                            # Effective_burn_up[0] (initial fuel effective burn-up (MWd/kgUO2))
0.0                            # Irradiation_time[0] (initial irradiation time (h))
{rho:.1f}                        # Fuel_density[0] (initial fuel density (kg/m3))
{u}           # Initial_composition_U (initial U234 U235 U236 U237 U238 content (% of heavy atoms))
0.0 0.0 0.0 0.0 0.0 0.0 0.0    # Initial_composition_Xe133 (initial Xe133 (at/m3): produced, intragranular, in solution, in bubbles, decayed, grain boundary, released)
0.0 0.0 0.0 0.0 0.0 0.0 0.0    # Initial_composition_Kr85m (initial Kr85m (at/m3): produced, intragranular, in solution, in bubbles, decayed, grain boundary, released)
0.0                            # Initial_stoichiometry_deviation[0] (initial fuel stoichiometry deviation (/))
0                              # Chromium_content (chromium content (ppm))
"""
INITIAL_MOX = """{pu}         # Initial_composition_Pu (initial Pu238 Pu239 Pu240 Pu241 Pu242 content (% of heavy atoms))
{q}                            # q (Pu fraction of heavy metal (/))
"""


def history(target, cycles):
    """Time points (days), linear heat rates (W/m) and steps per interval up to the
    target burnup (MWd/kgHM), and the mean rating (W/gHM)."""
    per_day = 1.0 / (rod.HM_PER_M * 1.0e6)               # MWd/kgHM per day at 1 W/m
    days, lhrs, n_steps = [0.0], [0.0], []
    burnup, previous, level = 0.0, 0.0, 0.0
    for i, (efpd, end_of_cycle) in enumerate(cycles):
        new = (end_of_cycle - previous) * 1.0e6 / efpd * rod.HM_PER_M           # W/m
        ramp = 20.0 if i == 0 else 1.0
        days.append(days[-1] + ramp)
        lhrs.append(new)
        n_steps.append(10 if i == 0 else 2)
        burnup += ramp * 0.5 * (level + new) * per_day
        level, previous = new, end_of_cycle
        stop = min(end_of_cycle, target)
        hold = (stop - burnup) / (level * per_day)
        if i == 0:                                       # finer at first: gap closure, densification
            days.append(days[-1] + 180.0)
            lhrs.append(level)
            n_steps.append(10)
            hold -= 180.0
        days.append(days[-1] + hold)
        lhrs.append(level)
        n_steps.append(max(4, round(hold / 12.0)))       # 12-day steps: contact and creep
        burnup = stop
        if target <= end_of_cycle:
            break
    return days, lhrs, n_steps, target * 1.0e3 / days[-1]


def main():
    fuel = sys.argv[1]
    name = sys.argv[2] if len(sys.argv) > 2 else "fumex"
    days, lhrs, n_steps, rating = history(rod.BURNUP[fuel], rod.HISTORIES[name])
    times = [d * DAY for d in days]

    solver = {"solver": "linear", "linear_solver": "direct_mumps", "convergence": "rel_norm"}
    inp = {
        "mesh_path": "mesh.msh",
        "geometry_path": "geometry.yaml",
        "boundary_conditions_path": "boundary_conditions.yaml",
        "materials": {"fuel": "fuel.yaml", "clad": "clad.yaml"},
        "regime": "axisymmetric",
        "solver_settings": {"max_iters": 100, "relax_T": 0.9, "relax_u": 0.3, "relax_adaptive": True,
                            "relax_aitken": True, "relax_growth": 1.1, "relax_shrink": 0.6,
                            "relax_min": 0.03, "relax_max": 0.9},
        "models": {
            "thermal": True,
            "mechanical": True,
            "fission_gas": {"enabled": True, "initial_conditions": "input_initial_conditions.txt",
                            "energy_per_fission": 3.2e-11},
            "gap_conductance": {"type": "Gas", "value": 15.8, "relax": 0.5,
                                "contact_coupling": {"enabled": True, "meyer_hardness": 9.65e8,
                                                     "gas_thickness": 4.0e-6}},
            "contact": {"surface_a": "lateral_1", "surface_b": "inner_2", "penalty_stiffness": 5.0e13,
                        "initial_gap": float(f"{rod.R_CLAD_IN - rod.R_FUEL:.6e}")},
            "rod_pressure": {
                "gas_moles": float(f"{rod.N_FILL:.8e}"),
                "plenum_volume": float(f"{rod.V_PLENUM_FAB:.6e}"),
                "gap_volume": {"outer_surface": "inner_2", "inner_surface": "lateral_1",
                               "clad_top_surface": "top_2", "fuel_top_surface": "top_1",
                               "axial_scale": float(rod.ROD_LENGTH / rod.HEIGHT)},
            },
        },
        "mechanical": dict(solver, order=2, rtol=1.0e-4, stag_tol=1.0e-4),
        "thermal": dict(solver, rtol=1.0e-5, stag_tol=1.0e-5, analysis="stationary"),
        "lhr": [float(f"{x:.5e}") for x in lhrs],
        "time": [float(f"{t:.6e}") for t in times],
        "n_steps": n_steps,
        "time_adaptivity": {"enabled": True, "dt_min": 1.0e4, "max_cuts": 8},
        "output": {"format": "xdmf"},
    }
    adiabatic = lambda region: {"type": "Neumann", "region": region, "flux": 0.0}
    gas = lambda region: {"type": "Neumann", "region": region, "traction": "rod_pressure"}
    bcs = {
        "thermal": {
            "fuel": [adiabatic("bottom_1"), adiabatic("top_1"), adiabatic("axis_1"),
                     {"type": "Robin", "region": "lateral_1", "pair": "inner_2"}],
            "clad": [adiabatic("bottom_2"), adiabatic("top_2"),
                     {"type": "Robin", "region": "inner_2", "pair": "lateral_1"},
                     {"type": "Robin", "region": "outer_2", "h_conv": 3.5e4, "T_ext": T_COOLANT}],
        },
        "mechanical": {
            "fuel": [{"type": "Clamp_x", "region": "axis_1"}, {"type": "Clamp_y", "region": "bottom_1"},
                     gas("lateral_1"), gas("top_1")],
            "clad": [{"type": "Clamp_y", "region": "bottom_2"}, gas("inner_2"),
                     {"type": "Neumann", "region": "outer_2", "traction": -P_COOLANT}],
        },
    }
    fuel_card = {
        "name": "oxide fuel", "fissile": True,
        "radial_profile": "materials.fuel_profiles.rim_peaking",
        "radial_peak_amplitude": 2.0, "radial_peak_exponent": 8.0,
        "E": 200.0e9, "nu": 0.345, "cracking": "isotropic",
        "k": "materials.fuel_thermal.k", "cp": 280.0, "rho": float(f"{rod.RHO_FUEL:.6e}"),
        "heavy_metal_fraction": rod.HM_FRACTION, "alpha": 1.1e-5,
        "eigenstrain": "materials.sciantix_swelling.with_solid_densification",
        "swelling_rate": 7.0e-4, "densification_dv": rod.DENSIFICATION, "densification_bu": 1.0,
        "T_ref": 293.15, "T_initial": T_COOLANT,
    }
    clad_card = {
        "name": "zircaloy-4",
        "E": 99.3e9, "nu": 0.37, "k": 17.0, "alpha": 7.5e-6, "cp": 350.0, "rho": 6500.0,
        "T_ref": 293.15, "T_initial": T_COOLANT,
        "creep": "norton", "creep_A0": 2.82e-24, "creep_n": 3.0, "creep_Q": 1.2e5,
        "creep_irr_B": 2.0e-36, "fast_flux": float(f"{rod.FAST_FLUX_PER_RATING * rating:.4e}"),
    }
    head = f"# Written by make_inputs.py: fuel = {fuel}, history = {name}. Do not edit by hand.\n"
    for name, data in (("input.yaml", inp), ("boundary_conditions.yaml", bcs), ("fuel.yaml", fuel_card),
                       ("clad.yaml", clad_card)):
        with open(name, "w") as f:
            f.write(head)
            yaml.safe_dump(data, f, sort_keys=False)
    with open("input_settings.txt", "w") as f:
        f.write(SETTINGS.format(matrix=2 if fuel == "mox" else 0))
    with open("input_initial_conditions.txt", "w") as f:
        f.write(INITIAL.format(rho=rod.RHO_FUEL, u=U_VECTOR[fuel]))
        if fuel == "mox":
            f.write(INITIAL_MOX.format(pu=PU_VECTOR, q=PU_FRACTION))

    levels = [x for i, x in enumerate(lhrs[1:]) if i == 0 or x != lhrs[i]]
    print(f"{fuel} ({name}): {' then '.join(f'{x / 1e3:.1f}' for x in levels)} kW/m, "
          f"{days[-1]:.0f} days to {rod.BURNUP[fuel]:g} MWd/kgHM; "
          f"helium fill {rod.N_FILL:.4e} mol ({rod.P_FILL / 1e6:g} MPa in {rod.V_FREE_FAB * 1e6:g} cm3)")


if __name__ == "__main__":
    main()
