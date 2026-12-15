# SPDX-License-Identifier: Apache-2.0
"""The rod of studies/dry_storage_rod_2D: what the irradiation stage and the storage
stage share. Must match mesh.geo and geometry.yaml.

The rod is the idealised 17x17 PWR rod of FUMEX-II case 27(2c): IAEA-TECDOC-1687,
"Improvement of computer codes used for fuel behaviour simulation (FUMEX-II)" (2012),
Table 14. Taken from it: pellet and clad diameters, dishes, fuel density, stack length,
plenum free volume, helium fill, coolant, fast flux, densification, and the first two
irradiation cycles. Not taken from it: the enrichment (8 % there, 4.5 % here, the one
of the helium tables of the storage stage), the grain size (50 um mean linear intercept
there, standard grains here) and the MOX variant, which is the same rod with another
fuel."""
import numpy as np

R_GAS, N_A = 8.314462618, 6.02214076e23

R_FUEL, R_CLAD_IN, R_CLAD_OUT = 4.10e-3, 4.18e-3, 4.75e-3     # m, as fabricated
HEIGHT, ROD_LENGTH = 0.010, 3.658                             # m: modelled slice, fuel stack
DISH = 0.0126                                                 # dishes, fraction of the pellet cylinder
RHO_PELLET = 10.431e3                                         # kg/m3, 95 % of theoretical
RHO_FUEL = RHO_PELLET * (1.0 - DISH)                          # kg/m3, smeared over the cylinder
HM_FRACTION = 0.8815                                          # heavy metal over oxide mass
P_FILL, T_FILL = 2.5e6, 293.15                                # Pa, K: helium fill
V_PLENUM_SPEC = 7.5e-6                                        # m3, plenum free volume

# Irradiation: cycle length in effective full power days and rod-average burnup at
# the end of the cycle (MWd/kgU). The cycle-average rating follows from the two.
CYCLES = [(469.0, 26.25), (478.0, 50.70)]
# Alternative history: the power history that maximises the clad hoop stress in dry
# storage for a 17x17 Zircaloy-4 rod with the same 2.5 MPa fill, Feria et al., Ann. Nucl.
# Energy 140 (2020) 107148, Fig. 10 (STD): 19.5, 18.5 and 9 kW/m, read off the figure,
# for 510 days each. The third cycle is taken to 548 days to reach the same discharge
# burnup as CYCLES (the figure gives 50 MWd/kgU).
CYCLES_FERIA = [(510.0, 20.74), (510.0, 40.42), (548.0, 50.70)]
HISTORIES = {"fumex": CYCLES, "feria": CYCLES_FERIA}
BURNUP = {"uo2": 50.70, "mox": 40.0}                          # MWd/kgHM at discharge
FAST_FLUX_PER_RATING = 2.183e16                               # n/m2/s (> 1 MeV) per W/gU
# Fast fluence at discharge (n/cm2, > 1 MeV). The irradiation stage holds the flux at
# FAST_FLUX_PER_RATING times the mean rating, so the fluence is proportional to burnup.
FAST_FLUENCE = {fuel: FAST_FLUX_PER_RATING * bu * 1.0e3 * 86400.0 * 1.0e-4 for fuel, bu in BURNUP.items()}
T_COOLANT_IN, T_COOLANT_OUT, P_COOLANT = 564.15, 600.15, 15.5e6   # K, K, Pa
DENSIFICATION = 0.0023                                        # dV/V, complete by 3 MWd/kgU

V_FUEL = np.pi * R_FUEL**2 * ROD_LENGTH                       # m3, fuel stack (cylinder)
V_GAP_FAB = np.pi * (R_CLAD_IN**2 - R_FUEL**2) * ROD_LENGTH   # m3
V_PLENUM_FAB = V_PLENUM_SPEC + DISH * V_FUEL                  # m3: plenum and dishes
V_FREE_FAB = V_PLENUM_FAB + V_GAP_FAB                         # m3, free volume as fabricated, cold
M_FUEL = RHO_FUEL * V_FUEL * 1.0e3                            # g of oxide
HM_PER_M = RHO_FUEL * np.pi * R_FUEL**2 * HM_FRACTION         # kg of heavy metal per metre
N_FILL = P_FILL * V_FREE_FAB / (R_GAS * T_FILL)               # mol of helium
