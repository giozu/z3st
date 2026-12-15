# dry_storage_rod_2D

A spent fuel rod over 100 years of dry storage: clad hoop stress from a computed
rod internal pressure, with an imposed temperature history and the helium from
alpha decay added to the gas.

Fuel lattice swelling from alpha damage; clad elastic or with out-of-pile creep.

## Run

```bash
./Allrun                # reference helium source, best-estimate lattice swelling
./Allrun low            # lower estimate of the helium source
./Allrun ref upper      # upper-limit lattice swelling
./Allrun ref none       # no lattice swelling
./Allrun ref best irradiated   # clad creep, parameter set for irradiated cladding
./Allrun ref best asreceived   # clad creep, parameter set for as-received cladding

irradiation/Allrun                      # irradiation stage, both fuels (needs SCIANTIX_LIB)
./Allrun ref best irradiated computed   # storage from the computed state at discharge
irradiation/Allrun feria                # irradiation with the power history of Feria et al. 2020
./Allrun ref best irradiated computed_feria
```

Six runs each (UO2 and MOX; 0, 20 and 100 % of the
decay helium released to the free volume), a few seconds per run without creep
and minutes with it. Histories go to
`results/<fuel>_f<fraction>_<source>_<swelling>_<creep>.csv`, the figure to
`results/hoop_stress_<source>_<swelling>_<creep>.png`.

`make_inputs.py` writes the input files for one case and, with `rod.py` (the rod
shared by the two stages), holds every assumption.

## Rod

The idealised 17x17 PWR rod of FUMEX-II case 27(2c): IAEA-TECDOC-1687,
"Improvement of computer codes used for fuel behaviour simulation (FUMEX-II)"
(2012), Table 14.

| | |
|---|---|
| pellet diameter, dishes | 8.2 mm, 1.26 % of the pellet volume |
| fuel density | 95 % of theoretical (10.431 g/cm3) |
| clad outer / inner diameter | 9.50 / 8.36 mm, Zircaloy-4 |
| fuel stack length | 3658 mm |
| plenum free volume | 7.5 cm3 |
| fill gas | helium, 25 bar at 20 °C |
| coolant | 15.5 MPa, 291 to 327 °C |
| irradiation | cycle 1: 469 days to 26.25 MWd/kgU; cycle 2: 478 days to 50.70 MWd/kgU |

The free volume as fabricated is 17.5 cm3 cold: plenum 7.5, gap 7.6, dishes 2.4.

Where the case departs from the report:
- Enrichment 4.5 % and 10 um grains. The report has 8 % and 50 um (mean linear
  intercept), meant for an advanced fuel taken to 100 MWd/kgU.
- Discharge at the end of cycle 2 (the report has five cycles).
- The helium table of the UO2 rod is for 55 MWd/kgHM and is used unchanged at
  50.7: a slight overestimate.
- MOX is the same rod with another fuel, discharged at 40 MWd/kgHM. The report
  has UO2 only.

## Model

- Axisymmetric slice of pellet and clad, 1 cm high, scaled to the fuel stack
  length for the gas volume. The dishes are not meshed: their volume is part
  of the plenum.
- Temperature: uniform, 400 °C at the start, −3 °C per year, floor at 100 °C.
- Gas pressure: `models.rod_pressure`, ideal gas on plenum + pellet-clad gap, the
  gap volume taken on the deformed mesh. Free volume 17.5 cm3 cold.
- Gas amount: an initial amount plus the released fraction of the decay helium.
  The initial amount is set to give 61 MPa of hoop stress (thin-wall formula) at
  the 400 °C peak, the value of the ENIGMA dry storage example (Rossiter, Nucl.
  Eng. Technol. 43 (2011) 489; PWR UO2 at 47 MWd/kgU). It is a placeholder.
- Outside pressure 0.1 MPa.
- Fuel lattice swelling: `materials.fuel_swelling.alpha_lattice_swelling`, the
  Raynaud-Einziger correlations (best estimate or upper limit) as a function of
  the alpha dose, which follows the same helium table. Radial swelling narrows
  the gap, axial swelling shortens the plenum.

- End caps: the gas pressure also pulls the clad axially (traction on its top
  surface, a multiple of the computed pressure).
- Clad creep (optional): the law of Herranz and Feria (Prog. Nucl. Energy 52
  (2010) 634), hoop strain proportional to stress^b exp(-c/T) sqrt(t), as
  time-hardening Norton creep (`creep_time_exponent: -0.5`). Two parameter
  sets, for as-received and for irradiated cladding; the unit conversion is in
  `make_inputs.py`. Fast fluence at discharge from `rod.py`, proportional to burnup:
  9.6e21 n/cm2 for UO2, 7.5e21 for MOX.
- Which creep set (decided 08/12/2026): the irradiated set is the reference and the
  as-received set a bound. The irradiated set was fitted at 121 MPa and above, and
  below that its authors switch to the as-received set for want of data, a choice
  they call conservative for the strain. The EDF law (Bouffioux 2005, Table 2 of
  Herranz and Feria), one law continuous in fluence fitted on the same tests, gives
  at 60 MPa, 400 °C and 9e21 n/cm2 about twice the strain of the irradiated set and
  1/13 of the as-received one. For hydride reorientation the irradiated set is also
  the conservative one: slower creep keeps the stress higher.

## Result without creep (reference helium source)

This section and the next one are for the placeholder start.

Clad hoop stress, average over the wall (MPa): maximum over 100 years, with the
year it is reached, for the three swelling options. All cases start at 58.6 MPa.

| | no swelling | best estimate | upper limit |
|---|---|---|---|
| UO2, 0 % of decay He released | 58.6 (0 y) | 59.8 (4 y) | 65.3 (8 y) |
| UO2, 20 % | 58.6 (0 y) | 60.1 (5 y) | 65.8 (8 y) |
| UO2, 100 % | 59.0 (2 y) | 62.3 (15 y) | 68.0 (10 y) |
| MOX, 0 % | 58.6 (0 y) | 63.8 (5 y) | 68.6 (2 y) |
| MOX, 20 % | 58.8 (1 y) | 65.5 (8 y) | 69.6 (3 y) |
| MOX, 100 % | 74.8 (50 y) | 84.6 (50 y) | 88.3 (45 y) |

At 100 years the free volume is 17.5 cm3 without swelling, 15.5 cm3 with the
best estimate (11 % less) and 14.9 cm3 with the upper limit (15 % less). The gap
stays open (66 um at 100 years with the best estimate).

Without swelling, cooling wins over helium in every case but MOX with full
release. Swelling raises the maximum stress: with the best estimate by 1 to 3 MPa
for UO2 and 5 to 10 MPa for MOX, with the upper limit by 7 to 9 MPa for UO2 and 10
to 14 MPa for MOX. No case reaches 90 MPa; the highest is 88.3 MPa.

## Result with creep (reference helium source, best-estimate swelling)

Irradiated set (reference):

| | max hoop stress (MPa) | hoop creep strain at 1 y / 100 y (%) |
|---|---|---|
| UO2, 0 % | 58.6 (0 y) | 0.08 / 0.20 |
| UO2, 20 % | 58.6 (0 y) | 0.08 / 0.21 |
| UO2, 100 % | 59.0 (2 y) | 0.08 / 0.22 |
| MOX, 0 % | 60.0 (1 y) | 0.14 / 0.38 |
| MOX, 20 % | 60.6 (2 y) | 0.14 / 0.40 |
| MOX, 100 % | 74.0 (48 y) | 0.15 / 0.49 |

The clad creeps outwards, the free volume grows and the pressure falls: the
maximum stress is 1 to 11 MPa lower than with the elastic clad. The strain levels
off after about 20 years, as the rod cools. MOX creeps faster than UO2 because of
its lower fluence. For comparison, the ENIGMA example cited above reports 0.32 % for
a UO2 rod.

As-received set (bound), about 25 times faster at these stresses:

| | max hoop stress (MPa) | hoop stress at 100 y (MPa) | hoop creep strain at 1 y / 100 y (%) |
|---|---|---|---|
| UO2, 0 % | 58.6 (0 y) | 17.9 | 1.57 / 3.11 |
| UO2, 20 % | 58.6 (0 y) | 18.8 | 1.57 / 3.13 |
| UO2, 100 % | 58.6 (0 y) | 22.5 | 1.58 / 3.19 |
| MOX, 0 % | 58.6 (0 y) | 17.7 | 1.60 / 3.21 |
| MOX, 20 % | 58.6 (0 y) | 21.5 | 1.61 / 3.28 |
| MOX, 100 % | 58.6 (0 y) | 35.9 | 1.65 / 3.57 |

The free volume grows from 17.1 to 30-32 cm3 and the hoop stress only falls,
whatever the helium release. These strains are far beyond the fitted range of
the law (16000 h), so this set is a bound, not a prediction.

Which set applies is open: the irradiated one was fitted at hoop stresses of
121 MPa and above, and below that its authors use the as-received one. This rod
is at about 60 MPa.

## Storage from a computed state at discharge (first version)

`irradiation/` runs the same rod slice through cycles 1 and 2 of the report (one
power level per cycle, 26.8 then 24.5 kW/m, the cycle-average rating), with
fission gas behaviour from SCIANTIX, pellet-clad contact, clad creep and a rod
pressure computed from the helium fill. State at discharge
(`discharge_<fuel>.yaml`):

| | UO2, 50.7 MWd/kgU | MOX, 40 MWd/kgHM |
|---|---|---|
| peak fuel temperature (K) | 1336 | 1336 |
| fission gas release (%) | 5.7 | 7.0 |
| fission gas released (mol; helium fill 0.0180) | 0.0061 | 0.0055 |
| fuel swelling, volume (%) | 4.4 | 3.5 |
| clad creep hoop strain (%) | -0.35 | -0.60 |
| gap closes at (MWd/kgHM) | 28 | 27 |
| cold gap at discharge (um; 80 as fabricated) | 5 | 7 |
| cold free volume at discharge (cm3; 17.5 as fabricated) | 7.5 | 8.3 |
| cold rod pressure at discharge (MPa; 2.5 as fabricated) | 7.8 | 6.9 |

The storage stage then starts after 5 years in the pool, with pellet-clad contact
on. Reference helium source, best-estimate lattice swelling, hoop stress as wall
average:

| | UO2, 0 / 20 / 100 % of decay He released | MOX, 0 / 20 / 100 % |
|---|---|---|
| rod pressure at 400 °C (MPa) | 20.6 / 20.7 / 21.1 | 19.7 / 20.2 / 22.1 |
| elastic clad: hoop stress at the start (MPa) | 150 / 150 / 154 | 252 / 252 / 255 |
| elastic clad: maximum (MPa) | 257 / 257 / 261 | 277 / 279 / 285 |
| irradiated creep set: hoop stress after 1 y (MPa) | 104 / 105 / 106 | 93 / 94 / 98 |
| irradiated creep set: hoop stress at 100 y (MPa) | 50 / 52 / 61 | 40 / 48 / 77 |
| irradiated creep set: creep strain at 100 y (%) | 1.17 / 1.18 / 1.24 | 1.52 / 1.59 / 1.89 |
| as-received creep set: hoop stress after 1 y (MPa) | 48 / 48 / 48 | 47 / 48 / 50 |
| as-received creep set: hoop stress at 100 y (MPa) | 19 / 20 / 23 | 18 / 22 / 36 |
| as-received creep set: creep strain at 100 y (%) | 4.80 / 4.83 / 4.96 | 4.75 / 4.90 / 5.47 |

What these numbers say and do not say:
- The gas alone gives 150 MPa in UO2, more than twice the placeholder (59 MPa). The
  gas amount is the same (0.024 against 0.025 mol): the difference is the free
  volume, which falls from 17.5 to 7.5 cm3 during irradiation. Fuel swelling
  closes the gap (7.6 cm3 as fabricated) and the longer fuel stack takes 2.3 (MOX)
  to 2.9 cm3 (UO2) of plenum.
- That loss is overestimated: clad irradiation growth, which lengthens the plenum,
  is not modelled, and all the fuel swelling is taken as outward and axial growth
  (none goes into the dishes).
- With an elastic clad the fuel pushes on the clad: by thermal expansion at the
  start (MOX) and by lattice swelling later. The fuel is elastic and uncracked
  here, so these stresses (up to 285 MPa) are an upper bound of a pellet-clad
  interaction that creep removes: with the irradiated creep set the gap opens in
  the first days and stays open (47 to 84 um at 100 y).
- With the irradiated creep set the hoop stress falls below 90 MPa after 5.5 to 8
  years for UO2 and 1.5 to 2.5 years for MOX, and below 75 MPa after 40 to 65 years
  for UO2 and 8 to 11 years for MOX (never with full helium release). With the
  as-received set it falls below 90 MPa within two weeks and below 52 MPa within the
  first year. The creep strain passes 1 % in every case.
- The fission gas release is not compared with the results of the FUMEX-II
  exercise: enrichment and grain size differ from the specification.

## Check against measured rod pressures (10/12/2026)

`make_inputs.py` prints the rod pressure at 25 °C at the start of storage next to the
end-of-life rod internal pressures measured on 17x17 PWR rods at 50-58 MWd/kgU,
3.1-4.2 MPa (Machiels et al., Nucl. Eng. Des. 324 (2017) 250, as plotted in Feria et
al., Ann. Nucl. Energy 140 (2020) 107148, Fig. 3). Feria et al. compute the same
rod design (Zircaloy-4, 2.5 MPa fill, 50 MWd/kgU) with FRAPCON-xt: fission gas release
1.7 %, free volume loss 6.6 cm3, maximum hoop stress in drying 56 MPa.

| start | UO2 | MOX |
|---|---|---|
| placeholder | 3.49 MPa | 3.49 MPa |
| computed (FUMEX-II history) | 7.96 MPa | 7.06 MPa |
| computed_feria (history of Feria et al., Fig. 10: 19.5, 18.5, 9 kW/m) | 8.12 MPa | 6.99 MPa |

`irradiation/Allrun feria` runs the irradiation stage with the power history that
Feria et al. find to maximise the hoop stress, to the same discharge burnup. The peak
fuel temperature drops from 1336 to 1110 K, but the state at discharge barely
moves: fission gas release 5.65 % (UO2) and 6.95 % (MOX), gap closed at 29 and 27
MWd/kgHM, cold free volume 7.4 and 8.3 cm3. The power history does not explain the
gap to the data. What does:
- The free volume. The computed start loses 10 cm3 of 17.5 (the gap closes and the
  longer fuel stack takes 2.9 cm3 of plenum), against 6.6 cm3 in Feria et al. With
  the same gas, a free volume of about 12.6 cm3 would give 4 MPa. Missing: clad
  irradiation growth, crack and relocation volume, fuel swelling into the dishes.
- The fission gas release, 5.7 % against 1.7 %: about 20 % more gas. It does not
  change between the two histories, although the peak temperature does by 226 K,
  and starts at the same burnup (0.5 % at 30.6 MWd/kgHM); to be looked at in the
  SCIANTIX coupling.

Until these are in, the computed start is a bounding state (about twice the measured
pressure) and the placeholder start is the one consistent with the data.

## Limits

- Computed start: one slice stands for the rod (no axial profile), the power
  history is one level per cycle, the fuel has UO2 properties also for MOX, the pool years
  are not simulated, the helium table is extended beyond 100 y with its last slope.

- Creep: time hardening is exact only at constant stress and temperature. The
  fit covers 350-420 °C, 55-225 MPa and 16000 h; the case leaves it in time and
  in temperature.
- `hoop_inner_MPa` is the mean over each cell, in the cells along the inner
  surface. The creep strain lives at the quadrature points, so the stress is not
  evaluated on the surface itself.
- Placeholder start: the initial gas amount is the same for UO2 and MOX and is
  not computed.
- The axial effect of the outside pressure on the end caps is neglected.
- The helium tables come from generic pin-cell inventories (4.5 % UO2 at 55 and
  8 % Pu MOX at 40 MWd/kgHM), not from the irradiation of this rod.
- The swelling correlation is for UO2 and is applied to MOX unchanged; the dose
  is uniform in the pellet.
- The two fuels differ only in the helium source and, through it, in the dose.
