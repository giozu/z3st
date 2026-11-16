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
```

Six runs each (UO2 at 55 GWd/tHM and MOX at 40 GWd/tHM; 0, 20 and 100 % of the
decay helium released to the free volume), a few seconds per run without creep
and minutes with it. Histories go to
`results/<fuel>_f<fraction>_<source>_<swelling>_<creep>.csv`, the figure to
`results/hoop_stress_<source>_<swelling>_<creep>.png`.

`make_inputs.py` writes `input.yaml`, `boundary_conditions.yaml`, `fuel.yaml` and
`clad.yaml`
for one case and holds every assumption.

## Model

- Axisymmetric slice of pellet and clad, 1 cm high, scaled to a 3.66 m rod for
  the gas volume.
- Temperature: uniform, 400 °C at the start, −3 °C per year, floor at 100 °C.
- Gas pressure: `models.rod_pressure`, ideal gas on plenum + pellet-clad gap, the
  gap volume taken on the deformed mesh. Free volume 20 cm3 cold.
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
  `make_inputs.py`.

## Result without creep (reference helium source)

Clad hoop stress, average over the wall (MPa): maximum over 100 years, with the
year it is reached, for the three swelling options. All cases start at 58.4 MPa.

| | no swelling | best estimate | upper limit |
|---|---|---|---|
| UO2, 0 % of decay He released | 58.4 (0 y) | 59.3 (2 y) | 63.9 (8 y) |
| UO2, 20 % | 58.4 (0 y) | 59.6 (5 y) | 64.3 (8 y) |
| UO2, 100 % | 58.7 (1 y) | 61.2 (15 y) | 66.1 (10 y) |
| MOX, 0 % | 58.4 (0 y) | 62.6 (5 y) | 66.8 (2 y) |
| MOX, 20 % | 58.6 (1 y) | 64.1 (8 y) | 67.6 (3 y) |
| MOX, 100 % | 71.4 (40 y) | 79.5 (40 y) | 82.5 (40 y) |

At 100 years the free volume is 20.0 cm3 without swelling, 18.0 cm3 with the
best estimate (10 % less) and 17.3 cm3 with the upper limit (13 % less). The gap
stays open (70 um at 100 years with the best estimate).

Without swelling, cooling wins over helium in every case but MOX with full
release. Swelling raises the maximum stress: with the best estimate by 1 to 3 MPa
for UO2 and 4 to 8 MPa for MOX, with the upper limit by 6 to 7 MPa for UO2 and 9
to 11 MPa for MOX. No case reaches 90 MPa; the highest is 82.5 MPa.

## Result with creep (reference helium source, best-estimate swelling)

Irradiated set, fast fluence 9e21 n/cm2:

| | max hoop stress (MPa) | hoop creep strain at 1 y / 100 y (%) |
|---|---|---|
| UO2, 0 % | 58.4 (0 y) | 0.09 / 0.23 |
| UO2, 20 % | 58.4 (0 y) | 0.09 / 0.24 |
| UO2, 100 % | 58.5 (1 y) | 0.09 / 0.25 |
| MOX, 0 % | 60.3 (2 y) | 0.09 / 0.26 |
| MOX, 20 % | 61.1 (2 y) | 0.09 / 0.27 |
| MOX, 100 % | 73.4 (40 y) | 0.10 / 0.33 |

The clad creeps outwards, the free volume grows and the pressure falls: the
maximum stress is 1 to 6 MPa lower than with the elastic clad. The strain levels
off after about 20 years, as the rod cools. For comparison, the ENIGMA example
cited above reports 0.32 % for a UO2 rod.

As-received set, about 25 times faster at these stresses:

| | max hoop stress (MPa) | hoop stress at 100 y (MPa) | hoop creep strain at 1 y / 100 y (%) |
|---|---|---|---|
| UO2, 0 % | 58.4 (0 y) | 18.6 | 1.61 / 3.23 |
| UO2, 20 % | 58.4 (0 y) | 19.4 | 1.61 / 3.24 |
| UO2, 100 % | 58.4 (0 y) | 22.8 | 1.62 / 3.30 |
| MOX, 0 % | 58.4 (0 y) | 18.3 | 1.64 / 3.32 |
| MOX, 20 % | 58.4 (0 y) | 21.9 | 1.65 / 3.39 |
| MOX, 100 % | 58.4 (0 y) | 35.2 | 1.68 / 3.66 |

The free volume grows from 19.5 to 33-35 cm3 and the hoop stress only falls,
whatever the helium release. These strains are far beyond the fitted range of
the law (16000 h), so this set is a bound, not a prediction.

Which set applies is open: the irradiated one was fitted at hoop stresses of
121 MPa and above, and below that its authors use the as-received one. This rod
is at about 60 MPa.

## Limits

- Creep: time hardening is exact only at constant stress and temperature. The
  fit covers 350-420 °C, 55-225 MPa and 16000 h; the case leaves it in time and
  in temperature.
- `hoop_inner_MPa` is the cell value in the cells along the inner surface. With
  creep the stress is meaningful as a cell value only: the creep strain is one
  value per cell.
- The initial gas amount is the same for UO2 and MOX and is not computed.
- The axial effect of the outside pressure on the end caps is neglected.
- The helium tables come from generic pin-cell inventories, not from a
  referenced benchmark.
- The swelling correlation is for UO2 and is applied to MOX unchanged; the dose
  is uniform in the pellet.
- The two fuels differ only in the helium source and, through it, in the dose.
