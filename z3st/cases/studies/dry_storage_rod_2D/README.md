# dry_storage_rod_2D

A spent fuel rod over 100 years of dry storage: clad hoop stress from a computed
rod internal pressure, with an imposed temperature history and the helium from
alpha decay added to the gas.

Elastic clad, fuel lattice swelling from alpha damage. No clad creep yet.

## Run

```bash
./Allrun                # reference helium source, best-estimate lattice swelling
./Allrun low            # lower estimate of the helium source
./Allrun ref upper      # upper-limit lattice swelling
./Allrun ref none       # no lattice swelling
```

Six runs each (UO2 at 55 GWd/tHM and MOX at 40 GWd/tHM; 0, 20 and 100 % of the
decay helium released to the free volume), a few seconds per run. Histories go
to `results/<fuel>_f<fraction>_<source>_<swelling>.csv`, the figure to
`results/hoop_stress_<source>_<swelling>.png`.

`make_inputs.py` writes `input.yaml`, `boundary_conditions.yaml` and `fuel.yaml`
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

## Result (reference helium source)

Clad hoop stress, average over the wall (MPa): maximum over 100 years, with the
year it is reached, for the three swelling options. All cases start at 58.4 MPa.

| | no swelling | best estimate | upper limit |
|---|---|---|---|
| UO2, 0 % of decay He released | 58.4 (0 y) | 59.4 (2 y) | 63.9 (8 y) |
| UO2, 20 % | 58.4 (0 y) | 59.6 (5 y) | 64.3 (8 y) |
| UO2, 100 % | 58.7 (1 y) | 61.2 (15 y) | 66.1 (10 y) |
| MOX, 0 % | 58.4 (0 y) | 62.7 (5 y) | 66.9 (2 y) |
| MOX, 20 % | 58.6 (1 y) | 64.1 (8 y) | 67.7 (3 y) |
| MOX, 100 % | 71.4 (40 y) | 79.6 (40 y) | 82.6 (40 y) |

At 100 years the free volume is 20.0 cm3 without swelling, 18.0 cm3 with the
best estimate (10 % less) and 17.3 cm3 with the upper limit (13 % less). The gap
stays open (70 um at 100 years with the best estimate).

Without swelling, cooling wins over helium in every case but MOX with full
release. Swelling raises the maximum stress: with the best estimate by 1 to 3 MPa
for UO2 and 4 to 8 MPa for MOX, with the upper limit by 6 to 7 MPa for UO2 and 9
to 11 MPa for MOX. No case reaches 90 MPa; the highest is 82.6 MPa.

## Limits

- The clad is elastic: no creep, so no stress relaxation and no creep strain.
- The initial gas amount is the same for UO2 and MOX and is not computed.
- No axial load from the end caps (the clad is open-ended).
- The helium tables come from generic pin-cell inventories, not from a
  referenced benchmark.
- The swelling correlation is for UO2 and is applied to MOX unchanged; the dose
  is uniform in the pellet.
- The two fuels differ only in the helium source and, through it, in the dose.
