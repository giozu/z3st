# dry_storage_rod_2D

A spent fuel rod over 100 years of dry storage: clad hoop stress from a computed
rod internal pressure, with an imposed temperature history and the helium from
alpha decay added to the gas.

First version: elastic clad, no fuel swelling. It shows what the gas alone does.

## Run

```bash
./Allrun          # reference helium source
./Allrun low      # lower estimate of the helium source
```

Six runs each (UO2 at 55 GWd/tHM and MOX at 40 GWd/tHM; 0, 20 and 100 % of the
decay helium released to the free volume), a few seconds per run. Histories go
to `results/<fuel>_f<fraction>_<source>.csv`, the figure to
`results/hoop_stress_<source>.png`.

`make_inputs.py` writes `input.yaml` and `boundary_conditions.yaml` for one case
and holds every assumption.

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

## Result (reference helium source)

Clad hoop stress, average over the wall (MPa):

| | at 0 y | maximum | reached at | at 100 y |
|---|---|---|---|---|
| UO2, 0 % released | 57.6 | 57.6 | 0 y | 31.2 |
| UO2, 20 % | 57.6 | 57.6 | 0 y | 32.6 |
| UO2, 100 % | 57.6 | 57.9 | 1 y | 38.4 |
| MOX, 0 % | 57.6 | 57.6 | 0 y | 31.2 |
| MOX, 20 % | 57.6 | 57.8 | 1 y | 37.3 |
| MOX, 100 % | 57.6 | 70.7 | 45 y | 61.9 |

With the lower helium source the MOX 100 % case peaks at 67.6 MPa; the others
change by less than 2 MPa.

Cooling wins over helium in every case but MOX with full release, where the
stress keeps rising for 45 years. No case reaches 90 MPa.

## Limits

- The clad is elastic: no creep, so no stress relaxation and no creep strain.
- No lattice swelling of the fuel, which would reduce the free volume.
- The initial gas amount is the same for UO2 and MOX and is not computed.
- No axial load from the end caps (the clad is open-ended).
- The helium tables come from generic pin-cell inventories, not from a
  referenced benchmark.
- The two fuels differ only in the helium source.
