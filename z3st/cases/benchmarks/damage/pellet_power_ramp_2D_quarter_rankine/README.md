# MOX pellet under a power ramp: onset of radial cracking, Rankine driver

## z3st damage benchmark case

A quarter of the transverse cross-section of a MOX pellet (plane strain) with
a uniform heat source and the rim held at T_s. The linear heat rate rises
slowly, so every step is a steady state. The hoop stress of the intact pellet
is the parabolic profile

    sigma_theta(r) = (K dT0 / 4) (3 (r/R)^2 - 1),   K = alpha E / (1 - nu),   dT0 = q' / (4 pi k)

tensile at the rim, compressive for r/R < 1/sqrt(3) = 0.577. By the
Galileo-Rankine criterion the rim cracks when K dT0 / 2 reaches sigma_c, at
q' = 2.88 kW/m here.

The case checks the power at which the crack opens. The damage driver is
`split: rankine`: psi+ = <sigma_1>^2 / (2E), with only the in-plane principal
stresses in 2D, so that a compressed point cannot be damaged. The same input
with `split: amor` is `pellet_power_ramp_2D_quarter_amor`.

### Set-up

| Item | Value |
|---|---|
| Pellet | R = 3.49 mm, quarter disc, plane strain (`regime: 2d`) |
| Material | `mox.yaml`: E = 170 GPa, nu = 0.31, k = 2.5 W/m/K, alpha = 12e-6 /K, sigma_c = 135.7 MPa |
| Rim | Dirichlet T_s = 1316.05 K (1042.9 C); T_ref = T_s |
| Symmetry | `Clamp_y` on y = 0, `Clamp_x` on x = 0 |
| Mesh | 15 um at the rim to 40 um inside, 15 975 nodes |
| Damage | AT1, lc = 50 um (Gc = 14.4 J/m2 from sigma_c), `hybrid_constraint: true`, `split: rankine` |
| Ramp | q' = 0 -> 3.0 kW/m in one step, 0.02 kW/m steps to 3.2, 0.3 kW/m steps to 5 (17 steps) |
| Thermal | stationary |

### Run

    ./Allrun        # 4 MPI ranks, about 5 min
    ./Allrun 1      # serial

`Allrun` runs `non-regression.py` and `plot_damage.py`, which writes
`output/damage_steps.png`. `ramp.py` holds the helpers both scripts use.

### Checks

- T at the centre at 5 kW/m against T_s + q'/(4 pi k): 1202.06 C (hand 1202.05 C).
- sigma_theta at the rim at 3.0 kW/m (cells in the outer 1 % of R) against the
  hand profile at the same radii: 139.0 MPa, within 2e-4.
- Tracked: first step with D > 0.5, damaged area at 5 kW/m.

### Results of the stored run

- D_max = 0.012 at 3.10 kW/m, the crack opens at 3.12 kW/m: 8 % above the
  Galileo-Rankine 2.88 kW/m.
- Damaged area 1.0 % at 3.12 kW/m, 1.5 % at 5 kW/m: one thin crack, no diffuse
  damage in the compressed core.

### The onset depends on lc

The same case with other lc and mesh sizes (0.02 kW/m steps, not stored):

| lc (um) | rim mesh (um) | crack opens (kW/m) | above 2.88 | sigma_theta = sigma_c at a depth 2 lc (kW/m) |
|---|---|---|---|---|
| 100 | 15 | 3.52 | 22 % | 3.46 |
| 50 | 15 | 3.12 | 8.2 % | 3.15 |
| 50 | 7.5 | 3.12 | 8.2 % | 3.15 |
| 25 | 7.5 | 3.00 | 4.0 % | 3.01 |

The delay halves with lc and does not depend on the mesh. The crack opens
when the hoop stress reaches sigma_c at a depth of about 2 lc below the rim,
the half-width of an AT1 crack band; the sharp criterion is the limit lc -> 0.
This rule fits the three values of lc within 2 %; it is an observation, not a
derivation. `non-regression.py` prints both values beside the onset.

### Limits

- The case checks the onset, not the crack pattern. The crack runs along the
  x = 0 symmetry edge, and with a uniform sigma_c the nucleation site is
  chosen by the mesh.
- The crack crosses the tensile zone in one load step: the model is
  quasi-static and rate-independent.
- Brittle only: no creep or plasticity in the hot core.
