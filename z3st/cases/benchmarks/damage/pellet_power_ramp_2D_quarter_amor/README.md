# MOX pellet under a power ramp: Amor split

## z3st damage benchmark case

Same input as `pellet_power_ramp_2D_quarter_rankine` (see its README for the
physics, the set-up and the ramp), with `split: amor` in place of
`split: rankine`. It shows why the Rankine driver is needed for a pellet in
plane strain.

### Why the core breaks

In plane strain eps_zz = 0, so the core, hotter than T_ref, carries a large
compressive sigma_zz. Through Poisson this sigma_zz enters the in-plane
elastic strains. The volumetric/deviatoric split then finds a positive
deviatoric energy in the core, where all the in-plane stresses are
compressive, and damage grows there although nothing is in tension. The
Rankine driver uses only the in-plane principal stress and leaves the core
intact.

### Run

    ./Allrun        # 4 MPI ranks, about 4 min

### Results of the stored run

- Checks: T at the centre at 5 kW/m 1202.06 C (hand 1202.05 C), sigma_theta
  at the rim at 3.0 kW/m 139.0 MPa (hand 139.0 MPa).
- The crack opens at 3.16 kW/m (Rankine: 3.12 kW/m), leaves the rim along
  y = 0 and turns into the compressed core, r/R < 0.577.
- Diffuse damage then fills the core. Damaged area (D > 0.5):

| q' (kW/m) | amor | rankine |
|---|---|---|
| 3.2 | 3.5 % | 1.0 % |
| 4.1 | 5.3 % | 1.1 % |
| 5.0 | 11.3 % | 1.5 % |

The diffuse core damage is an artifact of the driver, not physics.
