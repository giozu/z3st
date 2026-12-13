# Steady heat conduction in a slab

Case `teaching/04_heat_conduction_2D`. A slab with a uniform heat source and a
fixed temperature on each face. It is the first thermal tutorial: it shows the
files that make a Z3ST case and how a run is checked against a closed-form
solution.

## The problem

A slab of thickness $L$ and conductivity $k$ generates heat at a uniform rate
$q$ (W/m3). The faces are held at $T_i$ and $T_o$:

$$
-k \frac{d^2 T}{dx^2} = q, \qquad T(0) = T_i, \qquad T(L) = T_o
$$

The solution is a straight line between the two face temperatures plus a
parabola:

$$
T(x) = T_i + (T_o - T_i)\frac{x}{L} + \frac{q}{2k}\,x\,(L - x)
$$

The peak is at $x^* = L/2 + k\,(T_o - T_i)/(q L)$. With the values of this case
($L$ = 0.1 m, $k$ = 50 W/m/K, $q$ = 5 MW/m3, $T_i$ = 500 K, $T_o$ = 400 K) the
peak is 580 K at $x^*$ = 40 mm.

The mesh is a two-dimensional strip, 100 mm by 20 mm. The top and bottom edges
carry no condition, which in a finite-element model means zero heat flux, so
the temperature depends on $x$ only.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/04_heat_conduction_2D/domain.png)

## The files

A case is a directory. Z3ST reads four text files and a mesh.

### geometry.yaml

```yaml
name: slab
geometry_type: rect

Lx: 0.100   # slab thickness (m)
Ly: 0.020   # height of the meshed strip (m)

labels:
  ymin: 1
  xmax: 2
  ymax: 3
  xmin: 4
  slab: 5
```

`labels` maps a name to the integer tag of a region of the mesh. The four edges
and the surface each have one. The other files refer to regions by these names.

### mesh.geo

The Gmsh script that builds the mesh. `Allrun` turns it into `mesh.msh`. The
last lines assign the tags:

```
Physical Curve("xmin", 4) = {4};
Physical Surface("slab", 5) = {1};
```

The numbers are the ones in `geometry.yaml`. Z3ST finds a region by its number,
so if the two files disagree a condition is applied to the wrong region or to
none.

The mesh has 40 elements along $x$ and 8 along $y$ (`nx = 41`, `ny = 9` nodes).

### slab.yaml

The material card:

```yaml
k: 50.0               # thermal conductivity (W/m/K)
cp: 500.0             # specific heat capacity (J/kg/K)
rho: 8000.0           # density (kg/m3)
T_ref: 400.0          # initial temperature of the field (K)

gamma_heating: 5.0e+6 # (W/m3)
mu_gamma: 0.0         # (1/m)
```

The heat source is $q(x) = $ `gamma_heating` $\cdot\, e^{-\mu x}$ with $\mu$ =
`mu_gamma`. It was written for the gamma heating of a vessel wall, which decays
with depth. `mu_gamma: 0` makes it uniform.

`cp` and `rho` do not enter a steady problem. The card has no elastic
constants: `E` and `nu` are required only when `models.mechanical` is on.

### boundary_conditions.yaml

```yaml
thermal:
  slab:
  - type: Dirichlet
    region: xmin
    temperature: 500.0   # (K)

  - type: Dirichlet
    region: xmax
    temperature: 400.0   # (K)
```

The first level is the physics (`thermal`), the second the material (`slab`),
then a list of conditions. Each one names a `region` of `geometry.yaml`.

### input.yaml

```yaml
materials:
  slab: slab.yaml

regime: 2d

models:
  thermal: true
  mechanical: false

thermal:
  solver: linear
  linear_solver: direct_mumps
  rtol: 1.0e-10
  stag_tol: 1.0e-8
  convergence: rel_norm

lhr:
- 0.0
time:
- 0.0
n_steps: 1
```

- `materials` links the region `slab` to its card.
- `models` switches each physics on or off. Only the temperature is solved
  here.
- `thermal` configures the thermal solver. `stag_tol` is the tolerance of the
  staggered loop on the relative change of the temperature between two
  iterations.
- `lhr`, `time` and `n_steps` describe the power history of a fuel rod. A
  steady case without fuel has one step at time zero and zero linear heat rate.

Every key is described in the Usage page of the documentation
(<https://giozu.github.io/z3st/usage.html>).

## Running the case

Activate the environment and run:

```bash
conda activate z3st
./Allrun
```

`Allrun` does three things:

1. `gmsh mesh.geo -2` builds `mesh.msh` (log in `log_mesh.md`);
2. `python3 -m z3st` solves the case (log in `log_z3st.md`) and writes
   `output/fields.vtu`;
3. `python3 non-regression.py` compares the result with the closed form and
   writes `output/non-regression.json`.

`./Allclean` removes everything the run wrote.

`output/fields.vtu` opens in ParaView. `log_z3st.md` lists the materials, the
conditions that were applied and the residual of each iteration.

## Reading the result

`non-regression.py` prints the temperature along the mid-height of the strip
next to the closed form:

```
   x (mm)    T (K)   analytic (K)
      0.0   500.00    500.00
     12.5   542.19    542.19
     25.0   568.75    568.75
     37.5   579.69    579.69
     50.0   575.00    575.00
     62.5   554.69    554.69
     75.0   518.75    518.75
     87.5   467.19    467.19
    100.0   400.00    400.00

peak: T = 580.00 K at x = 40.0 mm   (analytic 580.00 K at 40.0 mm)
relative L2 error on the profile: 1.66e-14

Pass/Fail check (tolerance = 1.0e-03)
  T_profile_L2       → rel err = 1.66e-14  → PASS
  T_max              → rel err = 2.18e-14  → PASS
```

The error is at machine precision. In this problem the temperature depends on
one coordinate and the source is uniform, and linear elements then give the
exact temperature at the nodes. This is a property of the problem. It does not
hold in general, and exercise 3 shows what it leaves out.

The log reports two staggered iterations. The problem is linear, so the first
iteration finds the solution and the second confirms that it no longer changes:

```
#### Iteration 1/20
  ||ΔT||/||T|| = 2.626e-01
#### Iteration 2/20
  ||ΔT||/||T|| = 0.000e+00
[SUCCESS] Staggered solver converged in 2 iterations.
```

The temperature at the nodes of the mid-height line against the parabola
(`output/temperature.png`):

![Temperature across the slab, Z3ST against the closed form](../../../../docs/source/images/teaching/04_heat_conduction_2D/temperature.png)

The temperature on the mesh (`output/temperature_field.png`):

![Temperature on the mesh](../../../../docs/source/images/teaching/04_heat_conduction_2D/temperature_field.png)

## Exercises

Predict the result from the closed form, then change the file, run `./Allrun`
and compare. The values printed as `analytic` follow the files, so they update
with the change.

1. Set both faces to 400 K. Where is the peak, and what is its value?
   (Expected: at mid-thickness, $400 + qL^2/(8k)$ = 525 K.)
2. Double `k`. What happens to the rise of the temperature above the straight
   line between the faces?
3. In `mesh.geo` set `nx = 5` (four elements along $x$). The temperatures at
   the nodes are still exact, but the check `T_max` fails: the peak at 40 mm
   falls between two nodes, and the largest nodal value is 575 K at 50 mm.
   A quantity read from the nodes is only as fine as the mesh.
4. Set `mu_gamma: 25.0`. The source now decays with depth. The closed form is
   in `verification/thermal/thin_slab_dirichlet_2D/non-regression.py`; this
   case's `non-regression.py` still compares with the uniform source, so its
   check fails. Replace `analytic_T` and run it again.
