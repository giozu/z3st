# Temperature-dependent conductivity

Case `teaching/06_nonlinear_conductivity_2D`. The slab of
`teaching/04_heat_conduction_2D` with a conductivity that depends on the
temperature. It shows how a material property is given as a Python function,
and how Z3ST solves a nonlinear problem with its staggered loop.

## The problem

The conductivity is $k(T) = k_0\,(1 + \beta T)$. There is no heat source and
the faces are held at $T_i$ and $T_o$:

$$
-\frac{d}{dx}\left(k(T)\,\frac{dT}{dx}\right) = 0, \qquad T(0) = T_i, \qquad T(L) = T_o
$$

The equation is nonlinear: the coefficient depends on the unknown. It has a
closed form through the Kirchhoff variable

$$
\theta(T) = T + \frac{\beta}{2}\,T^2, \qquad k_0\,\frac{d\theta}{dx} = k(T)\,\frac{dT}{dx}
$$

In terms of $\theta$ the equation is $\theta'' = 0$, so $\theta$ is linear in
$x$, and $T$ follows by inverting the definition:

$$
\theta(x) = \theta(T_i) + \big(\theta(T_o) - \theta(T_i)\big)\frac{x}{L}, \qquad
T(x) = \frac{\sqrt{1 + 2\beta\,\theta(x)} - 1}{\beta}
$$

With the values of this case ($k_0$ = 10 W/m/K, $\beta$ = -5e-4 1/K, $T_i$ =
1000 K, $T_o$ = 400 K) the conductivity goes from 5 W/m/K on the hot face to
8 W/m/K on the cold face. The hot side conducts less, so the temperature
gradient is steeper there and the mid-plane is at 665.8 K, below the 700 K of a
constant conductivity.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/06_nonlinear_conductivity_2D/domain.png)

## The files

`geometry.yaml`, `mesh.geo` and `boundary_conditions.yaml` have the structure
of `teaching/04_heat_conduction_2D`. Two files are new or different.

### slab.yaml

```yaml
k: conductivity.k

k0: 10.0              # (W/m/K)
beta: -5.0e-4         # (1/K)
```

In place of a number, `k` is the path of a Python function, written as
`<module>.<function>`. Z3ST imports the module and calls the function when it
builds the weak form. The module can be in the case directory, as here, or in
`z3st/materials` (then the path is `materials.<module>.<function>`).

`k0` and `beta` are not keys that Z3ST knows. A card can carry any extra key,
and the function reads them.

### conductivity.py

```python
def k(T, material):
    return float(material["k0"]) * (1.0 + float(material["beta"]) * T)
```

`T` is the temperature field of the solver, a symbolic object and not an array
of numbers. The expression that the function returns is symbolic too (a UFL
expression), and it enters the weak form as it is written. For this reason the
function uses arithmetic operators and, when needed, the functions of `ufl`
(`ufl.exp`, `ufl.sqrt`, `ufl.conditional`), not those of `numpy`.

`material` is the card as a dictionary. The argument is optional: a function
`k(T)` is also accepted.

The solver needs no change to use a new law.

### input.yaml

```yaml
solver_settings:
  max_iters: 50
  relax_T: 1.0
  relax_adaptive: false

thermal:
  solver: linear
  stag_tol: 1.0e-8
```

The thermal solver is still `linear`. At each iteration of the staggered loop
Z3ST evaluates $k$ at the temperature of the previous iteration, solves a
linear problem and repeats until the relative change of the temperature is
below `stag_tol`. This is a fixed-point iteration. `relax_T` is the fraction of
the new temperature taken at each iteration: 1 takes all of it.

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

```
slab L = 100 mm, k(T) = 10 (1 -5.0e-04 T) W/m/K
k(1000 K) = 5.00 W/m/K,  k(400 K) = 8.00 W/m/K

   x (mm)    T (K)   analytic (K)
      0.0  1000.00   1000.00
     12.5   906.84    906.84
     25.0   821.02    821.02
     37.5   741.03    741.03
     50.0   665.83    665.83
     62.5   594.65    594.65
     75.0   526.91    526.91
     87.5   462.14    462.14
    100.0   400.00    400.00

mid-plane: T = 665.83 K   (analytic 665.83 K, constant k 700.00 K)
heat flux through the slab: q = 3.900e+04 W/m2
relative L2 error on the profile: 2.40e-10
```

The run takes eight iterations. The change of the temperature between two
iterations, printed in `log_z3st.md`, falls by about one order of magnitude at
each one:

```
#### Iteration 1/50   ||ΔT||/||T|| = 4.813e-01
#### Iteration 2/50   ||ΔT||/||T|| = 3.275e-02
#### Iteration 3/50   ||ΔT||/||T|| = 1.022e-03
#### Iteration 4/50   ||ΔT||/||T|| = 1.382e-04
#### Iteration 5/50   ||ΔT||/||T|| = 5.994e-06
#### Iteration 6/50   ||ΔT||/||T|| = 7.145e-07
#### Iteration 7/50   ||ΔT||/||T|| = 3.605e-08
#### Iteration 8/50   ||ΔT||/||T|| = 3.757e-09
```

`Allrun` plots this history in `convergence.png`.

The error of the profile, 2e-10, is set by `stag_tol` and not by the mesh.

The temperature across the slab. The dashed line is the profile that a
constant conductivity would give (`output/temperature.png`):

![Temperature across the slab with k(T) and with constant k](../../../../docs/source/images/teaching/06_nonlinear_conductivity_2D/temperature.png)

The temperature on the mesh (`output/temperature_field.png`):

![Temperature on the mesh](../../../../docs/source/images/teaching/06_nonlinear_conductivity_2D/temperature_field.png)

## Exercises

1. Set `beta: 0.0`. The problem is linear again. How many iterations does the
   run take, and why? (The closed form divides by `beta`, so
   `non-regression.py` cannot be used for this one: compare the profile with a
   straight line.)
2. Set `beta: 5.0e-4`. The conductivity now grows with the temperature. On
   which side of 700 K is the mid-plane? (Expected: 716.6 K.)
3. Set `relax_T: 0.5`. The result is the same. Count the iterations (26
   against 8) and explain the difference. Relaxation is not needed here; it
   becomes necessary when the fixed-point iteration oscillates or diverges.
4. Set `stag_tol: 1.0e-4` and read the error of the profile. Which of the two
   limits the accuracy of this run, the mesh or the tolerance?
5. Write a second law in `conductivity.py`, $k(T) = 1/(a + bT)$, with `a` and
   `b` in the card, and point `k` to it. The closed form of the profile is in
   `verification/thermal/nn_conductivity_slab_2D/non-regression.py`.
