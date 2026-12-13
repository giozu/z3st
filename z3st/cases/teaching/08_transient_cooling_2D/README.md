# Transient cooling of a slab

Case `teaching/08_transient_cooling_2D`. A hot slab whose faces are suddenly
cooled. It introduces the transient thermal analysis: the initial condition,
the time points and the time step, and the output of a run with several steps.

## The problem

The slab of `teaching/04_heat_conduction_2D`, without heat source, is at the
uniform temperature $T_0$. At $t = 0$ both faces are brought to $T_s$ and held
there:

$$
\rho c_p \frac{\partial T}{\partial t} = k \frac{\partial^2 T}{\partial x^2}, \qquad
T(x, 0) = T_0, \qquad T(0, t) = T(L, t) = T_s
$$

The solution is a Fourier series:

$$
T(x, t) = T_s + (T_0 - T_s) \sum_{n\ \mathrm{odd}} \frac{4}{n\pi}\,\sin\frac{n\pi x}{L}\; e^{-n^2 t/\tau},
\qquad \tau = \frac{L^2}{\pi^2 a}, \qquad a = \frac{k}{\rho c_p}
$$

$a$ is the thermal diffusivity and $\tau$ the time constant of the slowest
term. The higher terms decay $n^2$ times faster, so after a fraction of $\tau$
the profile is a half sine wave that shrinks.

With $k$ = 50 W/m/K, $\rho$ = 8000 kg/m3, $c_p$ = 500 J/kg/K and $L$ = 0.1 m,
$a$ = 1.25e-5 m2/s and $\tau$ = 81 s. The run covers 60 s, with $T_0$ = 600 K
and $T_s$ = 300 K.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/08_transient_cooling_2D/domain.png)

## The files

### slab.yaml

```yaml
k: 50.0               # thermal conductivity (W/m/K)
rho: 8000.0           # density (kg/m3)
cp: 500.0             # specific heat capacity (J/kg/K)

T_initial: 600.0      # temperature of the slab at t = 0 (K)
```

`rho` and `cp`, which a steady case does not use, now set the time scale.
`T_initial` is the initial condition of the temperature. Without it the field
starts at `T_ref`.

### input.yaml

```yaml
thermal:
  analysis: transient
  solver: linear

lhr:
- 0.0
- 0.0
time:
- 0.0
- 60.0
n_steps: 61
```

`analysis: transient` adds the term with the time derivative, discretised with
the backward Euler scheme. `time` lists the breakpoints of the history and
`n_steps` the number of time points over it: 61 points from 0 to 60 s give a
time step of 1 s. `lhr` has one value per breakpoint.

### boundary_conditions.yaml

Two `Dirichlet` conditions at 300 K. They hold from the first time point, which
is the sudden cooling. A `temperature` can also be a list with one value per
time point, for a face temperature that changes in time.

## Running the case

```bash
conda activate z3st
./Allrun
```

A run with several time points writes one file for each:
`output/fields_0000.vtu` to `output/fields_0060.vtu`. ParaView opens them as a
time series. `non-regression.py` reads the last one.

In `log_z3st.md` every time point has a section:

```
## Step 02/61: t = 1.00e+00 s | LHR = 0.00e+00 W/m
```

The first step, at $t = 0$, has a zero time step: it applies the conditions to
the initial field and solves nothing.

## Reading the result

```
slab L = 100 mm, diffusivity a = 1.250e-05 m2/s, time constant tau = 81.1 s
T_0 = 600 K, faces at 300 K, time step 1.00 s, t = 60 s = 0.74 tau

   x (mm)    T (K)   analytic (K)
      0.0   300.00    300.00
     12.5   370.19    369.88
     25.0   429.46    428.95
     37.5   468.86    468.27
     50.0   482.65    482.04
     62.5   468.86    468.27
     75.0   429.46    428.95
     87.5   370.19    369.88
    100.0   300.00    300.00

mid-plane: T = 482.65 K   (analytic 482.04 K)
relative L2 error on the profile: 1.13e-03
```

The error is 0.1 %, far from the machine precision of the steady cases. It
comes from the time discretisation: backward Euler is first-order accurate, and
it cools the slab a little more slowly than the exact solution. The tolerance
of the case is 1 %.

The temperature profile at five times against the Fourier series
(`output/temperature.png`):

![Temperature profiles at five times](../../../../docs/source/images/teaching/08_transient_cooling_2D/temperature.png)

The temperature on the mesh at three times, with one colour scale
(`output/temperature_field.png`):

![Temperature on the mesh at three times](../../../../docs/source/images/teaching/08_transient_cooling_2D/temperature_field.png)

## Exercises

1. Set `n_steps: 31` (time step 2 s), then `n_steps: 121` (0.5 s). The error
   goes from 1.1e-3 to 2.5e-3 and to 4.3e-4: about proportional to the time
   step, as expected from a first-order scheme.
2. Run to 400 s, about five time constants, with the same time step. What is
   the final profile?
3. Halve the thickness (`Lx` in `geometry.yaml` and in `mesh.geo`). By how
   much does the time constant change?
4. Replace the condition on `xmax` by a `Robin` condition with `h_conv: 500.0`
   and `T_ext: 300.0`. The slab is no longer symmetric. Which face cools
   faster? (`non-regression.py` does not apply to this problem.)
5. Open the series in ParaView and plot the temperature along $x$ at 1 s, 10 s
   and 60 s. At which time does the cooling reach the mid-plane?
