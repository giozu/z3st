# Heat flux and convection on a slab

Case `teaching/05_heat_flux_convection_2D`. The slab of
`teaching/04_heat_conduction_2D` without heat source, heated by an imposed flux
on one face and cooled by a fluid on the other. It introduces the three types
of thermal condition: `Dirichlet`, `Neumann` and `Robin`.

## The problem

Heat enters the face $x = 0$ at a rate $q$ (W/m2). The face $x = L$ exchanges
heat with a fluid at temperature $T_{ext}$ through a heat transfer coefficient
$h$ (W/m2/K):

$$
-k \frac{d^2 T}{dx^2} = 0, \qquad
-k \frac{dT}{dx}\bigg|_{0} = q, \qquad
-k \frac{dT}{dx}\bigg|_{L} = h\,\big(T(L) - T_{ext}\big)
$$

All the heat that enters leaves through the cooled face, so the flux is $q$
everywhere and the temperature is a straight line:

$$
T(x) = T_{ext} + \frac{q}{h} + \frac{q\,(L - x)}{k}
$$

The two terms are two temperature drops in series: $q/h$ across the fluid film
and $qL/k$ across the slab. Their ratio is the Biot number $hL/k$.

With the values of this case ($L$ = 0.1 m, $k$ = 50 W/m/K, $q$ = 100 kW/m2,
$h$ = 2000 W/m2/K, $T_{ext}$ = 300 K) the cooled face is at 350 K and the
heated face at 550 K.

No temperature is prescribed anywhere. The level of the solution comes from the
Robin condition.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/05_heat_flux_convection_2D/domain.png)

## The files

`geometry.yaml`, `mesh.geo` and `input.yaml` are those of
`teaching/04_heat_conduction_2D`. The material card `slab.yaml` has no heat
source. The case differs in `boundary_conditions.yaml`:

```yaml
thermal:
  slab:
  - type: Neumann
    region: xmin
    flux: -1.0e+5        # (W/m2)

  - type: Robin
    region: xmax
    h_conv: 2000.0       # heat transfer coefficient (W/m2/K)
    T_ext: 300.0         # bulk temperature of the fluid (K)
```

The thermal conditions are:

| `type` | Keys | Meaning |
|---|---|---|
| `Dirichlet` | `temperature` (K) | the temperature of the region is fixed |
| `Neumann` | `flux` (W/m2) | the heat flux through the region is fixed |
| `Robin` | `h_conv` (W/m2/K), `T_ext` (K) | the flux is proportional to the difference between the surface temperature and `T_ext` |

The sign of `flux` follows the outward normal: a negative value is heat
entering the body, a positive value heat leaving it. A region with no condition
has zero flux.

`Robin` has a second form, with the key `pair` in place of `h_conv` and
`T_ext`. It couples two surfaces through a gap conductance and is used between
fuel and cladding (`regression/pwr_rod_2D`).

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

```
slab L = 100 mm, k = 50 W/m/K
flux in at x = 0: q = 1.0e+05 W/m2;  convection at x = L: h = 2000 W/m2/K, T_ext = 300 K

heated face   T(0) = 550.00 K   (analytic 550.00)
cooled face   T(L) = 350.00 K   (analytic 350.00)
drop in the slab   q L/k = 200.0 K,  drop in the fluid film   q/h = 50.0 K
Biot number h L/k = 4.0
relative L2 error on the profile: 9.37e-14
```

The profile is linear, and linear elements represent it exactly.

In `log_z3st.md` each condition is listed when it is read and again when it
enters the weak form:

```
[INFO] Neumann thermal BC on 'slab' → -100000.0 W/m² at region 'xmin'
[INFO] Robin (convective) thermal BC on 'slab' → h=2000.0 W/(m²·K), T_ext=300.0 K at region 'xmax'
```

Check these lines after every change to `boundary_conditions.yaml`: they show
what the solver understood.

The temperature across the slab and, dashed, the fluid temperature. The gap
at $x = L$ is the drop in the fluid film (`output/temperature.png`):

![Temperature across the slab and the fluid temperature](../../../../docs/source/images/teaching/05_heat_flux_convection_2D/temperature.png)

The temperature on the mesh (`output/temperature_field.png`):

![Temperature on the mesh](../../../../docs/source/images/teaching/05_heat_flux_convection_2D/temperature_field.png)

## Exercises

1. Set `h_conv: 200.0`. Predict both face temperatures. (Expected: 800 K and
   1000 K. The drop in the film grows ten times, the drop in the slab does not
   change.)
2. Set `h_conv: 2.0e+7`. The cooled face goes to `T_ext`: a Robin condition
   with a very large coefficient acts as a Dirichlet condition.
3. Change the sign of `flux`. Heat is now extracted at $x = 0$. Predict both
   face temperatures. (Expected: 250 K at the fluid side and 50 K at $x = 0$.
   The slab is colder than the fluid, which now heats it.)
4. Remove the `Robin` condition and keep the `Neumann` one. Heat enters and
   cannot leave, so the steady problem has no solution, and the temperature is
   defined up to a constant: the matrix is singular. Run the case and read
   the end of `log_z3st.md`. Z3ST stops while it reads the boundary
   conditions, with the message that the stationary thermal problem has no
   `Dirichlet` and no convective `Robin` condition. A steady thermal problem
   needs at least one of the two.
