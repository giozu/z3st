# A cantilever under its own weight

Case `teaching/09_cantilever_self_weight_2D`. A beam built in at one end and
bent by gravity, in plane strain, compared with beam theory. It introduces the
body force and the choice of the element order.

## The problem

A steel beam of length $L$ = 1 m and height $H$ = 0.1 m is built in at $x = 0$.
The only load is its weight. Per unit depth the load is $q = \rho g H$ and the
second moment of area is $I = H^3/12$. In plane strain the modulus of beam
theory is $E' = E/(1-\nu^2)$. The tip deflection is

$$
w(L) = \frac{qL^4}{8E'I} + \frac{qL^2}{2\kappa G H}, \qquad \kappa = \frac{5}{6}
$$

The first term is the bending deflection of Euler-Bernoulli theory, the second
the shear deflection added by Timoshenko theory. For this beam they are 53.56
and 0.61 um.

The bending stress on the top fibre at a distance $x$ from the built-in end is
$\sigma_{xx} = 6M/H^2$ with $M = q\,(L-x)^2/2$.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/09_cantilever_self_weight_2D/domain.png)

## The files

### boundary_conditions.yaml

```yaml
mechanical:
  beam:
  - type: Dirichlet
    region: xmin
    displacement: [0.0, 0.0]
```

A `Dirichlet` condition with the two components of the displacement is the
built-in end. The other sides are free.

### input.yaml

```yaml
materials:
  beam: ../../../materials/steel.yaml

regime: 2d

mechanical:
  solver: linear
  order: 2
  gravity: 9.81   # (m/s2), body force -rho g along y
```

`gravity` switches on the body force $-\rho g$ along $y$ (along $z$ in 3D). The
density is the `rho` of the material card. The key is zero by default.

`order: 2` uses quadratic elements. Exercise 1 shows why.

### mesh.geo

A structured mesh of 40 by 8 quadrilaterals.

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

```
beam L = 1.0 m, H = 100 mm, weight per unit length and depth q = 7848 N/m2

tip deflection   53.90 um
   beam theory   54.17 um  = bending 53.56 + shear 0.61

deflection along the axis:
   x = 0.25 m     5.83 um   (beam theory   5.92)
   x = 0.50 m    19.28 um   (beam theory  19.43)
   x = 0.75 m    36.14 um   (beam theory  36.35)
   x = 1.00 m    53.90 um   (beam theory  54.17)

bending stress on the top fibre at x = H: 1.903 MPa   (beam theory 1.907)
```

The agreement is within 0.5 %. Here the reference is not exact: beam theory is
itself an approximation of the two-dimensional problem, good for a slender
beam. The difference does not go to zero with a finer mesh.

The stress is compared one beam height away from the built-in end. At the
end itself the built-in condition prevents the section from contracting, and
the stress at its corners is singular: it grows with every refinement of the
mesh.

The vertical displacement of the beam axis against beam theory
(`output/deflection.png`):

![Deflection of the beam axis](../../../../docs/source/images/teaching/09_cantilever_self_weight_2D/deflection.png)

The bending stress $\sigma_{xx}$ on the mesh, with the displacement multiplied
by 1000 (`output/stress_field.png`):

![Bending stress on the deformed beam](../../../../docs/source/images/teaching/09_cantilever_self_weight_2D/stress_field.png)

## Exercises

1. Set `order: 1`. The tip deflection drops to 52.45 um and the check fails:
   linear elements are too stiff in bending. Then refine the mesh (`nx`, `ny`
   in `mesh.geo`) until the linear elements give the result of the quadratic
   ones. How many elements are needed?
2. Double `gravity`. What happens to the deflection and to the stress?
3. Make the beam shorter, $L$ = 0.3 m (`Lx` in `geometry.yaml` and in
   `mesh.geo`). The share of the shear deflection grows, and so does the
   distance from beam theory. Why?
4. Read `Stress (points)` at the corner $(0, H)$ on this mesh and on one twice
   as fine. Does the value converge?
5. Replace the weight by a traction on the top side: remove `gravity` and add
   a `Neumann` condition on `ymax` with `traction: -7848.0`. Is the deflection
   the same? Where is the load applied in the two cases?
