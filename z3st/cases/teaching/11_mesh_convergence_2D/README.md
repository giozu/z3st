# Mesh convergence

Case `teaching/11_mesh_convergence_2D`. Steady conduction through the wall of
a thick cylinder, in the axisymmetric regime. The temperature is a logarithm of
the radius, which the elements cannot represent exactly, so the solution has an
error that depends on the mesh. The case measures how fast the error falls when
the mesh is refined.

## The problem

A cylinder of inner radius $R_i$ and outer radius $R_o$ has its surfaces at
$T_i$ and $T_o$:

$$
\frac{1}{r}\frac{d}{dr}\left(r\,k\,\frac{dT}{dr}\right) = 0, \qquad
T(r) = T_i + (T_o - T_i)\,\frac{\ln(r/R_i)}{\ln(R_o/R_i)}
$$

Here $R_i$ = 10 mm, $R_o$ = 50 mm, $T_i$ = 600 K and $T_o$ = 400 K. The wall is
thick, and the profile is far from a straight line.

For elements of degree $p$ and a smooth solution, the error of the temperature
falls as $h^{p+1}$, where $h$ is the element size. The thermal model of Z3ST
uses linear elements, so halving $h$ should divide the error by four. The
exponent measured from two meshes is the observed order of convergence:

$$
p_{obs} = \frac{\ln(e_1/e_2)}{\ln(h_1/h_2)}
$$

An observed order equal to the expected one is evidence that the model is
implemented correctly. It is a stronger check than a small error on one mesh.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/11_mesh_convergence_2D/domain.png)

## The files

### geometry.yaml and input.yaml

```yaml
geometry_type: cyl

Ri: 0.010   # inner radius (m)
Ro: 0.050   # outer radius (m)
Lz: 0.010   # height of the meshed slice (m)
```

```yaml
regime: axisymmetric
```

The mesh is the $r$-$z$ section of the cylinder: the first coordinate is the
radius, the second the axis. With `regime: axisymmetric` every integral of the
weak form is multiplied by $2\pi r$. The files are otherwise those of a plane
case.

### mesh.geo

```
DefineConstant[ nr = {9, Name "nr"} ];   // nodes across the wall
```

The number of nodes across the wall is a parameter with a default. `Allrun`
uses the default, eight elements. It can be set from the command line:

```bash
gmsh mesh.geo -2 -setnumber nr 17
```

### reference.py and convergence.py

`reference.py` holds the closed form and the error measure: the root mean
square of the nodal error along the radius, divided by $T_i - T_o$. Both
`non-regression.py` and `convergence.py` import it.

`convergence.py` is the study. For 4, 8, 16, 32 and 64 elements it copies the
input files to a temporary directory, builds the mesh with that `nr`, runs
`python3 -m z3st` there and computes the error. The case directory is not
touched.

## Running the case

```bash
conda activate z3st
./Allrun                 # one run, eight elements
python3 convergence.py   # the study, five runs
```

## Reading the result

`./Allrun` on eight elements:

```
   r (mm)    T (K)   analytic (K)
     10.0   600.00    600.00
     15.0   550.00    549.61
     20.0   514.28    513.86
     25.0   486.50    486.14
     30.0   463.77    463.48
     35.0   444.53    444.32
     40.0   427.87    427.73
     45.0   413.16    413.09
     50.0   400.00    400.00

RMS error / (T_i - T_o): 1.29e-03
```

The error is largest near the inner surface, where the profile is most curved.

`python3 convergence.py`:

```
 elements    h (mm)    RMS error    order
        4    10.000   4.152e-03        -
        8     5.000   1.288e-03     1.69
       16     2.500   3.466e-04     1.89
       32     1.250   8.896e-05     1.96
       64     0.625   2.247e-05     1.98
```

The observed order tends to 2. On the coarsest meshes it is lower: the estimate
$h^{p+1}$ holds when the elements are small compared with the scale over which
the solution varies. `output/convergence_rate.png` shows the error against $h$
in logarithmic scale, next to a line of slope 2.

The temperature across the wall on the default mesh of 8 elements
(`output/temperature.png`):

![Temperature across the wall on the default mesh](../../../../docs/source/images/teaching/11_mesh_convergence_2D/temperature.png)

The error against the element size, written by `convergence.py`
(`output/convergence_rate.png`):

![Error against element size](../../../../docs/source/images/teaching/11_mesh_convergence_2D/convergence_rate.png)

The temperature on the default mesh (`output/temperature_field.png`):

![Temperature on the mesh](../../../../docs/source/images/teaching/11_mesh_convergence_2D/temperature_field.png)

## Exercises

1. From the table, how many elements are needed for an error below 1e-5?
   Add the mesh to `ELEMENTS` in `convergence.py` and check.
2. Set `Ri: 0.040` (in `geometry.yaml` and in `mesh.geo`). The wall is thin and
   the profile almost straight. How does the error on four elements change?
   Does the order change?
3. Grade the mesh towards the inner surface: in `mesh.geo` replace
   `Transfinite Curve {1, 3} = nr;` by
   `Transfinite Curve {1, -3} = nr Using Progression 1.15;`. Compare the error
   on eight elements with the uniform mesh.
4. Do the same study on `teaching/04_heat_conduction_2D`. Why is there nothing
   to measure?
5. Do the study on the tip deflection of
   `teaching/09_cantilever_self_weight_2D` with `order: 1` and `order: 2`,
   taking the finest mesh as the reference. Which order do you observe for
   each?
