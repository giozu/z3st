# A round tensile bar

Case `teaching/02_tensile_bar_3D`. The specimen of a tensile test, meshed
whole and held at one end only. The case reads from the finite-element fields
the quantities of a hand calculation: the stress on an inclined plane, the
strains, the Tresca and von Mises stresses. It also shows how Z3ST handles a
body that the conditions leave free to move rigidly.

## The problem

A steel bar of diameter 10 mm and length 50 mm is pulled by a force $F$ = 15 kN.
With $A = \pi d^2/4$ = 78.5 mm2:

$$
\sigma_{zz} = \frac{F}{A} = 191\ \mathrm{MPa}, \qquad
\varepsilon_{zz} = \frac{\sigma}{E}, \qquad
\varepsilon_{rr} = -\nu\,\frac{\sigma}{E}
$$

On a plane whose normal makes an angle $\theta$ with the axis the normal and
shear stresses are

$$
\sigma_n = \sigma\cos^2\theta, \qquad \tau = \frac{\sigma}{2}\sin 2\theta
$$

so the largest shear stress is $\sigma/2$ at 45 degrees. In uniaxial tension
the Tresca and von Mises stresses both equal $\sigma$, and yield starts at
$F_y = S_y A$.

The bar and its mesh (`output/mesh.png`):

![The bar and its mesh](../../../../docs/source/images/teaching/02_tensile_bar_3D/mesh.png)

## The files

### geometry.yaml and mesh.geo

`geometry_type: cyl`, with the radius `Ro` and the length `Lz`. The regions are
the two ends (`bottom`, `top`), the lateral surface (`outer`) and the volume
(`steel`). `mesh.geo` meshes the circular section with triangles of 1 mm and
extrudes it in 25 layers of tetrahedra.

### s235.yaml

The material card is in the case directory. It is the steel of
`z3st/materials/steel.yaml` with `yield_strength: 235.0e+6`, the value that
`non-regression.py` uses for the yield force. The model of this case is
elastic: the yield strength is read by the script, not by the solver.

### boundary_conditions.yaml

```yaml
mechanical:
  steel:
  - type: Clamp_z
    region: bottom

  - type: Neumann
    region: top
    traction: 1.909859e+8   # F/A = 15 kN / (pi 5^2 mm^2) = 191 MPa, tensile
```

Only the axial displacement of the bottom end is fixed. Nothing opposes the
lateral contraction, so the stress is uniaxial everywhere, also at the ends.
The force is given as a traction, $F/A$.

### input.yaml

```yaml
mechanical:
  solver: linear
  remove_rigid_nullspace: true
  linear_solver: iterative_hypre
  rtol: 1.0e-12
```

With one `Clamp_z` the bar can still translate along $x$ and $y$ and rotate
about $z$. These three rigid motions cost no energy, and the stiffness matrix
is singular. With `remove_rigid_nullspace: true` Z3ST finds which of the six
rigid motions the conditions leave free and gives them to the linear solver,
which removes them from the solution. The solver has to be iterative: a direct
factorisation does not accept a singular matrix.

The alternative is to hold the bar with symmetry planes, as in
`teaching/01_3D`, and mesh a quarter of it.

## Running the case

```bash
conda activate z3st
./Allrun
```

`Allrun` also runs `plots.py` (`POST="plots.py"`), which writes five figures in
`output/`: the mesh, the stress and strain fields on the deformed bar, and the
stress and strain on an inclined plane.

## Reading the result

```
bar: d = 10 mm, L = 50 mm, A = 78.5 mm^2, F = 15.0 kN

1. stress        sigma_zz = 191.0 MPa   (F/A = 191.0 MPa)
   largest other component  6.4e-11 MPa

2. a plane whose normal is at theta from the axis: t = sigma^T n
    theta  sigma_n (MPa)  tau (MPa)
       0d          191.0        0.0
      30d          143.2       82.7
      45d           95.5       95.5
      60d           47.7       82.7
      90d            0.0        0.0
   largest shear 95.5 MPa at 45 deg: sigma/2

3. strains, from the strain field and from the displacements of the ends:
                 eps_zz = 9.549e-04  (9.549e-04)  ->  dL = 0.0477 mm
                 eps_xx = eps_yy = -2.865e-04  (-2.865e-04)  ->  dd = -0.0029 mm
                 eps_v  = 3.820e-04  = (1 - 2 nu) sigma/E: the volume grows

4. yield         Tresca = 191.0 MPa,  von Mises = 191.0 MPa
                 both equal sigma in tension: yield at F_y = S_y A = 18.5 kN (S_y = 235 MPa)
```

The stress on the inclined plane is computed from the stress tensor of the
solution as $\mathbf{t} = \boldsymbol{\sigma}^T\mathbf{n}$. The nine checks
pass at 1e-13: the displacement is linear, and linear tetrahedra represent it
exactly on any mesh.

`log_z3st.md` records the treatment of the rigid motions:

```
[INFO] rigid-body nullspace removed from mechanical solve
```

The axial stress and the von Mises stress on the deformed bar
(`output/stress_field.png`):

![Axial and von Mises stress on the deformed bar](../../../../docs/source/images/teaching/02_tensile_bar_3D/stress_field.png)

The normal and shear stress on a plane inclined to the axis
(`output/inclined_plane.png`):

![Normal and shear stress on an inclined plane](../../../../docs/source/images/teaching/02_tensile_bar_3D/inclined_plane.png)

## Exercises

1. Compute by hand the elongation and the change of diameter for $F$ = 10 kN,
   then set the traction and compare.
2. Raise the force to 20 kN, above $F_y$. What does the case report? Is the
   result valid? Which model would be needed?
3. Set `remove_rigid_nullspace: false`. What happens, and why?
4. Coarsen the mesh (`h = 0.0025`, `nz = 5` in `mesh.geo`). Do the errors
   change? Compare with exercise 3 of `teaching/04_heat_conduction_2D`.
