# A rubber bar at large strain

Case `teaching/10_hyperelastic_bar_3D`. The bar of `teaching/01_3D` made of
rubber and stretched by 45 %. It introduces a nonlinear material law, selected
in the material card, and the nonlinear mechanical solver.

## The problem

Linear elasticity assumes small strains. A rubber bar pulled to one and a half
times its length needs a law written for finite deformation. Z3ST has the
compressible Neo-Hookean law, with the strain energy

$$
\psi(\mathbf{F}) = \frac{\mu}{2}\,(\mathrm{tr}\,\mathbf{C} - 3) - \mu\ln J + \frac{\lambda}{2}\,(\ln J)^2,
\qquad \mathbf{F} = \mathbf{I} + \nabla\mathbf{u}, \quad \mathbf{C} = \mathbf{F}^T\mathbf{F}, \quad J = \det\mathbf{F}
$$

In uniaxial tension the deformation is uniform, $\mathbf{F} =
\mathrm{diag}(\lambda_1, \lambda_2, \lambda_2)$, where $\lambda_1$ and
$\lambda_2$ are the axial and lateral stretches (deformed length over initial
length). The first Piola-Kirchhoff stress $\mathbf{P} =
\partial\psi/\partial\mathbf{F}$, the force per unit undeformed area, is
diagonal:

$$
P_{ii} = \mu\left(\lambda_i - \frac{1}{\lambda_i}\right) + \lambda\,\frac{\ln J}{\lambda_i}
$$

The traction $t$ is applied per unit undeformed area, so $P_{11} = t$, and the
lateral faces are free, $P_{22} = 0$. These two equations give the two
stretches; `non-regression.py` solves them numerically. The Cauchy stress, the
force per unit deformed area, is $\sigma_{xx} = t/\lambda_2^2$: it is larger
than $t$ because the section shrinks.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/10_hyperelastic_bar_3D/domain.png)

## The files

### rubber.yaml

```yaml
constitutive: hyperelastic

E: 3.0e+6             # Young's modulus at small strain (Pa)
nu: 0.45              # Poisson's ratio at small strain (-)
```

`constitutive` selects the law of the material. The default is `lame`, linear
elasticity. With `hyperelastic` the Lame constants $\mu$ and $\lambda$ of the
Neo-Hookean energy are computed from `E` and `nu`, which are the moduli that
the law has at small strain.

### input.yaml

```yaml
mechanical:
  solver: non-linear
  linear_solver: direct_mumps
  rtol: 1.0e-10
```

The stress is no longer linear in the displacement, and the step is solved by
Newton's method (PETSc SNES). The tangent matrix is derived automatically from
the energy.

### boundary_conditions.yaml

The three symmetry clamps of `teaching/01_3D` and a `Neumann` condition with
`traction: 1.0e+6` on `xmax`. The mesh is not updated during the solution, so
the traction acts on the undeformed area.

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

```
Neo-Hookean: mu = 1.034 MPa, lambda = 9.310 MPa;  nominal traction t = 1.00 MPa

axial stretch      l1 = 1.45470   (closed form 1.45470;  linear elasticity 1.33333)
lateral stretch    l2 = 0.84258   (closed form 0.84258;  linear elasticity 0.85000)
volume ratio       J  = 1.03275   (closed form 1.03275)
Cauchy stress sigma_xx = 1.4086 MPa   (closed form t/l2^2 = 1.4086 MPa)
```

The bar stretches by 45 %, against the 33 % of linear elasticity with the same
`E`: in tension the Neo-Hookean law softens as the bar thins. The stress in
`output/fields.vtu` is the Cauchy stress, 41 % above the nominal traction.

The deformation is uniform, so the result does not depend on the mesh. In
`log_z3st.md` the step is marked `Non-linear solver (SNES Newton)`.

The nominal traction against the axial stretch: the Neo-Hookean closed form,
linear elasticity and the Z3ST result (`output/stretch.png`):

![Nominal traction against axial stretch](../../../../docs/source/images/teaching/10_hyperelastic_bar_3D/stretch.png)

The axial displacement on the deformed bar at true scale, with the outline of
the undeformed bar (`output/displacement_field.png`):

![Axial displacement on the deformed bar](../../../../docs/source/images/teaching/10_hyperelastic_bar_3D/displacement_field.png)

## Exercises

1. Set `traction: 1.0e+4`. The strain is 0.3 %. Compare the two stretches with
   linear elasticity.
2. Remove `constitutive: hyperelastic` from the card and set `solver: linear`.
   Which stretch does the case give at 1 MPa? Which of the two models would you
   trust at this strain?
3. Change the sign of the traction. Is the response in compression the mirror
   image of the one in tension? Compare $\lambda_1 - 1$ in the two cases.
4. Set `nu: 0.49`. The material is closer to incompressible. What happens to
   the volume ratio $J$?
5. Raise the traction in steps (2, 3, 4 MPa). Does Newton's method converge
   from the undeformed state at every load? A `traction` can be a list with one
   value per time point, which applies the load gradually.
