# A bar in tension on a 3D mesh

Case `teaching/01_3D`. The bar of `teaching/01_1D` on a mesh of hexahedra. It
introduces the conditions that fix one component of the displacement, and the
use of symmetry planes to hold a body without constraining its deformation.

## The problem

A bar of length $L$ = 1 m and square section of 50 mm, steel, is pulled by a
traction $P$ = 100 MPa on the face $x = L$. The lateral faces are free, so the
bar contracts across its axis:

$$
u_x = \frac{P}{E}\,x, \qquad u_y = -\nu\,\frac{P}{E}\,y, \qquad u_z = -\nu\,\frac{P}{E}\,z
$$

The stress is $\sigma_{xx} = P$ with every other component zero, and the tip
displacement is $PL/E$ = 0.5 mm, as in the 1D case.

## The files

### geometry.yaml and mesh.geo

The box has six faces (`xmin`, `xmax`, `ymin`, `ymax`, `zmin`, `zmax`) and one
volume (`steel`). The mesh has 10 by 2 by 2 hexahedra. `Allrun` calls Gmsh with
`DIM=3`.

### boundary_conditions.yaml

```yaml
mechanical:
  steel:
  - type: Clamp_x
    region: xmin

  - type: Clamp_y
    region: ymin

  - type: Clamp_z
    region: zmin

  - type: Neumann
    region: xmax
    traction: 1.0e+8     # P (Pa) = 100 MPa, tensile
```

`Clamp_x` sets $u_x = 0$ on the region and leaves the other components free.
The three clamps make the faces `xmin`, `ymin` and `zmin` symmetry planes: the
model is one eighth of a bar twice as long and twice as wide. Together they
remove the six rigid-body motions, and none of them opposes the lateral
contraction.

A full `Dirichlet` on `xmin` would also hold the bar, but it would prevent the
end section from contracting (exercise 1).

### input.yaml

`regime: 3d`. The rest is as in `teaching/01_1D`.

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

```
[INFO] FE tip disp: u_x(L) = 0.500000 mm (ref 0.500000 mm)
[INFO] Poisson contraction at (Lx, Ly, *): u_y = -7.500 um (ref -7.500 um)

   sigma_xx ~ P     : 1.121e-08
   sigma_yy ~ 0     : 8.958e-09
   sigma_zz ~ 0     : 2.574e-08
   u_x(L)  ~ P L/E  : 7.692e-11
```

The displacement is linear in the three coordinates, so the elements represent
it exactly. The errors are of the order of 1e-8 and not 1e-15 because the case
uses an iterative linear solver (`linear_solver: iterative_hypre`) with
`rtol: 1.0e-8`.

The 1D and the 3D case give the same tip displacement: a bar element with
`regime: 1d` and a 3D bar that is free to contract are the same problem.

Displacement and stress along the bar against the closed form
(`output/bar_tension.png`):

![Displacement and stress along the bar](../../../../docs/source/images/teaching/01_3D/bar_tension.png)

## Exercises

1. Replace the three clamps by one condition, `type: Dirichlet`, `region:
   xmin`, `displacement: [0.0, 0.0, 0.0]`. The tip displacement becomes
   0.4956 mm and transverse stresses up to 17 % of $P$ appear near the clamped
   end, which can no longer contract. The contraction at the tip is now
   symmetric about the axis: $u_y$ = -3.75 um on the face `ymax`.
2. With the conditions of exercise 1, lengthen the bar (`Lx` in `geometry.yaml`
   and in `mesh.geo`). How far from the clamp is the stress uniaxial again?
3. Set `linear_solver: direct_mumps`. What happens to the errors?
4. Set `rtol: 1.0e-4` with the iterative solver. Which is the largest error
   now?
