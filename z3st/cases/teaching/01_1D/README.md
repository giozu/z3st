# A bar in tension on a 1D mesh

Case `teaching/01_1D`. A bar pulled at one end and held at the other, on a mesh
of three line elements. It is the smallest mechanical case, and its
`non-regression.py` prints the stiffness matrix and the shape functions of the
mesh, so the finite-element solution can be followed by hand.

## The problem

A bar of length $L$ = 1 m, steel ($E$ = 200 GPa, $\nu$ = 0.3), is fixed at
$x = 0$ and loaded at $x = L$ by a traction $P$ = 100 MPa. The stress is
uniaxial:

$$
\sigma_{xx} = P, \qquad \varepsilon_{xx} = \frac{P}{E}, \qquad u_x(x) = \frac{P}{E}\,x, \qquad u_x(L) = \frac{PL}{E} = 0.5\ \mathrm{mm}
$$

## The files

### geometry.yaml and mesh.geo

```yaml
geometry_type: rect
Lx: 1.000   # bar length (m)

labels:
  xmin: 1
  xmax: 2
  steel: 3
```

The mesh is a line. Its two end points are the regions `xmin` and `xmax`, and
the line is the material `steel`. `mesh.geo` sets `nx = 4` nodes, that is three
elements. `Allrun` calls Gmsh with dimension 1 (`DIM=1`).

### boundary_conditions.yaml

```yaml
mechanical:
  steel:
  - type: Dirichlet
    region: xmin
    displacement: [0.0]

  - type: Neumann
    region: xmax
    traction: 1.0e+8     # P (Pa) = 100 MPa, tensile
```

`Dirichlet` prescribes every component of the displacement: one component on a
1D mesh. `Neumann` applies a traction along the outward normal of the region. A
positive value pulls, a negative value is a pressure.

### input.yaml

```yaml
materials:
  steel: ../../../materials/steel.yaml

regime: 1d

models:
  mechanical: true
```

The material card is one of those shipped in `z3st/materials`. `regime: 1d`
selects the law of a bar, $\sigma_{xx} = E\,\varepsilon_{xx}$ with no
transverse stress. Exercise 2 shows what the regime changes.

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

`non-regression.py` assembles the stiffness matrix of the mesh and prints it,
raw and divided by $E/h$ ($h$ is the element length):

```
Normalised K * h / E
[[ 1. -1.  0.  0.]
 [-1.  2. -1.  0.]
 [ 0. -1.  2. -1.]
 [ 0.  0. -1.  1.]]
```

Each element contributes the block `[[1, -1], [-1, 1]]`, and the inner nodes,
shared by two elements, receive two contributions. Before the condition at
$x = 0$ is applied the matrix has one zero eigenvalue: the rigid translation of
the bar.

The nodal displacements follow:

```
   u_0  (at x = 0.000 m)  =  0.0000 mm
   u_1  (at x = 0.333 m)  =  0.1667 mm
   u_2  (at x = 0.667 m)  =  0.3333 mm
   u_3  (at x = 1.000 m)  =  0.5000 mm

  sigma_xx_max_err   → rel err = 1.04e-15  → PASS
  u_xL               → rel err = 8.67e-16  → PASS
```

The displacement is linear in $x$ and linear elements represent it exactly.
`output/shape_functions.png` shows the four shape functions, and
`output/displacement_decomposition.png` the displacement as their sum weighted
by the nodal values.

Displacement and stress along the bar against the closed form
(`output/bar_tension.png`):

![Displacement and stress along the bar](../../../../docs/source/images/teaching/01_1D/bar_tension.png)

The shape functions of the line elements (`output/shape_functions.png`):

![Shape functions of the line elements](../../../../docs/source/images/teaching/01_1D/shape_functions.png)

The displacement as the sum of the shape functions times the nodal values
(`output/displacement_decomposition.png`):

![Displacement as a sum of shape functions](../../../../docs/source/images/teaching/01_1D/displacement_decomposition.png)

## Exercises

1. In `mesh.geo` set `nx = 2` (one element), then `nx = 11`. Does the tip
   displacement change? Why not?
2. Set `regime: 3d` in `input.yaml`. The tip displacement becomes 0.3714 mm and
   the checks fail. The line mesh has no transverse displacement, and the 3D
   law on it gives a bar that cannot contract: its axial modulus is
   $\lambda + 2G$, not $E$, and transverse stresses
   $\sigma_{yy} = \sigma_{zz} = \nu P/(1-\nu)$ appear. The regime, and not only
   the mesh, decides the law.
3. Change the sign of `traction`. What changes in the result?
4. Halve `E` in a copy of the card (put it in the case directory and point
   `materials` to it). Predict the tip displacement.
