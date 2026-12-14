# Element order and where the stress is read

This study measures what the degree of the displacement elements changes in the
stress, and how accurate the stress is at the cell centres and at the nodes. It
is the basis of two defaults of Z3ST: the way the `(points)` fields are written
and the warning printed for thermo-mechanical runs with `mechanical.order: 1`.

## The questions

1. With the geometric order of the mesh fixed at 1, what is gained by raising
   the degree of the elements from 1 (P1 on triangles, Q1 on quadrilaterals)
   to 2 (P2, Q2), compared with refining the mesh?
2. The displacement is computed at the nodes. Where are the strain and the
   stress computed, and which of the values in the output file can be trusted?
3. The temperature of Z3ST is always of degree 1. What does that imply for the
   thermal stress?

## What is computed where

The unknowns of the mechanical problem are the displacements at the nodes of
the element: the vertices for degree 1, the vertices and the mid-side points
(and the centre, on quadrilaterals) for degree 2. Inside a cell the
displacement is the sum of the nodal values times the shape functions, so it is
defined at every point.

The strain is the symmetric gradient of that sum. It is also defined at every
point inside a cell, and it is not stored anywhere: it is evaluated where it is
needed. The assembly of the stiffness matrix needs it at the quadrature points.
The shape functions are continuous across a cell boundary and their gradients
are not, so the strain jumps from one cell to the next. At a node shared by
four cells there are four strains, one per cell.

For degree 1 on triangles the strain is constant in a cell. On quadrilaterals
it varies linearly in one direction for each component. For degree 2 it is
linear in the cell (with some quadratic terms on quadrilaterals).

Z3ST writes each field twice (`z3st/utils/writer.py`).

| Field | Space | How it is obtained |
|---|---|---|
| `Stress (cells)`, `Strain (cells)` | constant per cell (DG0) | the expression evaluated at the cell centre |
| `Stress (points)`, `Strain (points)` | continuous, linear (CG1) | `output.nodal_fields`: interpolation or projection |
| `Displacement` | continuous, linear (CG1) | nodal values; for order 2 the computed values at the vertices, the mid-side values are not written |

Interpolation takes at each node the value in one of the cells that share it.
Projection finds the continuous linear field closest to the stress in the
`L_2` norm, one material at a time, which amounts to a weighted average of the
cells around the node. With `output.nodal_fields: auto` (default) Z3ST projects
when `mechanical.order` is 1 and interpolates when it is 2. Sections 2 and 4
give the reason.

## The scripts

| Script | Solver | What it measures |
|---|---|---|
| `stress_convergence.py` | dolfinx | Elasticity with a known solution on the unit square: error of displacement and stress, and of the stress read in three ways |
| `thermal_consistency.py` | dolfinx | Free square with a harmonic temperature: the stress should be zero |
| `cylinder.py` | Z3ST | `verification/mechanics/thermal_gradient_2D` on other meshes, orders and `output.nodal_fields` |

`./Allrun` runs the three, in a few minutes. The numbers are stored in
`results/` and the figures in `docs/source/images/studies/element_order/`. The
study is not in the non-regression suite.

## 1. Order 1 against order 2

`stress_convergence.py` solves plane-strain elasticity on the unit square with
the displacement imposed on the boundary and a body force chosen so that the
solution is u = (sin(pi x) sin(pi y), sin(2 pi x) cos(pi y)). Meshes of 4 to 64
cells per side.

Measured orders of convergence in the `L_2` norm:

| Element | Displacement | Stress |
|---|---|---|
| P1, Q1 | 2 | 1 |
| P2, Q2 | 3 | 2 |

Halving the cell size divides the stress error by 2 with order 1 and by 4 with
order 2. At the same number of degrees of freedom (8450):

| Element | Cells per side | Displacement error (-) | Stress error (-) |
|---|---|---|---|
| P1 | 64 | 1.6e-3 | 5.1e-2 |
| P2 | 32 | 4.8e-5 | 2.8e-3 |
| Q1 | 64 | 8.4e-4 | 2.7e-2 |
| Q2 | 32 | 3.1e-5 | 1.1e-3 |

![Error against the number of degrees of freedom](../../../../docs/source/images/studies/element_order/error_vs_dofs.png)

For the same number of unknowns, order 2 on a mesh twice as coarse gives a
stress about 20 times more accurate. Quadrilaterals are about twice as accurate
as triangles of the same degree. The comparison holds for a smooth solution on
a domain with straight sides: near a crack tip or a re-entrant corner both
orders converge at the rate set by the singularity, and on a curved boundary
described by a mesh of geometric order 1 the geometry limits the gain.

The cost is not the same for the same number of unknowns: the matrix of order 2
has more entries per row, so a direct solver uses more memory and time.

## 2. Where to read the stress

Same problem. The stress error at the points, 64 cells per side:

| Element | Cell centres | Nodes, interpolated | Nodes, projected |
|---|---|---|---|
| P1 | 2.5e-2 | 2.6e-2 | 3.2e-3 |
| Q1 | 4.9e-4 | 2.5e-2 | 1.8e-3 |
| P2 | 2.0e-4 | 3.4e-4 | 5.9e-4 |
| Q2 | 1.5e-4 | 3.0e-4 | 5.4e-4 |

Measured orders of convergence of the same quantities:

| Element | Cell centres | Nodes, interpolated | Nodes, projected |
|---|---|---|---|
| P1 | 1 | 1 | 1.6 |
| Q1 | 2 | 1 | 1.5 |
| P2, Q2 | 2 | 2 | 2 |

![Stress error at the cell centres and at the nodes](../../../../docs/source/images/studies/element_order/stress_readout.png)

- The centre of a Q1 cell is a point where the stress converges with order 2,
  one more than the stress in general. The centre of a P1 triangle is not.
- With order 1 the interpolated nodal stress is the least accurate value in
  the file, and the projection is 8 to 14 times better at 64 cells per side.
- With order 2 the projection is worse than the interpolation, by a factor of
  about 1.8. The stress is already linear in the cell and its value at a
  vertex is accurate; the projection smooths it.

## 3. Thermal stress and the degree of the temperature

`thermal_consistency.py` solves a free square in plane strain with an imposed
temperature that is harmonic, so that the exact in-plane stress is zero. The
temperature is of degree 1, as in Z3ST. Any stress found is an error. Values
divided by E alpha DeltaT, with DeltaT the range of the temperature, for T = x:

| Element | Cells per side | Largest value at the nodes (-) | Largest value at the cell centres (-) |
|---|---|---|---|
| P1 | 8 | 0.21 | 0.060 |
| P1 | 32 | 0.052 | 0.014 |
| Q1 | 8 | 0.086 | 0.0022 |
| Q1 | 32 | 0.021 | 0.00054 |
| P2, Q2 | any | below 1e-9 | below 1e-9 |

![Spurious thermal stress at the nodes](../../../../docs/source/images/studies/element_order/thermal_consistency.png)

The thermal strain alpha (T - T_ref) is linear in a cell. The strain of a
degree-1 displacement is constant in a triangle and cannot follow it: the
difference, of the order of alpha times the temperature change across the cell,
appears as stress. It decreases with order 1 in the cell size. The strain of a
degree-2 displacement is linear and matches the thermal strain exactly, so for
a linear temperature the stress is zero to round-off on any mesh.

For T = x^2 - y^2, which the degree-1 temperature only approximates, order 2
no longer gives zero: the remaining stress comes from the temperature and
converges with order 2 (1.1e-4 at the nodes with Q2 and 32 cells per side,
against 2.9e-2 with Q1).

## 4. The same in Z3ST

`cylinder.py` runs `verification/mechanics/thermal_gradient_2D`: a hollow
cylinder with inner radius 20 mm and outer radius 30 mm, 500 K inside and
400 K outside, free surfaces, axisymmetric. The closed form gives a hoop
stress of -161.96 MPa and a radial stress of zero on the inner surface.

`Stress (points)` on the inner surface with 4 cells through the wall:

| Order | `output.nodal_fields` | Radial stress (MPa) | Hoop stress (MPa) |
|---|---|---|---|
| 1 | interpolation | -87.1 | -196.3 |
| 1 | projection | -53.9 | -181.7 |
| 2 | interpolation | -2.2 | -162.3 |
| 2 | projection | -1.4 | -160.0 |
| exact | | 0 | -162.0 |

The same with 32 cells through the wall:

| Order | `output.nodal_fields` | Radial stress (MPa) | Hoop stress (MPa) |
|---|---|---|---|
| 1 | interpolation | -11.7 | -166.9 |
| 1 | projection | -6.8 | -164.8 |
| 2 | interpolation | -0.04 | -161.96 |
| 2 | projection | -0.02 | -161.92 |

Relative error of the hoop stress profile, 16 cells through the wall:

| Order, cells | `Stress (cells)` | `Stress (points)`, interpolation | `Stress (points)`, projection |
|---|---|---|---|
| 1, quadrilaterals | 5.8e-4 | 7.7e-2 | 1.8e-2 |
| 1, triangles | 2.8e-2 | 7.7e-2 | 1.8e-2 |
| 2, quadrilaterals | 8.0e-5 | 2.3e-4 | 9.5e-4 |
| 2, triangles | 8.7e-5 | 2.5e-4 | 9.5e-4 |

![Error of the hoop stress in the cylinder](../../../../docs/source/images/studies/element_order/cylinder.png)

With order 1 the radial stress on a free surface, which should vanish, is
-87 MPa at the node with interpolation and 4 cells, and still -12 MPa with 32
cells. The value on a surface is the one used to compare with a limit, and it
is the least accurate one. With order 2 it is -2 MPa with 4 cells.

## Conclusions

- Thermo-mechanical cases: use `mechanical.order: 2`. It removes the mismatch
  between the linear thermal strain and the mechanical strain, and the stress
  converges with order 2 instead of 1. Z3ST prints a warning when both models
  are on with order 1.
- With order 1, read `Stress (cells)` and mesh with quadrilaterals or
  hexahedra. In that combination the stress at the cell centres converges with
  order 2. On triangles and tetrahedra it converges with order 1.
- `Stress (points)` with order 1 is a projection by default. It is better than
  the interpolation and still converges more slowly than the cell values on
  quadrilaterals; values on a boundary keep an error of first order.
- `Stress (points)` with order 2 is an interpolation by default and can be
  used for values on a surface.
- The choice between P and Q is made by the mesh, not by the input file:
  triangles and tetrahedra give P elements, quadrilaterals and hexahedra give
  Q elements.

Not covered: meshes of geometric order 2, distorted or unstructured meshes,
three dimensions, non-smooth solutions (damage, contact, plasticity), and the
run time of order 2 against a refined order 1.
