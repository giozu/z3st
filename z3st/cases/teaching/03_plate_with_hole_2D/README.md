# A plate with a circular hole

Case `teaching/03_plate_with_hole_2D`. A wide plate under tension with a
circular hole, in plane strain, compared with Kirsch's solution. Unlike the
bars, the stress is not uniform: the result depends on the mesh, and the case
is about how close a mesh gets to the closed form.

## The problem

A plate under a remote tension $\sigma$ along $x$ has a hole of radius $a$ at
the origin. For an infinite plate (Kirsch), with $\varphi$ measured from the
load direction, the hoop stress on the edge of the hole is

$$
\sigma_{\theta\theta}(a, \varphi) = \sigma\,(1 - 2\cos 2\varphi)
$$

It is $3\sigma$ at 90 degrees from the load and $-\sigma$ on the load axis: the
hole multiplies the stress by three. Across the section through the hole
normal to the load,

$$
\sigma_{xx}(0, r) = \sigma\left(1 + \frac{a^2}{2r^2} + \frac{3a^4}{2r^4}\right)
$$

which decays to $1.22\,\sigma$ at $r = 2a$ and $1.02\,\sigma$ at $r = 5a$.

Here $a$ = 10 mm, $\sigma$ = 100 MPa, and the plate has a half-side of $20a$.

The quarter plate and a close-up of the mesh at the hole (`output/mesh.png`):

![The quarter plate and the mesh at the hole](../../../../docs/source/images/teaching/03_plate_with_hole_2D/mesh.png)

## The files

### geometry.yaml and mesh.geo

A quarter of the plate is meshed. The regions are the hole edge (`hole`), the
four sides and the surface (`plate`).

`mesh.geo` builds the quarter plate by subtracting a disk from a rectangle, and
sets the element size from the distance to the hole: `h_hole = a/40` on the
edge, growing to `h_far = L/15` beyond six radii. The mesh is fine where the
stress varies quickly and coarse elsewhere.

### boundary_conditions.yaml

```yaml
mechanical:
  plate:
  - type: Clamp_x
    region: xmin

  - type: Clamp_y
    region: ymin

  - type: Neumann
    region: xmax
    traction: 1.0e+8   # remote tension along x (Pa) = 100 MPa
```

`xmin` and `ymin` are the symmetry planes of the quarter plate. The hole edge
and the top side have no condition and are free of traction.

### input.yaml

```yaml
regime: 2d

mechanical:
  solver: linear
  order: 2
  linear_solver: direct_mumps
```

`regime: 2d` is plane strain: $\varepsilon_{zz} = 0$. `order: 2` uses quadratic
elements for the displacement, which follow the stress gradient at the hole
better than linear ones on the same mesh.

## Running the case

```bash
conda activate z3st
./Allrun
```

`plots.py` writes the mesh, the stress field around the hole and the comparison
with Kirsch in `output/`.

## Reading the result

```
hole a = 10 mm, remote tension sigma = 100 MPa

on the hole edge, 90 deg from the load : sigma_xx = 3.018 sigma   (Kirsch: 3)
on the hole edge, on the load axis     : sigma_yy = -1.017 sigma  (Kirsch: -1)

across the section x = 0:
   r = 1.00 a   sigma_xx = 3.018 sigma   (Kirsch 3.000)
   r = 2.08 a   sigma_xx = 1.204 sigma   (Kirsch 1.197)
   r = 3.01 a   sigma_xx = 1.081 sigma   (Kirsch 1.074)
   r = 4.82 a   sigma_xx = 1.027 sigma   (Kirsch 1.024)

RMS error / sigma: section 1.17e-02, hole edge 1.42e-02
plane strain: sigma_zz at the peak = 0.906 sigma = nu (sigma_xx + sigma_yy) = 0.906 sigma
```

The errors are of the order of 1 %, and the tolerance of the case is 3 %. Two
things separate the model from Kirsch's solution: the plate is finite, and the
mesh is finite. The exercises separate them.

The in-plane stresses of this problem do not depend on the elastic constants,
so they are the same in plane strain and in plane stress. Plane strain adds
$\sigma_{zz} = \nu\,(\sigma_{xx} + \sigma_{yy})$, printed in the last line.

$\sigma_{xx}$ and the von Mises stress around the hole
(`output/stress_field.png`):

![Stress around the hole](../../../../docs/source/images/teaching/03_plate_with_hole_2D/stress_field.png)

The stress on the section $x = 0$ and on the hole edge against Kirsch
(`output/kirsch.png`):

![Z3ST against Kirsch](../../../../docs/source/images/teaching/03_plate_with_hole_2D/kirsch.png)

## Exercises

1. Set `h_hole = a/10` in `mesh.geo`. How does the stress concentration factor
   change? And with `a/80`?
2. Set `order: 1` with the original mesh. Compare the error on the hole edge
   with the quadratic result.
3. Reduce the plate to a half-side of $5a$ (`L` in `mesh.geo`, `Lx` and `Ly`
   in `geometry.yaml`). The stress concentration factor rises above 3. Is it an
   error of the mesh or a property of the narrower plate?
4. Read $\sigma_{zz}$ at the peak. What would it be in plane stress? Why does
   the von Mises stress differ between the two?
