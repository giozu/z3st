# A slab of two materials

Case `teaching/07_two_materials_2D`. Steady conduction through a layer of
steel and a layer of insulation. It shows how a case with more than one
material is written: one region of the mesh, one card and one block of
conditions per material.

## The problem

Two layers of thickness $L_1$, $L_2$ and conductivity $k_1$, $k_2$ are in
contact. The outer faces are at $T_i$ and $T_o$ and there is no heat source.
The heat flux is the same in both layers, and the two thermal resistances add:

$$
q = \frac{T_i - T_o}{L_1/k_1 + L_2/k_2}
$$

The temperature is linear in each layer, with slope $-q/k$. The interface is at
$T_i - q L_1/k_1$.

With 60 mm of steel ($k_1$ = 50 W/m/K), 40 mm of insulation ($k_2$ = 2 W/m/K),
$T_i$ = 500 K and $T_o$ = 300 K, the insulation carries 94 % of the resistance.
The flux is 9434 W/m2 and the interface is at 488.68 K.

The domain, its mesh and the regions of `geometry.yaml`, each with the condition
that `boundary_conditions.yaml` sets on it (`output/domain.png`):

![Domain, mesh and boundary conditions](../../../../docs/source/images/teaching/07_two_materials_2D/domain.png)

## The files

### geometry.yaml and mesh.geo

```yaml
labels:
  ymin: 1
  xmax: 2
  ymax: 3
  xmin: 4
  steel: 10
  insulation: 11
```

There are two surface regions. In `mesh.geo` the strip is made of two
rectangles that share the line of the interface, each with its own
`Physical Surface`:

```
Physical Surface("steel", 10) = {1};
Physical Surface("insulation", 11) = {2};
```

The interface is not a physical group and has no label. The two rectangles
share its nodes, so the mesh is continuous across it.

### input.yaml

```yaml
materials:
  steel: steel.yaml
  insulation: insulation.yaml
```

Each surface region of `geometry.yaml` is linked to a card. The names must be
the same in the two files.

### boundary_conditions.yaml

```yaml
thermal:
  steel:
  - type: Dirichlet
    region: xmin
    temperature: 500.0   # (K)

  insulation:
  - type: Dirichlet
    region: xmax
    temperature: 300.0   # (K)
```

The conditions are grouped by the material that owns the region: `xmin` is a
side of the steel, `xmax` of the insulation.

Nothing is written for the interface. One temperature field is solved over the
whole mesh, so the temperature is continuous there, and the weak form makes the
heat flux continuous. A resistance at the interface needs two separate surfaces
and a `Robin` condition with the key `pair` (see
`verification/thermal/coaxial_gap_3D`).

## Running the case

```bash
conda activate z3st
./Allrun
```

## Reading the result

```
layer 1: 60 mm, k = 50 W/m/K   resistance L1/k1 = 1.20e-03 m2K/W
layer 2: 40 mm, k = 2 W/m/K   resistance L2/k2 = 2.00e-02 m2K/W
heat flux q = 9434.0 W/m2

interface   T = 488.68 K   (analytic 488.68)
drop in layer 1: 11.32 K,  drop in layer 2: 188.68 K
relative L2 error on the profile: 7.97e-15
```

The temperature has a kink at the interface: the slope changes by the ratio of
the conductivities. The kink falls on a line of nodes, so linear elements
represent the profile exactly. In ParaView, the field `MaterialID` of
`output/fields.vtu` shows the two regions.

The temperature across the two layers. The slope changes at the interface,
the flux does not (`output/temperature.png`):

![Temperature across the two layers](../../../../docs/source/images/teaching/07_two_materials_2D/temperature.png)

The temperature on the mesh. Most of the drop is in the insulation
(`output/temperature_field.png`):

![Temperature on the mesh](../../../../docs/source/images/teaching/07_two_materials_2D/temperature_field.png)

## Exercises

1. Swap the two cards in `input.yaml`: the 60 mm layer on the hot side is now
   the insulation. Predict the flux and the interface temperature. (Expected:
   6493.5 W/m2 and 305.19 K.)
2. Give the insulation the conductivity of the steel. What is the profile?
3. Add a uniform heat source to the steel (`gamma_heating`, `mu_gamma: 0.0`,
   as in `teaching/04_heat_conduction_2D`). The source is applied to the
   material whose card declares it. Where does the heat go?
4. Add a third layer: a third rectangle and `Physical Surface` in `mesh.geo`,
   a label in `geometry.yaml`, a card, an entry in `materials`.
