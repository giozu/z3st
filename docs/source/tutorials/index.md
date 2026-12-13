# Tutorials

The tutorials are in two tracks. The first is for running Z3ST: each tutorial
is a case in `z3st/cases/teaching/` with a text that explains its files and its
result. The second is for changing Z3ST: each tutorial follows one feature
through the code and ends with an exercise.

The sequence of the first track follows the FEniCSx tutorial of J. S. Dokken
(<https://jsdokken.com/dolfinx-tutorial/>), which teaches the same problems
written directly in DOLFINx. Reading its chapter next to the Z3ST case shows
what Z3ST does behind the YAML files.

## Using Z3ST

Each case is a directory with a `README.md`, reproduced in the pages below.
A case writes its figures to `output/`. The copies shown in the README are in
`docs/source/images/teaching/`, and `python3 docs/update_teaching_figures.py`
refreshes them from the outputs after a case has been run.
Run it with `./Allrun`, read the comparison with the closed form, then do the
exercises.

The mechanical cases come first in the numbering. The thermal ones do not
depend on them and can be done first.

| Tutorial | Case | Chapter of the FEniCSx tutorial |
|---|---|---|
| [A bar in tension on a 1D mesh](case_01_1D.md) | `teaching/01_1D` | The equations of linear elasticity |
| [A bar in tension on a 3D mesh](case_01_3D.md) | `teaching/01_3D` | Component-wise Dirichlet BC |
| [A round tensile bar](case_02.md) | `teaching/02_tensile_bar_3D` | The equations of linear elasticity |
| [A plate with a circular hole](case_03.md) | `teaching/03_plate_with_hole_2D` | The equations of linear elasticity |
| [Steady heat conduction in a slab](case_04.md) | `teaching/04_heat_conduction_2D` | Solving the Poisson equation |
| [Heat flux and convection on a slab](case_05.md) | `teaching/05_heat_flux_convection_2D` | Setting multiple Dirichlet, Neumann, and Robin conditions |
| [Temperature-dependent conductivity](case_06.md) | `teaching/06_nonlinear_conductivity_2D` | A nonlinear Poisson equation |
| [A slab of two materials](case_07.md) | `teaching/07_two_materials_2D` | Defining subdomains for different materials |
| [Transient cooling of a slab](case_08.md) | `teaching/08_transient_cooling_2D` | The heat equation |
| [A cantilever under its own weight](case_09.md) | `teaching/09_cantilever_self_weight_2D` | The equations of linear elasticity |
| [A rubber bar at large strain](case_10.md) | `teaching/10_hyperelastic_bar_3D` | Hyperelasticity |
| [Mesh convergence](case_11.md) | `teaching/11_mesh_convergence_2D` | Error control: computing convergence rates |

Some chapters of the FEniCSx tutorial have no Z3ST counterpart, because Z3ST
does not solve those equations: the Navier-Stokes equations, the Helmholtz
equation, the Poisson problem with complex numbers, the weak imposition of
Dirichlet conditions, electromagnetics and adaptive mesh refinement.

```{toctree}
:hidden:
:maxdepth: 1

case_01_1D
case_01_3D
case_02
case_03
case_04
case_05
case_06
case_07
case_08
case_09
case_10
case_11
```

## Changing Z3ST

Read them in this order.

| Tutorial | What it covers |
|---|---|
| [How a run flows](dev_run_flow.md) | the functions called by `python3 -m z3st`, from the input files to the output; the staggered loop |
| [A material property as a Python function](dev_material_property.md) | adding a material law without changing the solver |
| [Adding a boundary condition](dev_boundary_condition.md) | the path of a thermal condition from `boundary_conditions.yaml` to the weak form; exercise: a radiation condition, with its solution |
| [Adding a physics model](dev_physics_model.md) | the eight places that a new field touches; exercise: a diffusing species |
| [Writing a verification case](dev_verification_case.md) | `non-regression.py`, the two verdicts, the gold |

```{toctree}
:hidden:
:maxdepth: 1

dev_run_flow
dev_material_property
dev_boundary_condition
dev_physics_model
dev_verification_case
```
