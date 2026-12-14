# Tutorials

The tutorials are in three tracks. The first is for learning the DOLFINx calls
that Z3ST is built on: each tutorial is a short notebook. The second is for
running Z3ST: each tutorial is a case in `z3st/cases/teaching/` with a text that
explains its files and its result. The third is for changing Z3ST: each
tutorial follows one feature through the code and ends with an exercise.

The sequence of the second track follows the FEniCSx tutorial of J. S. Dokken
(<https://jsdokken.com/dolfinx-tutorial/>), which teaches the same problems
written directly in DOLFINx. Reading its chapter next to the Z3ST case shows
what Z3ST does behind the YAML files.

## FEniCSx basics

Notebooks in `docs/source/tutorials/fenicsx/`, to open in JupyterLab from the
`z3st` environment. Each one computes a few numbers with `dolfinx.fem` and
compares them with exact values. They are stored with their outputs, which the documentation shows without
running them. After a change, run them again in place with

```
jupyter nbconvert --to notebook --execute --inplace docs/source/tutorials/fenicsx/*.ipynb
```

`python3 docs/check_notebooks.py` runs them in a temporary directory and
reports the ones that fail, the final check of each notebook included. The
continuous integration runs it at every push.

| Notebook | Content |
|---|---|
| [An integral](fenicsx/01_integral.ipynb) | A 1D and a 2D mesh, `ufl.dx` and `ufl.ds`, `fem.assemble_scalar`, quadrature degree |
| [Functions on a mesh](fenicsx/02_functions.ipynb) | Function spaces, interpolation, the interpolation error and its order |
| [Integrals on a part of the mesh](fenicsx/03_subdomains.ipynb) | `meshtags`, `dx(tag)` and `ds(tag)`: materials and boundary regions, and the labels of `geometry.yaml` |
| [Derivatives and fluxes](fenicsx/04_derivatives.ipynb) | `ufl.grad`, the flux through a side, the gradient as a field, the value at a point |
| [The first problem](fenicsx/05_poisson.ipynb) | The slab of `teaching/04_heat_conduction_2D` solved by hand: weak form, Dirichlet conditions, `LinearProblem` |
| [Strain and stress](fenicsx/06_stress.ipynb) | Where the stress is read: element centres, nodes by interpolation and by projection; degree 1 against degree 2 |

```{toctree}
:hidden:
:caption: FEniCSx basics

fenicsx/01_integral
fenicsx/02_functions
fenicsx/03_subdomains
fenicsx/04_derivatives
fenicsx/05_poisson
fenicsx/06_stress
```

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
