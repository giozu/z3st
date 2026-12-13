# How a run flows

This tutorial follows `python3 -m z3st` from the command line to the output
file. It names the functions in the order in which they are called, so that a
change to the code can be placed. Read it with the source open.

A good case to follow is `teaching/04_heat_conduction_2D`: its `log_z3st.md`
has one section for each stage below.

## The objects

`python3 -m z3st` runs `z3st/__main__.py` in the case directory. It builds one
object, `problem`, of class `Spine` (`z3st/core/spine.py`):

```{literalinclude} ../../../z3st/core/spine.py
:language: python
:start-at: class Spine(
:end-at: ):
```

`Spine` inherits from every part of the code. `Config` reads `input.yaml`,
`FiniteElementSetup` builds the function spaces, `Solver` holds the staggered
loop, and each physics model is a class in `z3st/models/`. A method of a model
is therefore called as `self.<method>` from any other part, and all the state
(fields, materials, conditions) is stored as attributes of the one object.

Two consequences:

- two methods with the same name in two models collide without a message, so
  the methods of a model carry distinctive names (`creep_stress`,
  `set_thermal_boundary_conditions`). The static check
  `python -m z3st.utils.audit_checks mro` lists the collisions;
- the constructor of a model is called only if the model is switched on, so
  the attributes of a model that is off do not exist.

The mesh is the one object that is held and not inherited:
`problem.mgr` is a `MeshManager` (`z3st/core/mesh/`), which also resolves the
labels of `geometry.yaml`.

## Set-up

`__main__` calls, in this order:

| Call | What it does |
|---|---|
| `Spine(input_file, mesh_file, geometry)` | reads the mesh and its tags, runs `Config.__init__` (the switches `self.on`, the regime), `FiniteElementSetup.__init__` (function spaces), `Solver.__init__` (solver settings), then the constructor of each active model |
| `problem.load_materials(...)` | stores the material cards, computes the Lame constants, resolves the properties given as Python functions, checks the keys that the active models need |
| `problem.initialize_fields()` | creates the fields (`T`, `u`, `D`, ...) and sets the initial temperature |
| `problem.set_boundary_conditions()` | reads `boundary_conditions.yaml` and calls `set_thermal_boundary_conditions`, `set_mechanical_boundary_conditions`, `set_damage_boundary_conditions` |

`self.on` is the dictionary of the switches of `models:` in `input.yaml`, for
example `self.on["thermal"]`. Code that belongs to one physics is guarded by
it.

## The time loop

`__main__` builds the list of time points from `time` and `n_steps` and loops
over it. For each time point:

1. `problem.parameters(lhr)` and `problem.set_power()` set the linear heat rate
   and the heat source of the step;
2. `problem.update_state(dt)` advances the quantities integrated in time
   (burnup, swelling);
3. `problem.solve(max_iters, dt)` runs the staggered loop;
4. `problem.get_results()` computes the derived fields (strain, stress) and the
   writer (`z3st/utils/writer.py`) adds the time point to the output.

With `time_adaptivity` on, a step that does not converge is repeated with a
smaller time step. `problem.snapshot_state()` saves the fields before the step
and `problem.restore_state()` puts them back. A model that adds a field with
memory has to register it there (see [Adding a physics model](dev_physics_model.md)).

## The staggered loop

`Solver.solve_staggered` (`z3st/core/solver.py`) solves the fields one after
the other and repeats until none of them changes:

```{literalinclude} ../../../z3st/core/solver.py
:language: python
:start-at: "# --. THERMAL STEP --.."
:end-before: "# --. MECHANICAL STEP --.."
:dedent: 12
```

The blocks that follow have the same shape for the displacement
(`_mechanical_step`), the damage (`_damage_step`), the cluster density
(`_cluster_step`) and the porosity (`_porosity_step`). Each `_<physics>_step`
belongs to its model: it builds or reuses the weak form, solves, applies the
relaxation and returns whether the field has converged, that is whether its
relative change since the previous iteration is below `stag_tol`.

The order is fixed: temperature, displacement, damage, cluster, porosity. A
field sees the current iterate of those before it and the previous iterate of
those after it. When all the fields have converged the loop ends with

```
[SUCCESS] Staggered solver converged in N iterations.
```

A single linear field converges at the second iteration, which confirms the
first. A problem with a temperature-dependent conductivity needs more
(`teaching/06_nonlinear_conductivity_2D`).

## Where to look

| To change | Look at |
|---|---|
| a key of `input.yaml` | `z3st/core/config.py`, and the model that reads its block (`self.th_cfg`, `self.input_file.get("mechanical")`) |
| a material key | `Spine.load_materials` |
| a boundary condition | `set_<physics>_boundary_conditions` and `_<physics>_step` of the model ([Adding a boundary condition](dev_boundary_condition.md)) |
| a material law | no change to the code ([A material property as a Python function](dev_material_property.md)) |
| the weak form of a physics | `_<physics>_step` in `z3st/models/<physics>_model.py` |
| the order or the convergence test of the fields | `Solver.solve_staggered` |
| what is written to the output | `Spine.get_results` and `z3st/utils/writer.py` |

The class diagram is in [Architecture](../architecture.md).

## Exercise

Run `teaching/04_heat_conduction_2D` and open `log_z3st.md`. For each of these
lines find the function that prints it (`grep -rn "<text>" z3st/`):

1. `Material loaded: slab`
2. `[INFO] Dirichlet thermal BC on 'slab'`
3. `Building weak form, volume integrals (dx) for slab`
4. `[SUCCESS] Staggered solver converged`

Then add a `print` of the largest temperature at the end of
`ThermalModel._thermal_step`, run the case and find your line in the log.
Remove it afterwards (`git diff` shows what you changed, `git checkout
z3st/models/thermal_model.py` restores the file).
