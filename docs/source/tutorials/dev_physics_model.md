# Adding a physics model

A physics model is a new field with its own equation, solved in the staggered
loop next to the temperature and the displacement. This tutorial lists the
places that a new model touches, using the cluster dynamics model
(`z3st/models/cluster_dynamic_model.py`) as the example to read, and proposes a
small model as an exercise.

Read [How a run flows](dev_run_flow.md) first. Before writing a model, check
that the need is not met by something smaller: a material law is a Python
function ([A material property as a Python function](dev_material_property.md)),
a constitutive law is a `stress_function`, and a new term on a boundary is a
boundary condition ([Adding a boundary condition](dev_boundary_condition.md)).

## The places a model touches

Follow the word `cluster` through the code:

```bash
grep -n "cluster" z3st/core/*.py z3st/utils/writer.py
```

| Step | File | What is added |
|---|---|---|
| 1. The switch | `z3st/core/config.py` | the name in `MODEL_NAMES`, which makes `models: <name>: true` valid and creates `self.on["<name>"]` |
| 2. The class | `z3st/models/<name>_model.py` | a class with `__init__` (reads its block of `input.yaml`), the initial and boundary conditions, and `_<name>_step` (weak form, solve) |
| 3. The inheritance | `z3st/core/spine.py` | the import, the class among the parents of `Spine`, and its constructor in `Spine.__init__`, guarded by the switch |
| 4. The function space | `z3st/core/finite_element_setup.py` | the space of the field in `_setup_function_space`, guarded by the switch |
| 5. The field | `Spine.initialize_fields` | the `dolfinx.fem.Function` and its initial condition |
| 6. The step | `Solver.solve_staggered` in `z3st/core/solver.py` | the call to `_<name>_step` in the loop, the field at the previous iteration, and its flag in the convergence test |
| 7. The memory | `Spine._SNAPSHOT_FIELDS` | the name of every field that carries a value from one time step to the next |
| 8. The output | `z3st/utils/writer.py` | the field in the output file |

The static checks know two of these conventions. The check `models` expects the
module of the switch `<name>` to be `z3st/models/<name>_model.py`, and reports
a model that no case with a gold switches on. The check `mro` reports a method
of the new class whose name already exists in another parent of `Spine`.

## The class

A model class has no parent and no constructor arguments. It is a set of
methods that will run as methods of `Spine`, so `self` is the whole problem:
`self.mesh`, `self.materials`, `self.label_map`, `self.dx_tags`, `self.T` are
all available.

```{literalinclude} ../../../z3st/models/cluster_dynamic_model.py
:language: python
:start-at: class ClusterDynamicsModel
:end-before: def set_cluster_initial_conditions
```

The step method receives the field at the current iteration and at the
previous time, and the time step:

```{literalinclude} ../../../z3st/models/cluster_dynamic_model.py
:language: python
:start-at: def _cluster_step
:end-at: def _cluster_step
:dedent: 4
```

Three rules come from the models already in the code.

- Name every method after the model (`set_cluster_initial_conditions`,
  `_cluster_step`). A generic name such as `solve` or `update` replaces, or is
  replaced by, the method of another parent.
- Multiply every integral by `self.weight`, and integrate on `self.dx_tags[tag]`
  and `self.ds_tags[tag]`. The model then works in the axisymmetric regime and
  on one material at a time.
- Keep the value at the previous time step in a field of its own (`self.c_n`
  for the cluster density) and do not overwrite it inside the step. The step is
  solved again at every staggered iteration, always from the same previous
  time. A step that advances its own old value moves the field forward by one
  time step per iteration.

## The memory of a field

With `time_adaptivity`, a time step that fails is repeated with a smaller
step: `Spine.snapshot_state` copies the state before the step and
`Spine.restore_state` puts it back.

```{literalinclude} ../../../z3st/core/spine.py
:language: python
:start-at: _SNAPSHOT_FIELDS = (
:end-at: _SNAPSHOT_MATERIAL_CONSTANTS
:dedent: 4
```

A field with memory that is missing from these lists keeps the value of the
failed attempt, and the repeated step starts from a wrong state. Nothing
reports it: the run converges to a different result. Add the field and its
previous-time copy to `_SNAPSHOT_FIELDS` when the model is written.

The same holds for anything computed from the time step and stored:
`Solver.invalidate_dt_caches` clears the forms that were built with the old
step.

## Verification

A model enters Z3ST with a verification case that switches it on and compares
it with a closed form ([Writing a verification case](dev_verification_case.md)).
Start from the smallest problem that has one: a single material, one dimension
of variation, constant coefficients.

## Exercise: a diffusing species

Add a model `diffusion` for the concentration $c$ of a species that diffuses
with a constant coefficient $D_c$ (a key of the material card):

$$
\frac{\partial c}{\partial t} = \nabla\cdot(D_c\,\nabla c)
$$

with $c$ fixed on two regions. The equation has the form of the transient heat
equation, so `ThermalModel._thermal_step` with `analysis: transient` is the
model to read for the weak form, and
`teaching/08_transient_cooling_2D` gives the closed form: the same Fourier
series with $a$ replaced by $D_c$.

Work through the eight steps of the table in order, and run the case after each
of the first six. The run tells where the next piece is missing.

1. With the switch and an empty class, the case starts and the log lists the
   new model among the switches.
2. With the function space and the field, the output contains a concentration
   that stays at its initial value.
3. With the step in the loop, the concentration evolves. Compare it with the
   Fourier series.
4. Run with `time_adaptivity` on and a time step that is too large at the
   start. Is the result the same with and without the field in
   `_SNAPSHOT_FIELDS`?

There is no solution patch for this exercise: the change is spread over six
files and each of them changes often. Open a draft pull request and ask for a
review.
