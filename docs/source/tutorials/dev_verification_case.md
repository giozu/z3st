# Writing a verification case

A change to Z3ST is accepted with a case that shows it gives the right result.
This tutorial describes the structure of `non-regression.py`, the two verdicts
that it produces, and the gold file.

The teaching cases are verification cases. Read the `non-regression.py` of
`teaching/05_heat_flux_convection_2D` next to this page.

## Two verdicts

`non-regression.py` runs after the solver and writes
`output/non-regression.json` with two verdicts.

- `summary` compares the result with a reference that is known independently:
  a closed form, a published value. It answers the question "is the result
  right?".
- `regression` compares the result with `output/non-regression_gold.json`, the
  result of an earlier run that was reviewed and accepted. It answers the
  question "has the result changed?".

They are different checks. A case can pass the first with a tolerance of 1 %
and still move by 0.5 % after a change to the code: only the second reports
it. A gold alone, on the other hand, protects a wrong result as faithfully as
a right one.

The directory of a case tells which references it has
(`z3st/cases/README.md`): `verification/` for both, `regression/` for a gold
only.

## The script

```{literalinclude} ../../../z3st/cases/teaching/05_heat_flux_convection_2D/non-regression.py
:language: python
:start-at: import numpy as np
```

It has four parts.

1. Reading the inputs. `case_paths(__file__)` returns the case directory, the
   output file and the path of the JSON. `load_case` returns `geometry.yaml`,
   `input.yaml` and the first material card as dictionaries. The reference is
   computed from the same files that the solver read, so it follows a change
   of the inputs.
2. The reference, as a function.
3. Reading the result. `line(vtu, field, y=..., z=..., tol=...)` returns a
   field along a coordinate line, sorted. For anything else,
   `z3st.utils.utils_extract_vtu` (`extract_field`, `extract_displacement`) or
   `pyvista` directly, as in `teaching/03_plate_with_hole_2D`.
4. The metrics and the verdict.

The helpers are in `z3st/utils/non_regression.py`. Each metric is one entry of
the dictionary `errors`:

| Helper | Use |
|---|---|
| `metric(value, reference)` | a number compared with its reference; the relative error is checked against the tolerance |
| `error_metric(value)` | a number that is already an error (a norm of a difference), compared with zero |
| `tracked(value)` | a number with no reference; it always passes `summary` and is compared with the gold |

`finish(errors, TOLERANCE, OUT_JSON, CASE_DIR)` prints the two verdicts and
writes the JSON.

## Choosing the metrics

- Compare a profile and not only one value. An error in a boundary condition
  can leave the maximum right and the shape wrong.
- Normalise an error by a scale of the problem that cannot be zero.
- Set the tolerance from the error that the mesh is expected to give, with a
  margin, and say in the docstring where the error comes from. A tolerance of
  1e-3 on a result that is exact to 1e-13 lets a real defect through, and a
  tolerance that the mesh cannot meet fails for no reason.
- If the closed form is an approximation of the problem solved (beam theory in
  `teaching/09_cantilever_self_weight_2D`), write it in the docstring: the
  error does not go to zero with the mesh.
- Where the error depends on the mesh, measure the order of convergence
  (`teaching/11_mesh_convergence_2D`).

## The gold

When the case passes and the result has been looked at (the fields in
ParaView, the profile against the reference, the log):

```bash
cp output/non-regression.json output/non-regression_gold.json
```

The gold is committed with the case. From then on the case is part of the
local suite, which finds every directory that has an `Allrun` and a gold:

```bash
cd z3st/cases
./non-regression_local.sh --list                              # the suite
./non-regression_local.sh teaching/05_heat_flux_convection_2D   # one case
```

A gold is blessed by a person who has reviewed the result. If a later change
to the code moves a gold, the pull request says why the new value is the right
one. The static check `coverage` reports a case that writes a verdict and has
no gold.

## Checklist

1. A directory in the category that matches the reference.
2. `input.yaml`, `geometry.yaml`, `boundary_conditions.yaml`, `mesh.geo`, the
   material cards. `Allrun` and `Allclean` copied from a case of the same
   dimension.
3. `non-regression.py` with the reference in its docstring.
4. `./Allrun` passes. The result is reviewed.
5. The gold is blessed.
6. `python -m z3st.utils.audit_checks` passes.
7. A case of general interest is cited in `docs/source/verification.rst`.

The rules for the continuous-integration list are in
[Contributing](../contributing.rst).

## Exercise

1. Copy `teaching/05_heat_flux_convection_2D` to a new directory
   `U_slab_two_robin_2D` in `z3st/cases/sandbox/`, which the suite never
   scans. Replace the `Neumann` condition by a second `Robin` condition
   with a hotter fluid. Derive the closed form: the flux is
   $q = (T_1 - T_2)/(1/h_1 + L/k + 1/h_2)$. Rewrite `non-regression.py`.
2. Bless a gold, then change `h_conv` of one condition. The reference follows
   the file. What does each verdict report? Is that what you want from each?
3. Restore the file and set `nx = 21` in `mesh.geo`. Do the verdicts change?
   Why not, for this problem?
