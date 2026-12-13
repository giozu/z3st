# A material property as a Python function

A property of a material card can be the path of a Python function in place of
a number. This is the way to add a material law to Z3ST, and it needs no change
to the solver. This tutorial describes the mechanism and what the function has
to return.

Do `teaching/06_nonlinear_conductivity_2D` first: it is a complete example.

## The mechanism

In the card of that case the conductivity is

```yaml
k: conductivity.k
```

`Spine.load_materials` recognises that the value is not a number and resolves
it with `Spine.resolve_function`:

```{literalinclude} ../../../z3st/core/spine.py
:language: python
:pyobject: Spine.resolve_function
:dedent: 4
```

The path is split at its last dot: the left part is a module, the right part a
function in it. `python3 -m z3st` puts the case directory and the `z3st`
package directory on the import path, so the module can be

- a file of the case, `conductivity.py`, with the path `conductivity.k`;
- a file of `z3st/materials`, with the path `materials.<module>.<function>`.

A law of general use goes in `z3st/materials`. A law of one study stays in its
case.

The function is called when the fields are initialised, with the temperature
field as its argument:

```{literalinclude} ../../../z3st/core/spine.py
:language: python
:pyobject: Spine.call_material_function
:dedent: 4
```

It receives `material` (the card as a dictionary) and `model` (the `Spine`
object) only if it declares arguments with those names. `material` gives
access to the other keys of the card, `model` to every field and setting of
the run.

## What the function returns

`T` is a `dolfinx.fem.Function`, a symbolic object. An expression of `T` is a
UFL expression: it is not evaluated when the function is called. It is placed
in the weak form, and evaluated at the integration points every time the
matrix is assembled, with the temperature of that moment.

This has three consequences.

- The function is called once, and the law still follows the temperature
  during the iterations.
- The expression must be written with UFL: the arithmetic operators, and
  `ufl.exp`, `ufl.ln`, `ufl.sqrt`, `ufl.conditional`, `ufl.max_value`. A
  function of `numpy` applied to `T` fails or returns the wrong object.
- A branch on the temperature cannot be a Python `if`: the value of `T` is not
  known when the function runs. Use `ufl.conditional`:

```python
import ufl

def k(T, material):
    """Two branches joined at T_c."""
    T_c = float(material["T_c"])
    low = 10.0 - 0.005 * T
    high = 10.0 - 0.005 * T_c
    return ufl.conditional(ufl.lt(T, T_c), low, high)
```

The conductivity of UO2 used by `regression/pwr_rod_2D` is written with
`ufl.exp`:

```{literalinclude} ../../../z3st/materials/fuel_thermal.py
:language: python
:pyobject: k
```

## Which properties accept a function

The signature depends on the property. The table is in the Usage page, section
"Properties as Python functions": `k(T)`, `E(T)` and `nu(T)` return a scalar,
`eigenstrain(T, material, model=, dim=)` a tensor, and `stress_function(u, T,
material, model=)` a stress tensor, which replaces the constitutive law of the
material (`constitutive: custom`,
`verification/plasticity/crystal_single_grain`).

## Checking a law

A law is verified like any other part of the model: a case with a closed form.
For a conductivity $k(T)$ between two fixed temperatures the Kirchhoff
transform gives one (`teaching/06_nonlinear_conductivity_2D`,
`verification/thermal/nn_conductivity_slab_2D`).

Before that, check the function alone. It is ordinary Python and accepts a
number as well as a field:

```python
from conductivity import k
print(k(1000.0, {"k0": 10.0, "beta": -5.0e-4}))   # 5.0
```

This works for a law written with arithmetic operators only. A law that uses
`ufl` functions returns a symbolic expression also for a number.

## Exercise

1. In a copy of `teaching/06_nonlinear_conductivity_2D` write the law
   $k(T) = 1/(a + bT)$ with `a` and `b` in the card. Take the closed form of
   the profile from `verification/thermal/nn_conductivity_slab_2D/non-regression.py`
   and adapt `non-regression.py`.
2. Add a third argument `model` to your function and print `model.regime` and
   `model.on` from it. When is the function called, and how many times?
3. Make the law depend on the position: `ufl.SpatialCoordinate(model.mesh)`
   returns the coordinates as a UFL vector. Write a conductivity that doubles
   in the right half of the slab, and compare the result with
   `teaching/07_two_materials_2D`.
