# Adding a boundary condition

This tutorial follows one thermal condition, the convective `Robin`, from
`boundary_conditions.yaml` to the weak form. It then asks you to add a
condition that Z3ST does not have, thermal radiation, and gives the solution as
a patch.

Do `teaching/05_heat_flux_convection_2D` first: it uses the condition that is
read here.

## The path of a condition

A thermal condition goes through four places.

1. `boundary_conditions.yaml` of the case declares it.
2. `Spine.set_boundary_conditions` (`z3st/core/spine.py`) loads the file and
   calls `ThermalModel.set_thermal_boundary_conditions`
   (`z3st/models/thermal_model.py`), which checks each entry and stores it.
3. `ThermalModel._thermal_step` adds the stored conditions to the weak form.
4. The staggered loop of `Solver` (`z3st/core/solver.py`) calls
   `_thermal_step` at every iteration.

The mechanical and damage conditions follow the same path in
`mechanical_model.py` and `damage_model.py`.

## Reading the condition

The entry in the case is

```yaml
thermal:
  slab:
  - type: Robin
    region: xmax
    h_conv: 2000.0
    T_ext: 300.0
```

`set_thermal_boundary_conditions` loops over the materials and over the entries
of each one. For every entry it resolves `region` to the integer tag of the
mesh through `self.label_map`, which holds the `labels` of `geometry.yaml`, and
then branches on `type`. This is the branch of `Robin`:

```{literalinclude} ../../../z3st/models/thermal_model.py
:language: python
:start-at: elif bc_type == "Robin":
:end-at: sys.exit(1)
:dedent: 16
```

The branch does three things, and every condition does the same three:

- it reads its keys from `bc_info`, the dictionary of the YAML entry;
- it stops the run with a message if a key is missing;
- it appends a dictionary to a list of the model, here
  `self.robin_thermal[label]`, where `label` is the material. The dictionary
  carries the tag of the region (`id`) and the values, converted to `float`.

Nothing is assembled at this point. The lists `dirichlet_thermal`,
`neumann_thermal` and `robin_thermal` are created in `ThermalModel.__init__`
and are what the next stage reads.

The line printed with `[INFO]` goes to `log_z3st.md`. It is the record of what
the solver understood from the file.

## From the condition to the weak form

The steady heat equation is $-\nabla\cdot(k\nabla T) = q$. Multiplying by a
test function $v$ and integrating by parts gives

$$
\int_\Omega k\,\nabla T\cdot\nabla v\,dx + \int_{\partial\Omega} q_n\,v\,ds = \int_\Omega q\,v\,dx,
\qquad q_n = -k\,\nabla T\cdot\mathbf{n}
$$

where $q_n$ is the heat flux leaving the body. A boundary condition that is not
of Dirichlet type is a statement about $q_n$, and it enters through the
boundary integral:

- with no condition the integral is dropped, which sets $q_n = 0$;
- `Neumann` gives $q_n$ a value, so the integral is known and goes to the
  right-hand side;
- `Robin` gives $q_n = h\,(T - T_{ext})$. The part with the unknown $T$ stays
  on the left, the part with $T_{ext}$ goes to the right:

$$
\int_\Omega k\,\nabla T\cdot\nabla v\,dx + \int_{\Gamma} h\,T\,v\,ds
= \int_\Omega q\,v\,dx + \int_{\Gamma} h\,T_{ext}\,v\,ds
$$

In `_thermal_step` the left-hand side is the bilinear form `a_t`, written with
the trial function `u_t`, and the right-hand side is the linear form `L_t`. The
two boundary terms are these lines:

```{literalinclude} ../../../z3st/models/thermal_model.py
:language: python
:start-at: "# Convective mode: fixed h_conv and T_ext"
:end-at: L_t += w * h_conv * T_ext * v_t * ds_robin
:dedent: 24
```

Three names come from outside the block:

- `ds_robin = self.ds_tags[region_id]` is the surface measure restricted to the
  region. `ds_tags` and its volume counterpart `dx_tags` are built by
  `Solver._build_measures`.
- `w` is `self.weight`: 1 in Cartesian regimes and $2\pi r$ in the axisymmetric
  regime. Every integral of the model is multiplied by it, and a term without
  it is wrong in axisymmetric cases only.
- `u_t`, `v_t` are the trial and test functions of the temperature space.

### When the forms are built

`_thermal_step` builds `a_t` and `L_t` once per time step and stores the
resulting `LinearProblem` in `self._th_cache`. The following iterations of the
staggered loop reuse it: `problem_t.solve()` assembles the matrix and the
vector again from the same forms.

A quantity that changes between iterations must therefore enter the form as an
object that the form holds by reference: a `dolfinx.fem.Function`, a
`dolfinx.fem.Constant`, or a UFL expression of one. The temperature of the
current iterate, `T_new`, is such a function, and an expression of `T_new` is
evaluated again at every solve. A Python number computed from the values of
`T_new` when the form is built is frozen at that value for the whole step.

## What a new condition touches

1. A branch in `set_thermal_boundary_conditions`: keys, checks, storage, the
   `[INFO]` line. Add the name to the message of the final `else`, which lists
   the available types.
2. The term in `_thermal_step`, with `w` and the measure of the region.
3. A verification case with a closed-form reference, in
   `z3st/cases/verification/thermal/`, and its gold (see
   [Contributing](../contributing.rst)).
4. The table of thermal conditions in `docs/source/usage.rst`.

Then run `python -m z3st.utils.audit_checks` and the thermal cases of the
suite: a change to `_thermal_step` reaches all of them.

## Exercise: thermal radiation

Add a condition for a grey surface of emissivity $\varepsilon$ that radiates to
a black enclosure at temperature $T_{ext}$:

$$
q_n = \varepsilon\,\sigma\,\big(T^4 - T_{ext}^4\big), \qquad \sigma = 5.670374419\cdot 10^{-8}\ \mathrm{W/(m^2 K^4)}
$$

The entry in the case is

```yaml
  - type: Radiation
    region: xmax
    emissivity: 0.8      # (-)
    T_ext: 300.0         # (K)
```

### The term

The flux is not linear in $T$, and the thermal problem solved at each staggered
iteration is linear. The term has to be linearised about the temperature of the
current iterate $T^*$, which in the code is `T_new`.

Two linearisations are possible. Try the first one before reading on.

The first factorises the difference of the fourth powers and keeps the form of
a Robin condition, with a coefficient evaluated at $T^*$:

$$
q_n \approx h_{rad}\,(T - T_{ext}), \qquad h_{rad} = \varepsilon\,\sigma\,(T^{*2} + T_{ext}^2)(T^* + T_{ext})
$$

The second is the tangent of $q_n(T)$ at $T^*$:

$$
q_n \approx \varepsilon\,\sigma\,\big(4\,T^{*3}\,T - 3\,T^{*4} - T_{ext}^4\big)
$$

Both are exact when $T^* = T$. They differ in how the iteration reaches that
point. In the verification case below the first one does not converge: the
field starts at 300 K, where $h_{rad}$ is about 5 W/m2/K, so the first solve
returns about 20000 K; there $h_{rad}$ is very large, and the second solve
returns a temperature close to $T_{ext}$. The iteration then alternates between
the two. The tangent form is a Newton iteration on the boundary term. It
approaches the solution from above and converges in 16 iterations.

### The verification case

Copy `teaching/05_heat_flux_convection_2D` to a new directory
`slab_radiation_2D` in `z3st/cases/verification/thermal/` and replace the
`Robin` entry by the `Radiation` one. Raise `max_iters` to 50.

The flux is $q$ everywhere, so the radiating face is at

$$
T_s = \left(T_{ext}^4 + \frac{q}{\varepsilon\,\sigma}\right)^{1/4}
$$

and $T(x) = T_s + q\,(L - x)/k$. With $q$ = 100 kW/m2, $\varepsilon$ = 0.8 and
$T_{ext}$ = 300 K, $T_s$ = 1219.62 K and the heated face is at 1419.62 K.
Write `non-regression.py` on the model of the one in
`teaching/05_heat_flux_convection_2D`.

### The solution

The solution is the patch `docs/source/tutorials/solutions/radiation_bc.patch`.
It adds the branch and the term to `thermal_model.py` and creates the
verification case. From the root of the repository:

```bash
git apply docs/source/tutorials/solutions/radiation_bc.patch      # apply
cd z3st/cases/verification/thermal/slab_radiation_2D && ./Allrun
git apply -R docs/source/tutorials/solutions/radiation_bc.patch   # remove
```

Read it with any text editor: the lines that start with `+` are the ones
added.

The solution stores the condition in `self.robin_thermal`, since it is
assembled in the same loop as the Robin conditions. One consequence is that the
Newton thermal solver (`thermal: solver: newton`), which rejects Robin
conditions, rejects this one too.

The condition is not part of Z3ST. The static check `patches` of
`python -m z3st.utils.audit_checks` verifies that the patch still applies to
the code.

### Going further

1. The iteration starts from `T_ref`. What happens to the number of
   iterations if `T_ref` in the card is 10 K, and why?
2. Add the row of the new condition to the table in `docs/source/usage.rst`.
3. Combine `Radiation` and `Robin` on the same region. Does the code allow it?
   What is the closed form?
