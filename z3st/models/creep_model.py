# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Implicit creep via the incremental variational principle, tangent by AD.

A creeping material (card key ``creep: norton``) evolves a creep-strain tensor
state ε_cr. The implicit (backward-Euler) step is the stationarity point of the
incremental potential (Ortiz & Stainier)

    Π(u, Δε_cr) = ∫ ψ_el(ε(u) − ε* − ε_cr^n − Δε_cr) + Δt φ*(Δε_cr/Δt) dx,

with the Norton dual dissipation potential φ*. Because Δε_cr is cell-local
(no gradients), its stationarity condition condenses to one scalar equation
per point — the classical viscoplastic radial return for von Mises flow:

    g(Δγ) = Δγ − Δt·[A(T)·(σ_eq_trial − 3G·Δγ)^n + B·φ·(σ_eq_trial − 3G·Δγ)] = 0,
    Δε_cr = Δγ · (3/2) s_trial / σ_eq_trial,

with A(T) = A0·exp(−Q/RT) (Norton + Arrhenius) and an optional in-pile
irradiation-creep term linear in stress, ε̇_irr = B·φ·σ_eq (card keys
``creep_irr_B`` + ``fast_flux``; absent → B·φ = 0 and the law reduces to
thermal Norton). g is increasing and concave with g(0) ≤ 0, so Newton
converges monotonically and the base (σ_eq_trial − 3GΔγ) never goes
negative at the root — the linear term preserves both properties.

The scalar equation is solved by a predictor–corrector split that keeps the
exact consistent tangent without symbolic nesting (a fully unrolled symbolic
Newton makes the AD Jacobian grow combinatorially in FFCx):

* a DG0 *predictor* field Δγ₀ holds the exact root at the cell midpoint,
  computed cell-wise by a vectorised numpy Newton at every staggered iterate
  u_k (cheap, warm-started), together with the flow direction N₀;
* the UFL expression is the linearisation of the return about u_k,
  ``Δε_cr(u) = Δγ₀N₀ + ∂(ΔγN)/∂ε : (ε(u) − ε(u_k))`` (``creep_increment``).

At staggered convergence u = u_k, the correction vanishes and Δε_cr is the
exact root, constant in each cell like the state it is added to. The
linearisation supplies the Newton tangent, so the staggered loop converges
like a Newton iteration on the creep nonlinearity. The global problem stays on
the displacement space alone.

The accumulated ε_cr lives on a DG0 tensor space per creeping material and is
advanced once per converged time step (mirroring ``update_plastic_history``).
It is deviatoric by construction (radial-return direction), so creep is
volume-preserving.

Time hardening (optional, card key ``creep_time_exponent: p``, p > −1): the
thermal term becomes ε̇ = A(T)·σ_eq^n·t^p, with t the time since the start of
the run (s) and A0 in Pa⁻ⁿ s^−(1+p). The time factor is integrated exactly over
the step, so the radial return keeps its form with A·Δt replaced by
A·(t₁^(p+1) − t₀^(p+1))/(p+1); p = −0.5 gives the primary-creep form
ε ∝ √t of out-of-pile laws for irradiated Zircaloy, without the singularity
at t = 0. Time hardening is exact at constant stress and temperature and an
approximation when they vary.

Scope (v1): isotropic Lamé elasticity, Norton law, regimes with 3×3 strain
tensors (axisymmetric / 2d / 3d). Not combinable with damage or plasticity on
the same run — spine.load_materials guards this.
"""

import dolfinx
import numpy as np
import ufl
from mpi4py import MPI

R_GAS = 8.314462618          # (J/(mol·K)) universal gas constant
_SIG_EQ_FLOOR = 1.0          # (Pa) regularisation of σ_eq_trial in the flow direction
_PRED_NEWTON_ITS = 30        # numpy Newton iterations for the predictor (exact root)


class CreepModel:
    def __init__(self):
        print("[CreepModel] initializer")

    # --. predicates / parameters --..

    def creep_active(self, material):
        return material.get("creep", None) is not None

    def _creep_A(self, material, T):
        """Norton prefactor A(T) = A0·exp(−Q/RT). T may be a UFL field or a
        float (mechanical-only runs fall back to the card's T_initial)."""
        A0 = float(material["creep_A0"])
        Q = float(material["creep_Q"])
        if T is None:
            T = float(material.get("T_initial", material.get("T_ref", 293.15)))
        A = A0 * ufl.exp(-Q / (R_GAS * T))
        if "creep_time_exponent" in material:
            A = self._creep_time_const(material) * A
        return A

    def _creep_time_const(self, material):
        """Step-average of t^p (time hardening) as a Constant, so the forms
        stay valid when the step changes."""
        if "_creep_time_const" not in material:
            material["_creep_time_const"] = dolfinx.fem.Constant(
                self.mesh, dolfinx.default_scalar_type(1.0))
        return material["_creep_time_const"]

    def _creep_time_factor(self, material, dt):
        """(t1^(p+1) − t0^(p+1)) / ((p+1)·dt) over the current step: the exact
        mean of t^p. Returns 1 without time hardening; refreshes the Constant."""
        if "creep_time_exponent" not in material or dt <= 0.0:
            return 1.0
        q = float(material["creep_time_exponent"]) + 1.0
        t0 = float(material.get("_creep_time", 0.0))
        m = ((t0 + dt) ** q - t0 ** q) / (q * dt)
        self._creep_time_const(material).value = m
        return m

    def _creep_irr_C(self, material):
        """Irradiation-creep compliance C = B·φ (Pa⁻¹ s⁻¹): the linear-in-stress
        in-pile creep term ε̇_irr = B·φ·σ_eq, with B the irradiation-creep
        coefficient (card ``creep_irr_B``, Pa⁻¹ per n/m²) and φ the fast flux
        (card ``fast_flux``, n/(m²·s)). Zero (term absent) unless both keys are
        on the card."""
        return float(material.get("creep_irr_B", 0.0)) * float(material.get("fast_flux", 0.0))

    # --. the condensed incremental update --..

    def _creep_trial(self, u, material, T):
        """Trial elastic strain (creep frozen at ε_cr^n) and its deviatoric
        stress invariants."""
        eps_cr_n = self._creep_field(material["__label__"])
        eps_star = self.eigenstrain(T, material) if self.applies_eigenstress(material) \
            else 0.0 * ufl.Identity(3)
        eps_el_tr = self.epsilon(u) - eps_star - eps_cr_n
        G = material["G"]
        s_tr = 2.0 * G * ufl.dev(eps_el_tr)
        # Regularised von Mises trial stress: the floor only matters at
        # (numerically) zero stress, where Δγ → 0 anyway.
        sig_eq_tr = ufl.sqrt(1.5 * ufl.inner(s_tr, s_tr) + _SIG_EQ_FLOOR**2)
        return eps_el_tr, s_tr, sig_eq_tr

    def creep_increment(self, u, material, T, dt):
        """Δε_cr(u), the implicit creep-strain increment as a UFL tensor.

        The creep state is one value per cell, so the increment has to be a
        cell-wise constant too: it is the exact radial return at the cell
        midpoint, Δγ₀·N₀, held in DG0 Functions that ``update_creep_predictor``
        refreshes at every staggered iterate u_k. The dependence on u is kept
        through the consistent linearisation of the return about u_k,

            Δε_cr(u) = Δγ₀ N₀ + κ₀ (N₀:Δs) N₀ + (Δγ₀/σ₀)·(3/2 Δs − (N₀:Δs) N₀),
            Δs = 2G dev(ε(u) − ε(u_k)),   κ₀ = c/(1 + 3G c),  c = ∂(Δt·ε̇)/∂σ_eq,

        which gives the Newton tangent and vanishes at staggered convergence
        (u = u_k), where Δε_cr is exactly cell-wise constant.

        Evaluating the return at every quadrature point instead (with a
        cell-wise predictor) is inconsistent wherever the strain varies inside a
        cell, e.g. the hoop strain u_r/r of the axisymmetric regime: the mismatch
        grows with the accumulated creep strain and breaks the staggered
        convergence once ε_cr is tens of times the elastic strain."""
        name = material["__label__"]
        dg0 = self._creep_predictor(name)
        N0, _, _ = self._creep_aux(name)
        return dg0 * N0 + self._creep_increment_correction(u, material)

    def _creep_increment_correction(self, u, material):
        """Linearised change of Δε_cr for a displacement u away from u_k; zero at
        staggered convergence."""
        name = material["__label__"]
        G = material["G"]
        dg0 = self._creep_predictor(name)
        N0, kappa0, sig0 = self._creep_aux(name)
        ds = 2.0 * G * ufl.dev(self.epsilon(u) - self.epsilon(self._creep_u_ref()))
        Nds = ufl.inner(N0, ds)
        return kappa0 * Nds * N0 + dg0 / sig0 * (1.5 * ds - Nds * N0)

    def creep_stress_parts(self, u, material, T):
        """The condensed stress for the weak form, in two parts to be integrated
        with different rules:

        * σ_trial(u) − 2G·Δγ₀N₀, with the full rule (Δγ₀N₀ is constant in a cell);
        * 2G·(linearised correction), to be subtracted with the one-point rule
          (``creep_dx``): the return is known at the cell midpoint only, so its
          linearisation must act on the midpoint strain. Sampled at every
          quadrature point it would soften the strain modes that vary inside a
          cell, which the cell-wise creep does not follow, and the staggered loop
          diverges on those modes when the creep increment is large.

        The second part vanishes at convergence, so the one-point rule does not
        touch the converged solution."""
        name = material["__label__"]
        eps_el_tr, _, _ = self._creep_trial(u, material, T)
        lmbda, G = material["lmbda"], material["G"]
        dg0 = self._creep_predictor(name)
        N0, _, _ = self._creep_aux(name)
        eps_el = eps_el_tr - dg0 * N0
        sigma_main = lmbda * ufl.tr(eps_el) * ufl.Identity(3) + 2.0 * G * eps_el
        return sigma_main, 2.0 * G * self._creep_increment_correction(u, material)

    @staticmethod
    def creep_dx(dx):
        """One-point (cell midpoint) version of a volume measure."""
        return dx(metadata={"quadrature_degree": 1})

    def creep_stress(self, u, material, T, dt):
        """Condensed stress σ = ℂ:(ε(u) − ε* − ε_cr^n − Δε_cr(u)). The
        eigenstrain ε* is inside, so the solver must not add a separate
        eigenstress term for a creeping material."""
        eps_el_tr, _, _ = self._creep_trial(u, material, T)
        eps_el = eps_el_tr - self.creep_increment(u, material, T, dt)
        lmbda, G = material["lmbda"], material["G"]
        return lmbda * ufl.tr(eps_el) * ufl.Identity(3) + 2.0 * G * eps_el

    def creep_output_stress(self, u, material, T):
        """End-of-step stress for results/output, σ = ℂ:(ε(u) − ε* − ε_cr),
        with the *updated* ε_cr (``update_creep_state`` has already absorbed
        the step increment). Returns (σ, ε_el) so the elastic energy density
        can be built consistently."""
        eps_star = self.eigenstrain(T, material) if self.applies_eigenstress(material) \
            else 0.0 * ufl.Identity(3)
        eps_el = self.epsilon(u) - eps_star - self._creep_field(material["__label__"])
        lmbda, G = material["lmbda"], material["G"]
        sigma = lmbda * ufl.tr(eps_el) * ufl.Identity(3) + 2.0 * G * eps_el
        return sigma, eps_el

    # --. state management --..

    def _creep_field(self, name):
        """Accumulated creep strain ε_cr of material ``name`` — a DG0 tensor
        Function, allocated lazily and zero-initialised."""
        if not hasattr(self, "eps_cr"):
            self.eps_cr = {}
        if name not in self.eps_cr:
            V = dolfinx.fem.functionspace(self.mesh, ("DG", 0, (3, 3)))
            self.eps_cr[name] = dolfinx.fem.Function(V, name=f"CreepStrain_{name}")
        return self.eps_cr[name]

    def _creep_predictor(self, name):
        """Equivalent creep-strain increment predictor Δγ₀ of material
        ``name`` — a DG0 scalar Function holding the exact radial-return root,
        maintained by :meth:`update_creep_predictor`."""
        if not hasattr(self, "_dgamma0"):
            self._dgamma0 = {}
        if name not in self._dgamma0:
            V = dolfinx.fem.functionspace(self.mesh, ("DG", 0))
            self._dgamma0[name] = dolfinx.fem.Function(V, name=f"CreepDGamma0_{name}")
        return self._dgamma0[name]

    def _creep_aux(self, name):
        """DG0 companions of the predictor at the cell midpoint: flow direction
        N₀ = 3/2 s_trial/σ_eq_trial, tangent factor κ₀ and σ_eq_trial."""
        if not hasattr(self, "_creep_aux_fields"):
            self._creep_aux_fields = {}
        if name not in self._creep_aux_fields:
            Vt = dolfinx.fem.functionspace(self.mesh, ("DG", 0, (3, 3)))
            Vs = dolfinx.fem.functionspace(self.mesh, ("DG", 0))
            sig0 = dolfinx.fem.Function(Vs, name=f"CreepSigEq0_{name}")
            sig0.x.array[:] = 1.0   # never divided by zero outside the material
            self._creep_aux_fields[name] = (
                dolfinx.fem.Function(Vt, name=f"CreepN0_{name}"),
                dolfinx.fem.Function(Vs, name=f"CreepKappa0_{name}"),
                sig0,
            )
        return self._creep_aux_fields[name]

    def _creep_u_ref(self):
        """Displacement iterate u_k at which the cell-wise return was last
        evaluated (copy held by the creep model)."""
        if not hasattr(self, "_creep_u_k"):
            self._creep_u_k = dolfinx.fem.Function(self.V_m, name="CreepURef")
        return self._creep_u_k

    def update_creep_predictor(self, u, T):
        """Refresh the predictor Δγ₀ to the exact root of the radial-return
        equation at the current displacement iterate — a vectorised, warm-
        started numpy Newton per cell. Called before every mechanical solve;
        the staggered loop drives (u, Δγ₀) to joint consistency, and the
        returned max relative predictor change feeds the staggered convergence
        test, which ``|Δu|`` alone does not cover."""
        dt = getattr(self, "dt", 0.0)
        max_change = 0.0
        u_k = self._creep_u_ref()
        u_k.x.array[:] = u.x.array
        u_k.x.scatter_forward()
        for name, material in self.materials.items():
            if not self.creep_active(material):
                continue
            pred = self._creep_predictor(name)
            cells = self.cell_tags.find(self.label_map[name])
            time_factor = self._creep_time_factor(material, dt)
            if dt <= 0.0:
                pred.x.array[:] = 0.0
                N0, kappa0, _ = self._creep_aux(name)
                N0.x.array[:] = 0.0
                kappa0.x.array[:] = 0.0
                continue

            # σ_eq_trial on the material's cells (DG0 interpolation)
            _, _, sig_eq_tr = self._creep_trial(u, material, T)
            tmp = dolfinx.fem.Function(pred.function_space)
            expr = dolfinx.fem.Expression(
                sig_eq_tr, pred.function_space.element.interpolation_points
            )
            tmp.interpolate(expr, cells0=cells)
            sig = tmp.x.array[cells]

            # With creep_A0 == 0 or creep_Q == 0, A(T) = A0·exp(-Q/RT) folds to a
            # meshless UFL constant and dolfinx cannot derive the Expression's MPI
            # communicator, so short-circuit to zeros or the constant value instead of
            # interpolating.
            if float(material["creep_A0"]) == 0.0 or float(material["creep_Q"]) == 0.0:
                A_val = float(material["creep_A0"]) * time_factor
                Adt = dt * np.full_like(sig, A_val)
            else:
                Texpr = dolfinx.fem.Expression(
                    ufl.as_ufl(self._creep_A(material, T)),
                    pred.function_space.element.interpolation_points,
                )
                tmp.interpolate(Texpr, cells0=cells)
                Adt = dt * tmp.x.array[cells]

            G = float(getattr(material["G"], "value", material["G"]))
            n = float(material["creep_n"])
            Cdt = dt * self._creep_irr_C(material)

            # Warm-started Newton on g(x) = x − Adt·(σ − 3Gx)^n − Cdt·(σ − 3Gx),
            # clamped to the admissible interval [0, σ/3G). The irradiation term
            # is linear in the base, so g stays increasing and concave.
            x_old = pred.x.array[cells].copy()
            x = np.clip(x_old, 0.0, sig / (3.0 * G) * (1 - 1e-12))
            for _ in range(_PRED_NEWTON_ITS):
                base = np.maximum(sig - 3.0 * G * x, 0.0)
                g = x - Adt * base**n - Cdt * base
                gp = 1.0 + 3.0 * G * (n * Adt * np.maximum(base, 1.0) ** (n - 1.0) + Cdt)
                x = np.clip(x - g / gp, 0.0, sig / (3.0 * G) * (1 - 1e-12))
            # Convergence check on the fixed-iteration Newton: a high Norton
            # exponent with Δt·A·σⁿ ≫ σ/3G needs more than _PRED_NEWTON_ITS
            # contractions.
            base = np.maximum(sig - 3.0 * G * x, 0.0)
            g_res = x - Adt * base**n - Cdt * base
            res_scale = np.maximum(np.abs(x), 1e-30)
            worst = float(np.max(np.abs(g_res) / res_scale)) if x.size else 0.0
            if worst > 1e-8:
                print(f"  [WARNING] creep predictor Newton for '{name}' not "
                      f"fully converged (max rel residual {worst:.2e}); "
                      "consider smaller dt.")
            pred.x.array[cells] = x
            pred.x.scatter_forward()

            # Midpoint flow direction and tangent factor for the linearised return.
            N0, kappa0, sig0 = self._creep_aux(name)
            _, s_tr, sig_eq_tr_ufl = self._creep_trial(u, material, T)
            N_expr = dolfinx.fem.Expression(
                1.5 * s_tr / sig_eq_tr_ufl, N0.function_space.element.interpolation_points
            )
            N0.interpolate(N_expr, cells0=cells)
            N0.x.scatter_forward()
            c = n * Adt * np.maximum(base, 1.0) ** (n - 1.0) + Cdt
            kappa0.x.array[cells] = c / (1.0 + 3.0 * G * c)
            kappa0.x.scatter_forward()
            sig0.x.array[cells] = sig
            sig0.x.scatter_forward()

            if x.size:
                scale = max(float(np.abs(x).max()), 1e-30)
                change = float(np.abs(x - x_old).max()) / scale
                max_change = max(max_change, change)
        # The predictor change gates the staggered convergence test: all ranks
        # must agree on it, or one rank can exit solve_staggered while another
        # re-enters a collective solve (deadlock).
        if dt > 0.0 and self.mesh.comm.size > 1:
            max_change = self.mesh.comm.allreduce(max_change, op=MPI.MAX)
        return max_change

    def update_creep_state(self, u, T):
        """Advance ε_cr ← ε_cr + Δε_cr(u_converged) once per converged time
        step, per creeping material, on that material's cells only."""
        dt = getattr(self, "dt", 0.0)
        if dt <= 0.0:
            return
        # Predictor at the *converged* displacement, so the interpolated
        # increment below is the exact root.
        self.update_creep_predictor(u, T)
        for name, material in self.materials.items():
            if not self.creep_active(material):
                continue
            eps_cr = self._creep_field(name)
            delta = dolfinx.fem.Function(eps_cr.function_space)
            expr = dolfinx.fem.Expression(
                self.creep_increment(u, material, T, dt),
                eps_cr.function_space.element.interpolation_points,
            )
            cells = self.cell_tags.find(self.label_map[name])
            delta.interpolate(expr, cells0=cells)
            eps_cr.x.array[:] += delta.x.array
            eps_cr.x.scatter_forward()

            # Equivalent accumulated creep strain (diagnostic)
            arr = eps_cr.x.array.reshape(-1, 9)[cells]
            eq = np.sqrt(2.0 / 3.0 * np.sum(arr * arr, axis=1))
            if eq.size:
                print(f"  [creep] {name}: max equivalent creep strain = {eq.max():.4e}")
            if "creep_time_exponent" in material:
                material["_creep_time"] = float(material.get("_creep_time", 0.0)) + dt
