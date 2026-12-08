# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---


import dolfinx
import dolfinx.fem.petsc
import numpy as np
import ufl
from mpi4py import MPI

from z3st.core.solver import anderson_mix


class DamageModel:
    def __init__(self):
        print("DamageModel initializer")

        # --. Damage model options --..
        self.dmg_cfg = self.input_file.get("damage", {})
        if not self.dmg_cfg:
            raise ValueError("'damage' entry missing in input.yaml (but damage model is enabled).")

        # Default linear-solver backend; user can override in input.yaml.
        # Set after the missing-block check above.
        self.dmg_cfg.setdefault("linear_solver", "iterative_hypre")

        # Validate damage type up-front: only these two spellings trigger the
        # Gc<->sigma_c auto-conversion in spine.py::load_materials.
        dmg_type = self.dmg_cfg.get("type")
        if dmg_type not in ("AT1", "AT2"):
            raise ValueError(
                f"damage.type must be 'AT1' or 'AT2'; got {dmg_type!r}. "
                f"Set damage.type in input.yaml accordingly."
            )

        print("Options loaded from input.yaml:")
        for key, value in self.dmg_cfg.items():
            print(f"  {key:<20}: {value}")

        self.dirichlet_damage = {}

    @staticmethod
    def degradation_function(D, K=1e-6):
        """
        Stress degradation function g_d(D) = (1-D)**2 + K

        :param D: scalar field variable. D=0 corresponds to the undamaged state, D=1 to the fully damaged state.
        :param K: numerical regularization parameter
        """
        return (1 - D) ** 2 + K

    def _thermal_eigenstrain(self, dim, material, T):
        """Return the thermal eigenstrain tensor used in the damage driver.

        Returns None if T is missing or the material has no thermal-expansion
        properties. The damage driving force must be evaluated on the
        elastic (mechanical) strain eps_el = eps(u) - eth, not on the total
        strain eps(u). Otherwise uniform thermal expansion in the bulk
        produces a spurious psi_pos that drives damage everywhere.

        Regime-dependent z-component handling:

        - In 3D and axisymmetric, every diagonal strain component is
          dynamic (computed from u). The full isotropic eigenstrain
          alpha*(T-T_ref)*I is correct.

        - In 2D Cartesian plane strain (regime: 2d in z3st), eps_zz is
          forced to 0 by the geometric constraint. Subtracting a non-zero
          eth_zz = alpha*(T-T_ref) would create eps_el_zz = -alpha*(T-T_ref),
          whose deviatoric component injects a spurious psi_pos
          (= (2/3) * G * alpha^2 * dT^2) throughout the bulk -- about
          3.0 MJ/m^3 for UO2 at dT = 760 K, which sits above the AT1 threshold
          psi_c = sigma_c^2/(2E) = 2.4 MJ/m^3 at sigma_c = 1 GPa and
          E = 205 GPa, so the artifact alone would nucleate damage in the bulk.
          This is a 2D-approximation artifact (the
          uniform sigma_zz from blocked z-thermal-expansion is a real
          stress in an infinite cylinder but cannot drive radial cracks).
          We therefore zero out the z-component of eth in plane strain.

        """
        if T is None or "alpha" not in material or "T_ref" not in material:
            return None
        factor = material["alpha"] * (T - material["T_ref"])

        regime = str(getattr(self, "regime", "3d")).lower()
        if regime == "2d" and dim == 3:
            # Eigenstrain active in the in-plane components only.
            I_inplane = ufl.as_tensor([
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0],
            ])
            return factor * I_inplane

        return factor * ufl.Identity(dim)

    def crack_driving_force(self, u, material, T=None):
        """
        Compute the driving force H stored in self.H for the active damage model.

        AT2: H = (2*lc/Gc) * psi_pos     (dimensionless, normalized form)
        AT1: H = psi_pos                 (physical energy density, J/m^3)

        If T is provided, the elastic strain (total strain minus thermal
        eigenstrain) is used in the split, so thermal expansion does not
        appear as a damage driver.
        """

        lc = float(self.dmg_cfg["lc"])
        Gc = material["Gc"]
        damage_type = self.dmg_cfg["type"]

        psi_pos, _ = self.psi_split(u, material, T=T)

        if damage_type == "AT2":
            return (2.0 * lc / Gc) * psi_pos
        elif damage_type == "AT1":
            return psi_pos
        else:
            raise ValueError(
                f"Unknown damage type '{damage_type}'; expected 'AT1' or 'AT2'. "
                f"Set damage.type in input.yaml accordingly."
            )

    def psi_miehe_spectral(self, u, material, T=None):
        """
        Miehe spectral split of the elastic strain energy density.

        Returns the tuple (psi_pos, psi_neg) with::

            psi_pos = (lambda/2) <tr eps_el>_+^2 + mu * sum_i <eps_el_i>_+^2
            psi_neg = (lambda/2) <tr eps_el>_-^2 + mu * sum_i <eps_el_i>_-^2

        where <.>_+ and <.>_- are the positive and negative parts and
        eps_el = eps(u) - alpha*(T - T_ref)*I is the elastic (mechanical)
        strain (the total strain when T is None or thermal props are absent).
        """

        lmbda = material["lmbda"]
        mu = material["G"]

        eps = self.epsilon(u)
        dim = eps.ufl_shape[0]
        tol = 1.0e-16

        # Subtract thermal eigenstrain so the split sees the elastic strain only.
        eth = self._thermal_eigenstrain(dim, material, T)
        if eth is not None:
            eps = eps - eth

        if dim == 2:
            eps_xx = eps[0, 0]
            eps_yy = eps[1, 1]
            eps_xy = eps[0, 1]

            tr_eps = eps_xx + eps_yy

            R = ufl.sqrt(((eps_xx - eps_yy) / 2.0)**2 + eps_xy**2 + tol)

            eig1 = tr_eps / 2.0 + R
            eig2 = tr_eps / 2.0 - R

            eig1_pos = 0.5 * (eig1 + abs(eig1))
            eig2_pos = 0.5 * (eig2 + abs(eig2))
            eig1_neg = 0.5 * (eig1 - abs(eig1))
            eig2_neg = 0.5 * (eig2 - abs(eig2))

            tr_eps_pos = 0.5 * (tr_eps + abs(tr_eps))
            tr_eps_neg = 0.5 * (tr_eps - abs(tr_eps))

            psi_pos = (0.5 * lmbda * tr_eps_pos**2) + (mu * (eig1_pos**2 + eig2_pos**2))
            psi_neg = (0.5 * lmbda * tr_eps_neg**2) + (mu * (eig1_neg**2 + eig2_neg**2))

        else:
            # 3D: Cardano's formula for eigenvalues of symmetric 3x3 tensor
            e00 = eps[0, 0]; e11 = eps[1, 1]; e22 = eps[2, 2]
            e01 = eps[0, 1]; e02 = eps[0, 2]; e12 = eps[1, 2]

            tr_eps = e00 + e11 + e22

            # Invariants of eps
            I1 = tr_eps
            I2 = (e00*e11 + e11*e22 + e00*e22
                   - e01**2 - e02**2 - e12**2)
            I3 = (e00*(e11*e22 - e12**2)
                   - e01*(e01*e22 - e12*e02)
                   + e02*(e01*e12 - e11*e02))

            # Deviatoric invariants for Cardano
            p = (I1**2 - 3.0*I2) / 9.0
            q = (2.0*I1**3 - 9.0*I1*I2 + 27.0*I3) / 54.0

            s = ufl.sqrt(p + tol)

            # cos(theta) = q / s^3, clamped
            arg = q / (s**3 + tol)
            # Smooth clamp via conditional
            arg_c = ufl.conditional(ufl.gt(arg, 1.0 - tol), 1.0 - tol,
                     ufl.conditional(ufl.lt(arg, -1.0 + tol), -1.0 + tol, arg))
            theta = ufl.acos(arg_c) / 3.0

            eig1 = I1 / 3.0 + 2.0 * s * ufl.cos(theta)
            eig2 = I1 / 3.0 + 2.0 * s * ufl.cos(theta - 2.0 * ufl.pi / 3.0)
            eig3 = I1 / 3.0 + 2.0 * s * ufl.cos(theta + 2.0 * ufl.pi / 3.0)

            eig1_pos = 0.5 * (eig1 + abs(eig1))
            eig2_pos = 0.5 * (eig2 + abs(eig2))
            eig3_pos = 0.5 * (eig3 + abs(eig3))
            eig1_neg = 0.5 * (eig1 - abs(eig1))
            eig2_neg = 0.5 * (eig2 - abs(eig2))
            eig3_neg = 0.5 * (eig3 - abs(eig3))

            tr_eps_pos = 0.5 * (tr_eps + abs(tr_eps))
            tr_eps_neg = 0.5 * (tr_eps - abs(tr_eps))

            psi_pos = (0.5 * lmbda * tr_eps_pos**2) + (mu * (eig1_pos**2 + eig2_pos**2 + eig3_pos**2))
            psi_neg = (0.5 * lmbda * tr_eps_neg**2) + (mu * (eig1_neg**2 + eig2_neg**2 + eig3_neg**2))

        return psi_pos, psi_neg

    def psi_amor_split(self, u, material, T=None):
        """
        Amor (volumetric/deviatoric) split of the elastic strain energy density.

        Returns (psi_pos, psi_neg) with::

            psi_pos = (K_n/2) <tr eps_el>_+^2 + mu * dev(eps_el):dev(eps_el)
            psi_neg = (K_n/2) <tr eps_el>_-^2

        where eps_el = eps(u) - alpha*(T - T_ref)*I is the elastic strain
        (total strain when T is None) and K_n = lambda + 2*mu/n is Amor's
        n-dimensional bulk modulus (Amor, Marigo & Maurini 2009), with n the
        strain-tensor dimension. With K_n the split is an exact orthogonal
        decomposition, psi_pos + psi_neg = psi_el.
        """
        lam = material["lmbda"]
        G = material["G"]
        eps = self.epsilon(u)
        dim = eps.ufl_shape[0]

        # Subtract thermal eigenstrain so the split sees the elastic strain only.
        eth = self._thermal_eigenstrain(dim, material, T)
        if eth is not None:
            eps = eps - eth

        k_n = lam + 2.0 * G / dim

        tr_eps = ufl.tr(eps)
        tr_eps_pos = 0.5 * (tr_eps + abs(tr_eps))
        tr_eps_neg = 0.5 * (tr_eps - abs(tr_eps))

        psi_pos = 0.5 * k_n * tr_eps_pos**2 + G * ufl.inner(ufl.dev(eps), ufl.dev(eps))
        psi_neg = 0.5 * k_n * tr_eps_neg**2

        return psi_pos, psi_neg

    def psi_star_convex(self, u, material, T=None):
        """
        Star-convex energy split (Vicentini, Zolesi, Carrara, Maurini, De
        Lorenzis 2024 — Int. J. Fract. 247:291-317, Eqs. (38)-(39)).

        A one-parameter generalisation of the Amor volumetric/deviatoric
        split::

            psi_pos = G |dev(eps_el)|^2
                      + (K_n/2) [<tr eps_el>_+^2 - gamma_star <tr eps_el>_-^2]
            psi_neg = (1 + gamma_star) (K_n/2) <tr eps_el>_-^2

        gamma_star >= -1 controls the compressive-vs-tensile critical-stress
        asymmetry. gamma_star = 0 recovers the Amor split; gamma_star > 0
        raises compressive strength relative to tensile and introduces a
        strain-space asymptote below which compressive loading cannot grow
        damage further (Vicentini et al. 2024 Fig. 7).

        Per Vicentini et al. 2024 Table 2, the star-convex model satisfies
        all five criteria for an ideal multi-axial energy decomposition;
        Amor and Miehe spectral do not achieve full flexibility.

        gamma_star is read from ``self.dmg_cfg["gamma_star"]`` (the
        ``damage:`` block of input.yaml) and defaults to 0.0 (reduces to
        Amor). It is a model parameter, not a material property: the
        energy-split machinery is shared across every material.

        Uses Amor's n-dimensional bulk modulus ``K_n = lambda + 2*mu/n`` (as in
        Vicentini et al. 2024, who write kappa); ``gamma_star = 0`` recovers
        ``psi_amor_split`` exactly, which uses the same modulus.
        """
        lam = material["lmbda"]
        G = material["G"]
        gamma_star = float(self.dmg_cfg.get("gamma_star", 0.0))

        eps = self.epsilon(u)
        dim = eps.ufl_shape[0]

        eth = self._thermal_eigenstrain(dim, material, T)
        if eth is not None:
            eps = eps - eth

        k_n = lam + 2.0 * G / dim

        tr_eps = ufl.tr(eps)
        tr_eps_pos = 0.5 * (tr_eps + abs(tr_eps))
        tr_eps_neg = 0.5 * (tr_eps - abs(tr_eps))

        psi_pos = (
            G * ufl.inner(ufl.dev(eps), ufl.dev(eps))
            + 0.5 * k_n * (tr_eps_pos**2 - gamma_star * tr_eps_neg**2)
        )
        psi_neg = (1.0 + gamma_star) * 0.5 * k_n * tr_eps_neg**2

        return psi_pos, psi_neg

    def psi_rankine(self, u, material, T=None):
        """
        Principal-stress (Rankine) crack driving force (Wu 2017, J. Mech.
        Phys. Solids 103:72-99; Lorentz 2017)::

            psi_pos = <sigma_bar_1>_+^2 / (2 E)
            psi_neg = <sigma_bar_1>_-^2 / (2 E)

        with sigma_bar_1 the largest principal value of the undamaged
        (effective) stress sigma_bar = C : (eps(u) - eps*), eps* the full
        eigenstrain of :meth:`eigenstrain`. With AT1 and
        Gc = (8/3) lc sigma_c^2 / E, damage starts where sigma_bar_1 = sigma_c:
        the Galileo-Rankine criterion. A point where every principal stress is
        compressive cannot be damaged, whatever its deviatoric strain.

        In regime "2d" (plane strain) only the in-plane principal stresses are
        used: sigma_zz there carries the -E alpha (T - T_ref) of the blocked
        axial expansion, which a pellet with free ends does not have, while
        the in-plane stresses are the same for plane strain and free ends.

        psi_neg is nonzero only where all principal stresses are compressive,
        where psi_pos is already zero: the hybrid constraint changes nothing.
        """
        lam = material["lmbda"]
        G = material["G"]
        E = material["E"]

        eps = self.epsilon(u)
        dim = eps.ufl_shape[0]
        eps_el = eps - self.eigenstrain(T, material)
        sig = lam * ufl.tr(eps_el) * ufl.Identity(dim) + 2.0 * G * eps_el
        tol = 1.0e-16

        regime = str(getattr(self, "regime", "3d")).lower()
        if regime == "2d" or dim == 2:
            sxx, syy, sxy = sig[0, 0], sig[1, 1], sig[0, 1]
            s1 = 0.5 * (sxx + syy) + ufl.sqrt((0.5 * (sxx - syy)) ** 2 + sxy**2 + tol)
        else:
            s00, s11, s22 = sig[0, 0], sig[1, 1], sig[2, 2]
            s01, s02, s12 = sig[0, 1], sig[0, 2], sig[1, 2]
            I1 = s00 + s11 + s22
            I2 = s00 * s11 + s11 * s22 + s00 * s22 - s01**2 - s02**2 - s12**2
            I3 = (s00 * (s11 * s22 - s12**2)
                  - s01 * (s01 * s22 - s12 * s02)
                  + s02 * (s01 * s12 - s11 * s02))
            p = (I1**2 - 3.0 * I2) / 9.0
            q = (2.0 * I1**3 - 9.0 * I1 * I2 + 27.0 * I3) / 54.0
            s = ufl.sqrt(p + tol)
            arg = q / (s**3 + tol)
            arg_c = ufl.conditional(ufl.gt(arg, 1.0 - tol), 1.0 - tol,
                     ufl.conditional(ufl.lt(arg, -1.0 + tol), -1.0 + tol, arg))
            s1 = I1 / 3.0 + 2.0 * s * ufl.cos(ufl.acos(arg_c) / 3.0)

        s1_pos = 0.5 * (s1 + abs(s1))
        psi_pos = s1_pos**2 / (2.0 * E)
        s1_neg = 0.5 * (s1 - abs(s1))
        psi_neg = s1_neg**2 / (2.0 * E)
        return psi_pos, psi_neg

    def psi_split(self, u, material, T=None):
        """
        Dispatch to the elastic energy split.

        Selection priority:
          1. ``damage.split: amor | miehe | star_convex | rankine`` in input.yaml
             (explicit override).
          2. Default (no ``split`` key): AT2 -> Miehe spectral, AT1 -> Amor
             volumetric/deviatoric.

        Returns (psi_pos, psi_neg) in physical units (J/m^3).

        T (optional): the current temperature field. When provided, the split
        is evaluated on the elastic (mechanical) strain so thermal expansion
        does not contribute spuriously.
        """
        split_choice = self.dmg_cfg.get("split")

        if split_choice is None:
            # Default: split inferred from damage type.
            damage_type = self.dmg_cfg["type"]
            if damage_type == "AT2":
                return self.psi_miehe_spectral(u, material, T=T)
            elif damage_type == "AT1":
                return self.psi_amor_split(u, material, T=T)
            else:
                raise ValueError(f"Unknown damage type '{damage_type}'")

        split_choice = str(split_choice).lower()
        if split_choice == "amor":
            return self.psi_amor_split(u, material, T=T)
        elif split_choice == "miehe":
            return self.psi_miehe_spectral(u, material, T=T)
        elif split_choice == "star_convex":
            return self.psi_star_convex(u, material, T=T)
        elif split_choice == "rankine":
            return self.psi_rankine(u, material, T=T)
        else:
            raise ValueError(
                f"Unknown damage.split '{split_choice}'; expected "
                f"'amor', 'miehe', 'star_convex' or 'rankine'."
            )

    def update_history(self, u, T=None):
        """
        Vectorized update of the crack driving force history field self.H.

        AT2 enforces irreversibility:  H_{n+1} = max(H_n, H_new).
        AT1 stores the current value (irreversibility is enforced on D itself).

        Hybrid (Ambati et al. 2015) constraint:
            if dmg_cfg["hybrid_constraint"] is True (default), then in cells where
            psi_neg > psi_pos the new contribution to H is set to zero, so the
            damage field cannot grow in compression-dominated regions. For
            monotonic loads (e.g. thermal shock) this matches Eq. (27c) of the
            paper. It is conservative under unloading: it suppresses crack
            re-opening rather than enforcing pointwise crack closure.
        """

        Q = self.Q_H
        H_new_array = np.zeros_like(self.H.x.array)

        use_hybrid_constraint = self.dmg_cfg.get("hybrid_constraint", True)

        psi_pos_fn = dolfinx.fem.Function(Q) if use_hybrid_constraint else None
        psi_neg_fn = dolfinx.fem.Function(Q) if use_hybrid_constraint else None
        tmp_func = dolfinx.fem.Function(Q)

        for label, material in self.materials.items():
            tag = self.label_map[label]

            entities = self.cell_tags.find(tag)
            if len(entities) == 0:
                continue

            H_expr = self.crack_driving_force(u, material, T=T)
            expr = dolfinx.fem.Expression(H_expr, Q.element.interpolation_points)
            tmp_func.interpolate(expr, entities)

            dofs = dolfinx.fem.locate_dofs_topological(Q, self.mesh.topology.dim, entities)
            H_new_array[dofs] = tmp_func.x.array[dofs]

            if use_hybrid_constraint:
                psi_pos_expr, psi_neg_expr = self.psi_split(u, material, T=T)

                expr_pos = dolfinx.fem.Expression(psi_pos_expr, Q.element.interpolation_points)
                expr_neg = dolfinx.fem.Expression(psi_neg_expr, Q.element.interpolation_points)

                psi_pos_fn.interpolate(expr_pos, entities)
                psi_neg_fn.interpolate(expr_neg, entities)

                # Cells where the negative-energy part dominates: suppress damage growth.
                local_dofs = dofs
                neg_mask = psi_neg_fn.x.array[local_dofs] > psi_pos_fn.x.array[local_dofs]
                H_new_array[local_dofs[neg_mask]] = 0.0

        damage_type = self.dmg_cfg["type"]

        if damage_type == "AT1":
            self.H.x.array[:] = H_new_array
        elif damage_type == "AT2":
            # Ratchet against the last converged step's history (anchor
            # captured by solve_staggered at step start), not against the
            # running iterate.
            H_floor = getattr(self, "_H_step_start", None)
            if H_floor is None:
                H_floor = self.H.x.array
            self.H.x.array[:] = np.maximum(H_floor, H_new_array)

        self.H.x.scatter_forward()

    def compute_energy_balance(self, u):
        """
        Compute total elastic and fracture energies for the conservation diagnostic.

        Surface (fracture) energy density::

            AT2:  gamma = (Gc/2) * (D^2/lc + lc * |grad D|^2)
            AT1:  gamma = (3*Gc/8) * (D/lc + lc * |grad D|^2)

        Both integrals use the regime-dependent integration weight
        (`self.weight = 2*pi*r` for axisymmetric, 1 otherwise) so that the
        reported energies are true volume integrals and not per-(r,z)-area
        proxies. Without this factor, an axisymmetric run reports energies
        that are off by ~pi*R compared to the real 3D-volume value.

        The elastic-energy density is evaluated on the elastic strain
        (eps(u) - alpha*(T - T_ref)*I), so uniform thermal expansion in the
        bulk does not produce a spurious E_el offset.
        """
        E_el = 0.0
        E_frac = 0.0
        damage_type = self.dmg_cfg["type"]
        lc = self.dmg_cfg.get("lc")

        # Integration weight: 2*pi*r for axisymmetric, 1 elsewhere.
        # _build_measures sets self.weight when solve_staggered runs; fall
        # back to 1.0 if compute_energy_balance is called before any solve.
        w = getattr(self, "weight", 1.0)

        grad_D2 = ufl.dot(ufl.grad(self.D), ufl.grad(self.D))

        T_field = getattr(self, "T", None)

        for label, mat in self.materials.items():
            tag = self.label_map[label]
            dx = self.dx_tags[tag]

            # 1. Elastic energy (degraded by damage), evaluated on eps_el.
            E_el += dolfinx.fem.assemble_scalar(
                dolfinx.fem.form(self.elastic_energy_density(u, mat, T=T_field) * w * dx)
            )

            # 2. Fracture energy.
            Gc = mat["Gc"]
            if damage_type == "AT2":
                gamma = (Gc / 2.0) * (self.D**2 / lc + lc * grad_D2)
            elif damage_type == "AT1":
                gamma = (3.0 * Gc / 8.0) * (self.D / lc + lc * grad_D2)
            else:
                raise ValueError(f"Unknown damage type '{damage_type}'")

            E_frac += dolfinx.fem.assemble_scalar(dolfinx.fem.form(gamma * w * dx))

        # assemble_scalar returns per-rank partial sums; reduce so every
        # rank returns the same global value.
        comm = self.mesh.comm
        E_el = comm.allreduce(E_el, op=MPI.SUM)
        E_frac = comm.allreduce(E_frac, op=MPI.SUM)

        return E_el, E_frac

    def set_damage_boundary_conditions(self, V_damage):
            print("\nSetting damage boundary conditions...")
            damage_bcs_defs = self.boundary_conditions.get("damage", {})

            for name in self.materials:
                self.dirichlet_damage[name] = []

            for mat_type, bc_list in damage_bcs_defs.items():
                for bc_info in bc_list:
                    region_name = bc_info.get("region")
                    bc_type = bc_info.get("type")
                    
                    val_d = bc_info.get("value")

                    if region_name is None or bc_type is None or val_d is None:
                        print(f"  [ERROR] Incomplete damage BC definition for '{mat_type}'.")
                        continue

                    region_id = self.label_map.get(region_name)
                    if region_id is None:
                        print(f"  [ERROR] Region '{region_name}' not found in label_map.")
                        continue

                    facets = self.facet_tags.find(region_id)
                    
                    if bc_type == "Dirichlet":
                        d_const = dolfinx.fem.Constant(self.mesh, dolfinx.default_scalar_type(val_d))

                        dofs = dolfinx.fem.locate_dofs_topological(V_damage, self.fdim, facets)

                        bc = dolfinx.fem.dirichletbc(d_const, dofs, V_damage)

                        if mat_type not in self.dirichlet_damage:
                            # A typo'd material key in boundary_conditions.yaml
                            # is skipped, as the other malformed-BC paths are.
                            print(f"  [ERROR] Damage BC block keyed by unknown "
                                  f"material '{mat_type}' — known: "
                                  f"{sorted(self.dirichlet_damage)}. Skipped.")
                            continue
                        self.dirichlet_damage[mat_type].append({
                            "id": region_id,
                            "value": bc,
                            "const": d_const
                        })

                        print(f"  [INFO] Dirichlet damage BC on '{mat_type}' → D = {val_d} at region '{region_name}'")

    # --.. ..- .-.. .-.. --- staggered step --.. ..- .-.. .-.. ---
    # solver.py owns the staggered loop and the services this step calls
    # (get_solver_options, _stagger_residual, _adapt_relax, _bc_objects,
    # _value_at_step, _build_measures, aitken_omega); Spine inherits both.
    def _damage_step(self, D_new, D_old, rtol_dmg, stag_tol_dmg, prev_res_D):

        D_old.x.array[:] = D_new.x.array
        
        w = self.weight
        
        lc = float(self.dmg_cfg["lc"])
        damage_type = self.dmg_cfg["type"]

        print(f"\n[INFO] Assembling damage ({damage_type}) problem...")

        u_d, v_d = ufl.TrialFunction(self.V_d), ufl.TestFunction(self.V_d)
        a_d, L_d = 0, 0

        bcs_d = []
        for mat_name in self.materials:
            for bc_entry in self.dirichlet_damage.get(mat_name, []):
                bcs_d.append(bc_entry["value"])

        for label, material in self.materials.items():
            print(
                f"Solving damage problem for '{label}' material"
            )

            tag = self.label_map[label]
            dx = self.dx_tags[tag]
            if self.H_qdeg is not None:
                # H lives at the points of this rule: integrate with the same one.
                dx = dx.reconstruct(metadata={"quadrature_degree": self.H_qdeg})

            missing = [k for k in ("Gc", "sigma_c", "E") if k not in material]
            if missing:
                # Every material in the domain participates in the phase-field
                # problem.
                raise ValueError(
                    f"Damage model is ON but material '{label}' lacks "
                    f"{missing}. Give it sigma_c or Gc on its card (the other "
                    "is derived at load time), or disable damage for this run."
                )
            Gc = material["Gc"]
            sigma_c = material["sigma_c"]
            E = material["E"]

            if damage_type == "AT2":
                
                a_d += w*((self.H + 1.0) * u_d * v_d 
                + lc**2 * ufl.inner(ufl.grad(u_d), ufl.grad(v_d))) * dx
                L_d += w*self.H * v_d * dx

            elif damage_type == "AT1":

                # AT1 surface energy density (Pham-Marigo-Bourdin convention):
                #   E_s = (3*Gc/8) * integral( D/lc + lc * |grad D|^2 ) dx
                # Variation w.r.t. D yields the strong form
                #   -(3*Gc*lc/4) * Laplacian(D) + 2*H*D = 2*H - 3*Gc/(8*lc)
                # The constant -3*Gc/(8*lc) on the RHS produces the sharp
                # AT1 elastic threshold: no damage until 2H > 3*Gc/(8*lc),
                # i.e. sigma > sigma_c.
                #
                # Irreversibility (D_n+1 >= D_n) is enforced after the
                # linear solve via np.maximum(D_new, D_old), a one-sided
                # max-projection rather than a symmetric penalty term.
                #
                # A small Tikhonov shift (diag_shift) stabilises the linear
                # system in cells where H = 0, where the LHS bilinear form
                # reduces to the Laplacian: positive semi-definite with a
                # constant nullspace under natural BCs.
                cw = 8.0 / 3.0
                pref = Gc / cw                       # = 3*Gc/8  (surface density coeff)
                grad_coeff = 2.0 * pref * lc         # = 3*Gc*lc/4 (bilinear form coeff)
                diag_shift = 1.0e-8 * (Gc / lc)

                # Gc and sigma_c may be UFL expressions (when the material's
                # Gc comes from a Python callable on the mesh, e.g.
                # materials/oxide.py::Gc), which {:.2e} cannot format. Scalars
                # printed normally, non-scalars as a type tag.
                Gc_str = f"{Gc:.2e}" if isinstance(Gc, (int, float, np.floating, np.integer)) else f"<{type(Gc).__name__}>"
                sc_str = f"{sigma_c:.2e}" if isinstance(sigma_c, (int, float, np.floating, np.integer)) else f"<{type(sigma_c).__name__}>"
                print(f"  - Material '{label}': AT1 solve. Gc={Gc_str}, sigma_c={sc_str}")

                a_d += w * (2.0 * self.H + diag_shift) * u_d * v_d * dx \
                     + w * grad_coeff * ufl.inner(ufl.grad(u_d), ufl.grad(v_d)) * dx

                L_d += w * (2.0 * self.H - (pref / lc)) * v_d * dx

        petsc_opts_damage = self.get_solver_options(
            physics="damage",
            solver_type=self.dmg_cfg["linear_solver"],
            rtol=rtol_dmg,
        )

        problem_d = dolfinx.fem.petsc.LinearProblem(
            a_d,
            L_d,
            bcs=bcs_d,
            u=D_new,
            petsc_options=petsc_opts_damage,
            petsc_options_prefix="damage_",
        )
        problem_d.solve()
        
        if damage_type == "AT1":
            # Clipping:
            D_new.x.array[:] = np.clip(D_new.x.array, 0.0, 1.0)

        # Irreversibility against the last converged step (anchor captured in
        # solve_staggered), not the previous staggered iterate: D stays
        # retractable within the step, never below its converged history.
        D_floor = getattr(self, "_D_step_start", None)
        if D_floor is None:
            D_floor = D_old.x.array.copy()

        # Convergence on the unrelaxed, projected update, so stag_tol does not
        # scale with relax_D: residual of max(D_solve, D^n) clipped to [0, 1]
        # against D^{k-1}. The relaxed iterate is then built as before.
        D_solve = D_new.x.array.copy()
        D_new.x.array[:] = np.clip(np.maximum(D_solve, D_floor), 0.0, 1.0)
        conv_damage, norm_dD, rel_norm_dD, res_curr = self._stagger_residual(
            D_new, D_old, self.dmg_cfg, stag_tol_dmg, "D")
        # L_inf of the same unrelaxed, projected update (log only).
        res_D_inf = np.linalg.norm(D_new.x.array - D_old.x.array, ord=np.inf)

        # Anderson acceleration (solver_settings.anderson_depth > 0): the
        # combined scheme of Storvik et al., CMAME 381 (2021) 113822, Alg. 3,
        # on the damage iterate (u follows D through the next mechanical
        # solve). Anderson while the residual decreases; relaxation with
        # relax_D once it rises, back to a restarted Anderson after
        # anderson_switch decreasing residuals. The residual is the damage
        # increment norm, where Storvik use the mechanical residual.
        aa = getattr(self, "_aa", None)
        use_aa = False
        if getattr(self, "anderson_depth", 0) > 0 and aa is not None:
            res = aa["res"]
            res.append(norm_dD)
            N = self.anderson_switch
            if aa["relaxing"]:
                if len(res) > N and all(res[-i] < res[-i - 1] for i in range(1, N + 1)):
                    aa["relaxing"] = False
                    aa["G"].clear()
                    aa["F"].clear()
            elif len(res) > 1 and res[-1] > res[-2]:
                aa["relaxing"] = True
            use_aa = not aa["relaxing"]

        if use_aa:
            g = D_new.x.array.copy()
            aa["G"].append(g)
            aa["F"].append(g - D_old.x.array)
            del aa["G"][:-(self.anderson_depth + 1)], aa["F"][:-(self.anderson_depth + 1)]
            if len(aa["G"]) > 1:
                imap = self.V_d.dofmap.index_map
                n_owned = imap.size_local * self.V_d.dofmap.index_map_bs
                D_new.x.array[:] = anderson_mix(aa["G"], aa["F"], self.mesh.comm, n_owned)
                D_new.x.scatter_forward()
            print(f"  [Anderson] depth {len(aa['G']) - 1}")
        else:
            D_new.x.array[:] = self.relax_D * D_solve + (1 - self.relax_D) * D_old.x.array
        D_new.x.array[:] = np.maximum(D_new.x.array, D_floor)
        D_new.x.array[:] = np.clip(D_new.x.array, 0.0, 1.0)

        if self.relax_adaptive:
            prev_res_D = self._adapt_relax("D", res_curr, prev_res_D)

        print(f"  |ΔD|_∞ = {res_D_inf:.3e}")

        return conv_damage, norm_dD, rel_norm_dD, prev_res_D
