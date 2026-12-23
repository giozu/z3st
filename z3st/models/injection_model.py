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
from dolfinx.fem.petsc import assemble_jacobian, assemble_residual
from petsc4py import PETSc


class InjectionModel:
    """Cavities loaded by an injected volume; the pressure is a result.

    Under a prescribed pressure a cracking body has no equilibrium beyond its
    limit load. Prescribing how much the cavities grow follows the response
    past it. In ``boundary_conditions.yaml``, in place of ``traction``::

        - type: Neumann
          region: pore_1
          injection: {volume: [0.0, 1.0e-14], stiffness: 1.0e+20, group: gas}

    ``volume``     volume injected in the group, one value per step (per unit
                   thickness in 2D)
    ``stiffness``  pressure per unit of volume not yet taken up by the cavities
    ``group``      cavities with the same name share one pressure and one
                   volume (default: the region name, i.e. each on its own)

    The energy gains ``k/2 <V_inj - V>_+^2``, with ``V`` the volume gained by
    the closed cavities of the group, hence ``p = k <V_inj - V>_+``. It is
    convex in the displacement, so the alternate minimization stays a descent.
    An equilibrium found this way is also one at the prescribed pressure ``p``;
    ``k`` changes which ones are reachable, not their pressure and volume. A
    fluid of finite compressibility is obtained with its own ``k``.

    With a ``vent`` block a cavity that opens leaves the group together with
    the volume it had gained, so the pressure of the others is continuous.

    Cohesive model only, serial only.
    """

    def parse_injection(self, bc_info, region_name):
        """Validated ``injection`` block of a Neumann BC, or None if absent."""
        inj = bc_info.get("injection")
        if inj is None:
            return None
        if bc_info.get("traction") is not None or bc_info.get("hydrostatic") is not None:
            raise ValueError(f"injection on '{region_name}' excludes 'traction' and 'hydrostatic'.")
        if not self.on.get("cohesive", False):
            raise NotImplementedError("injection is available with the cohesive model only.")
        if self.mesh.comm.size > 1:
            raise NotImplementedError("injection is serial only.")
        volume = inj.get("volume")
        if not isinstance(volume, list) or len(volume) != self.n_steps:
            raise ValueError(f"injection on '{region_name}': 'volume' must list {self.n_steps} values.")
        stiffness = float(inj.get("stiffness", 0.0))
        if stiffness <= 0.0:
            raise ValueError(f"injection on '{region_name}': 'stiffness' must be positive.")
        return {"volume": [float(v) for v in volume], "stiffness": stiffness,
                "group": str(inj.get("group", region_name)), "pressure": 0.0, "lost": 0.0}

    def _injection_groups(self):
        groups = {}
        for bcs in self.traction.values():
            for bc in bcs:
                if bc.get("injection"):
                    groups.setdefault(bc["injection"]["group"], []).append(bc)
        for name, bcs in groups.items():
            first = bcs[0]["injection"]
            if any(bc["injection"][k] != first[k] for bc in bcs for k in ("volume", "stiffness")):
                raise ValueError(f"injection group '{name}': volume and stiffness must be the same.")
        return groups

    def cavity_volume(self, bc):
        """Volume gained by an injected cavity in the current state."""
        return float(bc["injection"]["dV"] @ self._inj_w.x.array)

    def _injection_state(self, bcs):
        """Pressure, stiffness and dV/dw of the closed cavities of a group."""
        closed = [bc for bc in bcs if not bc["vented"]]
        if not closed:
            return 0.0, 0.0, None
        inj = closed[0]["injection"]
        target = self._value_at_step(inj["volume"]) - sum(bc["injection"]["lost"] for bc in bcs)
        gap = target - sum(self.cavity_volume(bc) for bc in closed)
        k = inj["stiffness"] if gap > 0.0 else 0.0
        return k * gap, k, sum(bc["injection"]["dV_free"] for bc in closed)

    def attach_injection(self, problem, w, bcs_w):
        """Add the injected cavities to the residual and Jacobian of a problem in w."""
        groups = self._injection_groups()
        if not groups:
            return
        self._inj_w = w
        fixed = np.concatenate([bc.dof_indices()[0] for bc in bcs_w]) if bcs_w else np.array([], int)
        normal = self._regime_normal()
        test = ufl.split(ufl.TestFunction(self.W))[0]
        pattern = dolfinx.fem.create_sparsity_pattern(problem.J)
        rows = {}
        for name, bcs in groups.items():
            for bc in bcs:
                # The outward normal of the solid points into the cavity.
                form = -self.weight * ufl.dot(normal, test) * self.ds_tags[bc["id"]]
                g = dolfinx.fem.assemble_vector(dolfinx.fem.form(form)).array.copy()
                bc["injection"]["dV"] = g
                free = g.copy()
                free[fixed] = 0.0
                bc["injection"]["dV_free"] = free
            dofs = np.flatnonzero(sum(np.abs(bc["injection"]["dV_free"]) for bc in bcs)).astype(np.int32)
            pattern.insert(dofs, dofs)
            rows[name] = dofs
            print(f"  [INFO] injection group '{name}': {len(bcs)} cavities, {dofs.size} dofs")
        pattern.finalize()

        # A pressure shared by a cavity couples all its boundary dofs.
        A = dolfinx.cpp.la.petsc.create_matrix(self.mesh.comm, pattern)
        A.setOptionsPrefix(problem.A.getOptionsPrefix())
        # Assembling the forms drops the entries they do not fill; the first
        # update below puts the coupling back, and it then stays.
        A.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)
        problem._A.destroy()
        problem._A = A

        def residual(snes, x, b):
            assemble_residual(snes, x, b, problem.u, problem.F, problem.J, bcs_w)
            for bcs in groups.values():
                p, _, g = self._injection_state(bcs)
                if g is not None:
                    b.array[:] -= p * g

        def jacobian(snes, x, J, P):
            assemble_jacobian(snes, x, J, P, problem.u, problem.J, None, bcs_w)
            for name, bcs in groups.items():
                _, k, g = self._injection_state(bcs)
                dofs = rows[name]
                gd = np.zeros(dofs.size) if g is None else g[dofs]
                J.setValues(dofs, dofs, k * np.outer(gd, gd), addv=PETSc.InsertMode.ADD)
            J.assemble()

        problem.solver.setFunction(residual, problem.b)
        problem.solver.setJacobian(jacobian, A)

    def store_injection_pressures(self):
        """Keep the pressure of every group in its BCs, for output."""
        for name, bcs in self._injection_groups().items():
            p, _, g = self._injection_state(bcs)
            for bc in bcs:
                bc["injection"]["pressure"] = 0.0 if bc["vented"] else p
            if g is not None:
                print(f"  [INFO] injection group '{name}': p = {p:.6e} Pa")
