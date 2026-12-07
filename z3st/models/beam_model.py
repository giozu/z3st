# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Beam with stretching and bending in two planes, ``regime: beam``.

Line mesh along x, beam axis z = x[0] (m), section coordinates (x, y) (m).
Unknowns u_z (m, axial), w_x, w_y (m, transverse), theta_x, theta_y (rad).
The fibre at (x, y) has the strain::

    eps = u_z' - x theta_x' - y theta_y' = B . e,   B = (1, -x, -y),  e = (u_z', theta_x', theta_y')

With the section sums of utils/beam_section.py, D = [[EA, -Sx, -Sy], [-Sx, Kxx, Kxy],
[-Sy, Kxy, Kyy]] and r* = (N*, Mx*, My*), for a = x, y::

    timoshenko:  int D e(u) . e(v) + sum_a GA (w_a' - theta_a - gamma*_a)(v_wa' - v_tha) dz
                     = int r* . e(v) dz + line and point loads
    euler:       int D e(u) . e(v) + sum_a [lam_a (v_wa' - v_tha) + v_lam_a (w_a' - theta_a)] dz
                     = int r* . e(v) dz + line and point loads

In ``euler`` the multiplier lam_a (DG, degree of w' ) holds w_a' = theta_a
pointwise, so w_a is C1; lam_a is the shear force. gamma*_a = -c dk_a/dz is the
thermal shear angle (``beam.thermal_shear``), k = D^-1 r* the free curvature.

Resultants, as the 3D stress on the section of normal +z::

    N = int sigma dA = EA u_z' - Sx theta_x' - Sy theta_y' - N*         (N)
    M_a = -int sigma a dA = -Sa u_z' + Kax theta_x' + Kay theta_y' - Ma*  (N m)
    Q_a = int sigma_za dA = GA (w_a' - theta_a - gamma*_a)  or  lam_a     (N)

Section data: from the ``section:`` block of geometry.yaml and the native card
(E, nu, alpha or eigenstrain module, T_ref), or a card hook ``section:
module.func`` returning the sums. Temperature: ``beam.temperature`` T(x, y, z)
over the section, and/or the heat solve along z (``models.thermal``).
Linear, small displacements, rigid section (no warping, no torsion), shear
centre on the reference axis.
"""

import importlib
import inspect
import re
import sys

import basix.ufl
import dolfinx
import dolfinx.fem.petsc
import numpy as np
import ufl
from mpi4py import MPI
from petsc4py import PETSc

from z3st.utils.beam_section import SUM_KEYS, free_curvature, make_section, section_sums

COMP = {"u_z": 0, "w_x": 1, "w_y": 2, "theta_x": 3, "theta_y": 4}
PLANES = (("x", 1, 3, 5), ("y", 2, 4, 6))   # (a, w_a, theta_a, lam_a) block indices
QUADRATURE_DEGREE = 4   # exact for constant sums on P3/P2 and P2/P2
CARD_REFUSED = ("swelling", "creep", "cracking", "gamma_heating", "q_transverse")


class BeamModel:

    # --.. ..- .-.. .-.. --- space and materials --.. ..- .-.. .-.. ---
    def beam_function_space(self):
        """Mixed space (u_z, w_x, w_y, theta_x, theta_y[, lam_x, lam_y]): w of degree
        ``mechanical.order`` (3 or 2), u_z and theta P2, lam DG(order - 1)."""
        cfg = self.beam_cfg
        deg_w = cfg["order"]
        cell = self.mesh.basix_cell()
        P = lambda d: basix.ufl.element("Lagrange", cell, d)   # noqa: E731
        blocks = [P(2), P(deg_w), P(deg_w), P(2), P(2)]
        if cfg["theory"] == "euler":
            blocks += [basix.ufl.element("DG", cell, deg_w - 1)] * 2
        return dolfinx.fem.functionspace(self.mesh, basix.ufl.mixed_element(blocks))

    def setup_beam_materials(self):
        """Section of geometry.yaml, card checks and the property functions of each material."""
        sec_cfg = self.geometry.get("section")
        self.beam_section = make_section(sec_cfg) if sec_cfg else None
        if self.beam_section is not None:
            # lhr / area and lhr / perimeter of set_power
            self.area, self.perimeter = self.beam_section.A, self.beam_section.perimeter
            print(f"  → beam section: A = {self.area:.4e} m², perimeter = {self.perimeter:.4e} m")

        for name, mat in self.materials.items():
            refused = [k for k in CARD_REFUSED if mat.get(k) is not None]
            refused += [k for k in ("swelling_law", "axial_creep_law")
                        if str(mat.get(k) or "none").lower() != "none"]
            if mat.get("constitutive_mode", "lame") != "lame":
                refused.append("constitutive_mode")
            if refused:
                raise ValueError(f"Material '{name}': {refused} not implemented in regime beam "
                                 f"(line loads: Line_load BC).")
            if "_section_func" in mat:
                unused = [k for k in ("E", "nu", "alpha", "eigenstrain") if k in mat]
                if unused:
                    raise ValueError(f"Material '{name}': {unused} unused with the section hook, "
                                     f"which gives the section sums.")
                if mat.get("fissile", False) and self.beam_section is None:
                    raise ValueError(f"Material '{name}': fissile needs the section of geometry.yaml (area).")
                continue
            if self.beam_section is None:
                raise ValueError(f"Material '{name}': regime beam needs a 'section:' block in "
                                 f"geometry.yaml or a card hook 'section: module.func'.")
            if "E" not in mat or "nu" not in mat:
                raise ValueError(f"Material '{name}': regime beam needs E and nu.")
            if "alpha" in mat and "eigenstrain" in mat:
                raise ValueError(f"Material '{name}': give alpha or eigenstrain, not both.")
            # T falls back to T_ref without a heat solve or beam.temperature
            no_T = not self.on.get("thermal", False) and self.beam_cfg.get("temperature") is None
            hook = no_T and ("_E_func" in mat or "_nu_func" in mat)
            if "T_ref" not in mat and ("eigenstrain" in mat or hook):
                raise ValueError(f"Material '{name}': regime beam needs T_ref (K) for an eigenstrain "
                                 f"module, or for E(T), nu(T) without a temperature.")
            mat["_beam_props"] = self._beam_properties(mat)

    def _beam_properties(self, mat):
        """E(T) (Pa), nu(T) (-), eps*(T) (-) of the card, numpy T (K) in and out."""
        def prop(key):
            func = mat.get(f"_{key}_func")
            if func is not None:
                return lambda T: np.asarray(self.call_material_function(func, T, mat), dtype=float)
            return lambda T, v=float(mat[key]): np.full(np.shape(T), v)

        T_ref = float(mat["T_ref"]) if "T_ref" in mat else None
        alpha = mat.get("alpha")
        if isinstance(alpha, dict):   # secant table {T: [K], value: [1/K]}
            T_tab, a_tab = (np.asarray(alpha[k], dtype=float) for k in ("T", "value"))
            eps = lambda T: np.interp(T, T_tab, a_tab) * (T - T_ref)   # noqa: E731
        elif alpha is not None:
            eps = lambda T, a=float(alpha): a * (T - T_ref)   # noqa: E731
        elif "eigenstrain" in mat:
            # only the thermal strain of the eigenstrain module
            module = importlib.import_module(mat["eigenstrain"].rsplit(".", 1)[0])
            law = mat.get("expansion_law")
            th = module.thermal_strain
            eps = (lambda T: th(T, T_ref)) if law is None else (lambda T: th(T, T_ref, law))
        else:
            eps = lambda T: np.zeros(np.shape(T))   # noqa: E731
        return prop("E"), prop("nu"), eps

    # --.. ..- .-.. .-.. --- boundary conditions --.. ..- .-.. .-.. ---
    def set_beam_boundary_conditions(self, V):
        """
        ``Clamp_beam`` (u_z = w = theta = 0) and ``Point_load`` with ``force:
        [F_x, F_y, F_z]`` (N) and ``moment: [M_x, M_y]`` (N m) on a named point;
        ``Line_load`` with ``force: [q_x, q_y, q_z]`` (N/m) on a named volume.
        Each vector constant or a list of n_steps vectors.
        """
        # u.dx(0) and z = x[0] hold only on a line along x
        off_axis = np.abs(self.mesh.geometry.x[:, 1:]).max(initial=0.0)
        if self.tdim != 1 or self.mesh.comm.allreduce(off_axis, op=MPI.MAX) > 1e-9:
            raise ValueError("regime beam requires a line mesh on the x axis.")

        self.point_loads, self.line_loads = [], []
        clamped = False
        for name in self.materials:
            self.traction[name] = []
            self.dirichlet_mechanical[name] = []

        for mat_type, bc_list in self.boundary_conditions.get("mechanical", {}).items():
            for bc_info in bc_list:
                region_name = bc_info.get("region")
                bc_type = bc_info.get("type")
                region_id = self.label_map.get(region_name)
                if region_id is None:
                    print(f"  [ERROR] Region '{region_name}' not found in label_map for mechanical BC.")
                    sys.exit(1)

                if bc_type == "Line_load":
                    q = self._beam_vector(bc_info, "force", 3, region_name)
                    self.line_loads.append({"id": region_id, **q})
                    print(f"  [INFO] Line_load [N/m] → {q['raw'][0]} (first step) on '{region_name}'")
                    continue

                points = self.facet_tags.find(region_id)
                n_owned = int((points < self.mesh.topology.index_map(0).size_local).sum())
                if self.mesh.comm.allreduce(n_owned) != 1:
                    raise ValueError(f"Region '{region_name}' must be one point of the mesh.")

                if bc_type == "Clamp_beam":
                    clamped = True
                    for i in COMP.values():
                        dofs = dolfinx.fem.locate_dofs_topological(V.sub(i), self.fdim, points)
                        self.dirichlet_mechanical[mat_type].append(
                            dolfinx.fem.dirichletbc(PETSc.ScalarType(0.0), dofs, V.sub(i))
                        )
                    print(f"  [INFO] Clamp_beam on '{mat_type}' at region '{region_name}'")
                elif bc_type == "Point_load":
                    F = self._beam_vector(bc_info, "force", 3, region_name)
                    M = self._beam_vector(bc_info, "moment", 2, region_name)
                    self.point_loads.append({"id": region_id, "F": F, "M": M})
                    print(f"  [INFO] Point_load [N] → {F['raw'][0]}, [N m] → {M['raw'][0]} "
                          f"(first step) at region '{region_name}'")
                else:
                    print(f"  [ERROR] Unknown beam BC type '{bc_type}' for '{mat_type}'.")
                    print("  Available are: Clamp_beam, Point_load, Line_load.")
                    sys.exit(1)

        if not clamped:
            raise ValueError("regime beam requires a Clamp_beam BC (the system is singular without).")

    def _beam_vector(self, bc_info, key, n, region_name):
        """``bc_info[key]``: a vector of n components or a list of n_steps such vectors (default zero)."""
        value = bc_info.get(key, [0.0] * n)
        raw = value if value and isinstance(value[0], list) else [value] * self.n_steps
        if len(raw) != self.n_steps or any(len(v) != n for v in raw):
            raise ValueError(f"{bc_info.get('type')} at '{region_name}': '{key}' must have {n} "
                             f"components, or be a list of {self.n_steps} such vectors.")
        raw = [[float(c) for c in v] for v in raw]
        const = dolfinx.fem.Constant(self.mesh, np.array(raw[0], dtype=PETSc.ScalarType))
        return {"const": const, "raw": raw}

    # --.. ..- .-.. .-.. --- section data --.. ..- .-.. .-.. ---
    def _beam_quadrature(self):
        """Quadrature space of the forms and the heights z (m) of its points."""
        if not hasattr(self, "_beam_Qq"):
            element = basix.ufl.quadrature_element(
                self.mesh.basix_cell(), value_shape=(), degree=QUADRATURE_DEGREE)
            self._beam_Qq = dolfinx.fem.functionspace(self.mesh, element)
            self._beam_zq = self._beam_Qq.tabulate_dof_coordinates()[:, 0]
        return self._beam_Qq, self._beam_zq

    def _beam_section_T(self, z, T_axis):
        """T (K) on the section points at the heights z, shape (n_pts, len(z)):
        T_axis (from the heat solve) plus ``beam.temperature`` T(x, y, z)."""
        sec = self.beam_section
        n_pts = len(sec.dA) if sec is not None else 1
        T = np.zeros((n_pts, len(z))) if T_axis is None else np.tile(T_axis, (n_pts, 1))
        expr = self.beam_cfg.get("temperature")
        if expr is not None:
            if sec is None:
                raise ValueError("beam.temperature needs the section of geometry.yaml.")
            X = np.broadcast_arrays(sec.xy[:, :1], sec.xy[:, 1:], z[None, :])
            if re.fullmatch(r"[A-Za-z_]\w*(\.[A-Za-z_]\w*)+", expr):
                T = T + np.broadcast_to(self.resolve_function(expr)(np.array(X)), T.shape)
            else:
                # the case input is trusted, as for the thermal Dirichlet strings
                T = T + np.broadcast_to(eval(expr, {"__builtins__": {}, "np": np},
                                             {"x": X[0], "y": X[1], "z": X[2]}), T.shape)
        return T

    def _beam_sums(self, mat, z, T_axis):
        """Section sums (SUM_KEYS) at the heights z, T_axis (K) on the axis or None."""
        if "_section_func" in mat:
            func = mat["_section_func"]
            kwargs = {"T": T_axis} if "T" in inspect.signature(func).parameters else {}
            out = func(z, mat, **kwargs)
            if "EI" in out:   # planar hook: y-z plane, symmetric section
                out = {"EA": out["EA"], "Sx": 0.0, "Sy": out["S"], "Kxx": out["EI"], "Kyy": out["EI"],
                       "Kxy": 0.0, "GA": out["GA"], "N": out["N"], "Mx": 0.0, "My": out["M"]}
            return {k: np.broadcast_to(np.asarray(out[k], dtype=float), z.shape) for k in SUM_KEYS}
        T = self._beam_section_T(z, T_axis)
        if T_axis is None and self.beam_cfg.get("temperature") is None:
            T[:] = float(mat.get("T_ref", 0.0))   # no temperature: stress-free state
        E_fun, nu_fun, eps_fun = mat["_beam_props"]
        return section_sums(self.beam_section, T, E_fun, nu_fun, eps_fun, self.beam_cfg["shear_coefficient"])

    def _check_beam_sums(self, name, s):
        """Finite sums, EA, Kxx, Kyy, GA > 0 and D positive definite, on every rank."""
        errors = [k for k in SUM_KEYS if not np.isfinite(s[k]).all()]
        errors += [f"{k} <= 0" for k in ("EA", "Kxx", "Kyy", "GA") if (s[k] <= 0.0).any()]
        if not errors and len(s["EA"]):
            D = np.moveaxis(np.array([[s["EA"], -s["Sx"], -s["Sy"]],
                                      [-s["Sx"], s["Kxx"], s["Kxy"]],
                                      [-s["Sy"], s["Kxy"], s["Kyy"]]]), -1, 0)
            d = np.sqrt(np.einsum("nii->ni", D))
            # MUMPS factorises an indefinite D without complaint
            if np.linalg.eigvalsh(D / (d[:, :, None] * d[:, None, :])).min() <= 1e-12:
                errors.append("D = [[EA, -Sx, -Sy], [-Sx, Kxx, Kxy], [-Sy, Kxy, Kyy]] not positive definite")
        flags = self.mesh.comm.allgather(errors)
        bad = sorted({e for f in flags for e in f})
        if bad:
            raise ValueError(f"Material '{name}': section data {bad}.")

    def _update_beam_sections(self):
        """Section sums (and gamma*) of each material on its own quadrature points."""
        Q, zq = self._beam_quadrature()
        T_axis_all = None
        if self.on.get("thermal", False):
            Tq = dolfinx.fem.Function(Q)
            Tq.interpolate(dolfinx.fem.Expression(self.T_iter, Q.element.interpolation_points))
            T_axis_all = Tq.x.array
        if not hasattr(self, "_beam_coef"):
            self._beam_coef = {name: {k: dolfinx.fem.Function(Q, name=f"section_{k}")
                                      for k in SUM_KEYS + ("gx", "gy")} for name in self.materials}
        dofmap = Q.dofmap.list
        for name, mat in self.materials.items():
            cells = self.cell_tags.find(self.label_map[name])
            dofs = np.unique(dofmap[cells].ravel())
            z = zq[dofs]
            T_axis = None if T_axis_all is None else T_axis_all[dofs]
            s = self._beam_sums(mat, z, T_axis)
            self._check_beam_sums(name, s)
            coef = self._beam_coef[name]
            for k in SUM_KEYS:
                coef[k].x.array[dofs] = s[k]
            if self.beam_cfg["thermal_shear"]:
                gx, gy = self._thermal_shear(mat, z)
                coef["gx"].x.array[dofs], coef["gy"].x.array[dofs] = gx, gy

    def _thermal_shear(self, mat, z):
        """gamma*_x, gamma*_y (rad) = -c dk_a/dz at the heights z, central difference."""
        h = np.diff(np.sort(self.mesh.geometry.x[:, 0])).min()
        dz = 0.05 * h   # inside the element: T may have kinks at the nodes
        s = self._beam_sums(mat, np.concatenate([z + dz, z - dz]), None)
        k = free_curvature(s)
        dk = (k[:len(z)] - k[len(z):]) / (2.0 * dz)
        c = self.beam_section.thermal_shear_c()
        return -c * dk[:, 1], -c * dk[:, 2]

    def _beam_dx(self, region_id):
        return self.dx_tags[region_id](metadata={"quadrature_degree": QUADRATURE_DEGREE})

    # --.. ..- .-.. .-.. --- solve --.. ..- .-.. .-.. ---
    def _build_beam_problem(self):
        """Forms and LinearProblem, built once; the sums and loads update in place."""
        if not hasattr(self, "dx_tags"):
            self._build_measures()
        cfg = self.beam_cfg
        U = ufl.split(ufl.TrialFunction(self.V_m))
        Vt = ufl.split(ufl.TestFunction(self.V_m))
        e = lambda f: ufl.as_vector([f[0].dx(0), f[3].dx(0), f[4].dx(0)])   # noqa: E731

        a, L = 0, 0
        for name in self.materials:
            k = self._beam_coef[name]
            dx = self._beam_dx(self.label_map[name])
            D = ufl.as_matrix([[k["EA"], -k["Sx"], -k["Sy"]],
                               [-k["Sx"], k["Kxx"], k["Kxy"]],
                               [-k["Sy"], k["Kxy"], k["Kyy"]]])
            rstar = ufl.as_vector([k["N"], k["Mx"], k["My"]])
            a += ufl.dot(D * e(U), e(Vt)) * dx
            L += ufl.dot(rstar, e(Vt)) * dx
            for plane, iw, ith, il in PLANES:
                if cfg["theory"] == "timoshenko":
                    a += k["GA"] * (U[iw].dx(0) - U[ith]) * (Vt[iw].dx(0) - Vt[ith]) * dx
                    if cfg["thermal_shear"]:
                        L += k["GA"] * k[f"g{plane}"] * (Vt[iw].dx(0) - Vt[ith]) * dx
                else:
                    a += (U[il] * (Vt[iw].dx(0) - Vt[ith]) + Vt[il] * (U[iw].dx(0) - U[ith])) * dx

        for load in self.line_loads:
            q = load["const"]
            L += (q[0] * Vt[1] + q[1] * Vt[2] + q[2] * Vt[0]) * self._beam_dx(load["id"])
        for load in self.point_loads:
            F, M = load["F"]["const"], load["M"]["const"]
            dP = ufl.Measure("dP", domain=self.mesh, subdomain_data=self.facet_tags, subdomain_id=load["id"])
            L += (F[0] * Vt[1] + F[1] * Vt[2] + F[2] * Vt[0] + M[0] * Vt[3] + M[1] * Vt[4]) * dP

        if cfg["theory"] == "timoshenko":
            # shear locking of equal-order elements grows with GA h^2 / EI
            h = np.diff(np.sort(self.mesh.geometry.x[:, 0])).max()
            ratio = max(np.max(k["GA"].x.array / np.minimum(k["Kxx"].x.array, k["Kyy"].x.array),
                               where=k["Kxx"].x.array > 0, initial=0.0) for k in self._beam_coef.values())
            ratio = self.mesh.comm.allreduce(ratio * h**2, op=MPI.MAX)
            print(f"  [INFO] beam: GA h²/EI = {ratio:.2e} (order {cfg['order']}; locking of order 2 when >> 1)")

        self._beam_sol = dolfinx.fem.Function(self.V_m)
        self._beam_problem = dolfinx.fem.petsc.LinearProblem(
            a, L, bcs=self._bc_objects(self.dirichlet_mechanical), u=self._beam_sol,
            petsc_options=self.get_solver_options(
                solver_type=self.mech_cfg["linear_solver"], physics="mechanical",
                rtol=self.mech_cfg.get("rtol", 1e-10)),
            petsc_options_prefix="beam_",
        )

    def _beam_step(self, u_new, u_old, rtol_mech, stag_tol_mech, T_current=None):
        """
        Mechanical step of the beam; same return as ``_mechanical_step``.
        Linear in u for a given T: one direct solve; the sums follow T_iter
        when the heat solve is on. Converged when ||Δu|| (``mechanical.convergence``)
        is below ``stag_tol``, so the last iteration repeats the solve.
        """
        u_old.x.array[:] = u_new.x.array
        if not hasattr(self, "_beam_problem") or self.on.get("thermal", False):
            self._update_beam_sections()
        if not hasattr(self, "_beam_problem"):
            self._build_beam_problem()
        for load in self.point_loads:
            for key in ("F", "M"):
                load[key]["const"].value = self._value_at_step(load[key]["raw"])
        for load in self.line_loads:
            load["const"].value = self._value_at_step(load["raw"])

        print("\n[INFO] Solving beam problem...")
        self._beam_problem.solve()
        reason = self._beam_problem.solver.getConvergedReason()
        if reason <= 0:
            raise RuntimeError(f"beam solve failed (KSP reason {reason}): check the section data and BCs.")
        u_new.x.array[:] = self._beam_sol.x.array

        return self._stagger_residual(u_new, u_old, self.mech_cfg, stag_tol_mech, "u")

    # --.. ..- .-.. .-.. --- output --.. ..- .-.. .-.. ---
    def beam_results(self):
        """
        Fill ``self.beam_fields``: u_z, w_x, w_y (m), theta_x, theta_y (rad) on
        the vertices, and the cell means of N, Q_x, Q_y (N), M_x, M_y (N m).
        """
        if not hasattr(self, "_beam_coef"):   # called before the first solve
            return
        if not hasattr(self, "beam_fields"):
            V1 = dolfinx.fem.functionspace(self.mesh, ("Lagrange", 1))
            self.beam_fields = {k: dolfinx.fem.Function(V1, name=k) for k in COMP}
            for k in ("N", "Q_x", "Q_y", "M_x", "M_y"):
                self.beam_fields[k] = dolfinx.fem.Function(self.Q, name=k)

        for k, i in COMP.items():
            self.beam_fields[k].interpolate(self.u.sub(i))
            self.beam_fields[k].x.scatter_forward()

        U = ufl.split(self.u)
        ez, kx, ky = U[0].dx(0), U[3].dx(0), U[4].dx(0)
        test = ufl.TestFunction(self.Q)
        one = dolfinx.fem.Constant(self.mesh, PETSc.ScalarType(1.0))
        n_cells = self.mesh.topology.index_map(self.tdim).size_local
        for name in self.materials:
            k = self._beam_coef[name]
            dx = self._beam_dx(self.label_map[name])
            shear = {}
            for plane, iw, ith, il in PLANES:
                if self.beam_cfg["theory"] == "euler":
                    shear[plane] = U[il]
                else:
                    shear[plane] = k["GA"] * (U[iw].dx(0) - U[ith] - k[f"g{plane}"])
            resultants = {
                "N": k["EA"] * ez - k["Sx"] * kx - k["Sy"] * ky - k["N"],
                "M_x": -k["Sx"] * ez + k["Kxx"] * kx + k["Kxy"] * ky - k["Mx"],
                "M_y": -k["Sy"] * ez + k["Kxy"] * kx + k["Kyy"] * ky - k["My"],
                "Q_x": shear["x"], "Q_y": shear["y"],
            }
            length = dolfinx.fem.assemble_vector(dolfinx.fem.form(one * test * dx)).array[:n_cells]
            cells = length > 0.0
            for key, expr in resultants.items():
                integral = dolfinx.fem.assemble_vector(dolfinx.fem.form(expr * test * dx)).array[:n_cells]
                self.beam_fields[key].x.array[:n_cells][cells] = integral[cells] / length[cells]
        for key in ("N", "Q_x", "Q_y", "M_x", "M_y"):
            self.beam_fields[key].x.scatter_forward()
