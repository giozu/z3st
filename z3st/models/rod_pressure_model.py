# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Rod internal pressure from the gas inventory (ideal gas).

The pressure of a closed gas volume is computed instead of imposed:

    p = n R T_gas / V_free,      V_free = V_plenum + s (V_outer - V_inner)

- n        gas amount in the free volume (mol): a scalar, or one value per step;
- T_gas    one temperature for all the gas (K): given, or the mean temperature
           of the surfaces that bound the gas;
- V_plenum free volume that is not in the mesh (plenum, dishes, ...), constant;
- V_outer, V_inner  volumes enclosed by the two surfaces that bound the meshed
           gas space (clad inner surface, pellet outer surface), on the deformed
           geometry; V_inner is omitted for an empty tube;
- s        ``axial_scale``: length of the real rod over the modelled height.

The pressure is applied on every Neumann boundary condition declared with
``traction: rod_pressure`` and is updated at each staggered iteration from the
current displacement, so pressure and deformation are consistent at
convergence. An optional ``scale`` on such a condition multiplies the pressure:
the axial load of the end caps on the top of an open-ended clad is the tensile
traction p Ri^2 / (Ro^2 - Ri^2), i.e. ``scale: -Ri^2 / (Ro^2 - Ri^2)``.

Input (``input.yaml``):

    models:
      rod_pressure:
        gas_moles: 0.02            # (mol) scalar or list of length n_steps
        plenum_volume: 1.0e-5      # (m3), default 0
        temperature: 600.0         # (K) optional, scalar or list of length n_steps
        gap_volume:                # optional
          outer_surface: inner_2
          inner_surface: lateral_1 # optional
          clad_top_surface: top_2  # optional, axial growth of the clad
          fuel_top_surface: top_1  # optional, axial growth of the fuel stack
          axial_scale: 366.0       # default 1

Scope (v1): axisymmetric regime, bounding surfaces parallel to the axis. The
enclosed volume is the integral of pi (r + u_r)^2 over the undeformed axial
length: the radial displacement is taken in full. A gap closed by contact
contributes zero volume.

Axial growth (optional, first order in the displacement): a longer clad adds
A_in u_z to the free volume, with A_in the cross-section inside the clad and u_z
the mean axial displacement of its top surface; a longer fuel stack removes the
volume swept by its top surface, the integral of 2 pi r u_z. Both are scaled by
``axial_scale``. This is how fuel swelling and differential thermal expansion
change the plenum.
"""

import dolfinx
import numpy as np
import ufl
from mpi4py import MPI
from petsc4py import PETSc

R_GAS = 8.314462618  # J/(mol K)


class RodPressureModel:
    def __init__(self):
        print("[RodPressureModel] initializer")

        cfg = self.input_file.get("models", {}).get("rod_pressure", {})
        if not isinstance(cfg, dict) or "gas_moles" not in cfg:
            raise ValueError("models.rod_pressure needs at least 'gas_moles' (mol).")
        if self.regime != "axisymmetric":
            raise ValueError("models.rod_pressure supports the axisymmetric regime only.")

        self._rp_moles = cfg["gas_moles"]
        self._rp_V_plenum = float(cfg.get("plenum_volume", 0.0))
        self._rp_T_given = cfg.get("temperature", None)

        gap = cfg.get("gap_volume", None) or {}
        self._rp_scale = float(gap.get("axial_scale", 1.0))
        self._rp_ids = {}
        for key in ("outer_surface", "inner_surface", "clad_top_surface", "fuel_top_surface"):
            name = gap.get(key)
            if name is not None:
                if name not in self.label_map:
                    raise ValueError(f"models.rod_pressure.gap_volume.{key}: unknown surface '{name}'.")
                self._rp_ids[key] = self.label_map[name]
        if "inner_surface" in self._rp_ids and "outer_surface" not in self._rp_ids:
            raise ValueError("models.rod_pressure.gap_volume: 'inner_surface' needs 'outer_surface'.")
        for key in ("clad_top_surface", "fuel_top_surface"):
            if key in self._rp_ids and "outer_surface" not in self._rp_ids:
                raise ValueError(f"models.rod_pressure.gap_volume: '{key}' needs 'outer_surface'.")
        if self._rp_V_plenum <= 0.0 and "outer_surface" not in self._rp_ids:
            raise ValueError("models.rod_pressure: give 'plenum_volume' and/or 'gap_volume'.")
        if self._rp_T_given is None and not self.on.get("thermal", False):
            raise ValueError("models.rod_pressure: 'temperature' is required when the thermal model is off.")
        if self._rp_T_given is None and not self._rp_ids:
            raise ValueError("models.rod_pressure: 'temperature' is required without 'gap_volume' surfaces.")

        self._rp_forms = None
        self.rod_pressure = 0.0          # (Pa)
        self.rod_free_volume = 0.0       # (m3)
        self.rod_gas_temperature = 0.0   # (K)
        self.rod_gas_moles = 0.0         # (mol)

        print(f"  plenum volume : {self._rp_V_plenum:.4e} m3")
        print(f"  gap surfaces  : {gap.get('outer_surface')} / {gap.get('inner_surface')}, "
              f"axial scale {self._rp_scale:g}")

    # ------------------------------------------------------------------
    def _rp_assemble(self, form):
        return self.mesh.comm.allreduce(dolfinx.fem.assemble_scalar(form), op=MPI.SUM)

    def _rp_step_value(self, raw, what):
        """Scalar, or the entry of a per-step list for the current step."""
        if isinstance(raw, (list, tuple)):
            if len(raw) != self.n_steps:
                raise ValueError(
                    f"models.rod_pressure.{what}: list length {len(raw)} != n_steps {self.n_steps}."
                )
            return float(self._value_at_step(raw))
        return float(raw)

    def _rp_build_forms(self):
        """Volume and mean-temperature forms on persistent Functions, compiled once."""
        ds = ufl.Measure("ds", domain=self.mesh, subdomain_data=self.facet_tags)
        r = ufl.SpatialCoordinate(self.mesh)[0]
        one = dolfinx.fem.Constant(self.mesh, PETSc.ScalarType(1.0))
        self._rp_u = dolfinx.fem.Function(self.V_m)
        forms = {"volume": {}, "T": {}, "length": {}, "axial": {}}
        radial = {k: t for k, t in self._rp_ids.items() if k in ("outer_surface", "inner_surface")}
        for key, tag in radial.items():
            forms["volume"][key] = dolfinx.fem.form(ufl.pi * (r + self._rp_u[0]) ** 2 * ds(tag))
        if self._rp_T_given is None:
            self._rp_T = dolfinx.fem.Function(self.V_t)
            for key, tag in radial.items():
                forms["T"][key] = dolfinx.fem.form(self._rp_T * ds(tag))
                forms["length"][key] = dolfinx.fem.form(one * ds(tag))
        # axial growth: mean u_z of the clad top, volume swept by the fuel top
        if "clad_top_surface" in self._rp_ids:
            tag, tag_in = self._rp_ids["clad_top_surface"], self._rp_ids["outer_surface"]
            forms["axial"]["clad_uz"] = dolfinx.fem.form(self._rp_u[1] * ds(tag))
            forms["axial"]["clad_len"] = dolfinx.fem.form(one * ds(tag))
            self._rp_A_in = (self._rp_assemble(dolfinx.fem.form(ufl.pi * r**2 * ds(tag_in)))
                             / self._rp_assemble(dolfinx.fem.form(one * ds(tag_in))))
        if "fuel_top_surface" in self._rp_ids:
            tag = self._rp_ids["fuel_top_surface"]
            forms["axial"]["fuel_swept"] = dolfinx.fem.form(2.0 * ufl.pi * r * self._rp_u[1] * ds(tag))
        self._rp_forms = forms

    # ------------------------------------------------------------------
    def update_rod_pressure(self, u, T=None):
        """Compute p from the current state and load it on the gas-loaded boundaries."""
        if self._rp_forms is None:
            self._rp_build_forms()
        forms = self._rp_forms

        # free volume on the deformed geometry
        self._rp_u.x.array[:] = u.x.array
        V_gap = 0.0
        if "outer_surface" in forms["volume"]:
            V_gap = self._rp_assemble(forms["volume"]["outer_surface"])
            if "inner_surface" in forms["volume"]:
                V_gap -= self._rp_assemble(forms["volume"]["inner_surface"])
        V_gap = max(V_gap, 0.0) * self._rp_scale
        V_axial = 0.0
        if "clad_uz" in forms["axial"]:
            V_axial += self._rp_A_in * (self._rp_assemble(forms["axial"]["clad_uz"])
                                        / self._rp_assemble(forms["axial"]["clad_len"]))
        if "fuel_swept" in forms["axial"]:
            V_axial -= self._rp_assemble(forms["axial"]["fuel_swept"])
        V_free = self._rp_V_plenum + V_gap + V_axial * self._rp_scale

        # gas temperature
        if self._rp_T_given is not None:
            T_gas = self._rp_step_value(self._rp_T_given, "temperature")
        else:
            self._rp_T.x.array[:] = T.x.array
            means = [
                self._rp_assemble(forms["T"][k]) / self._rp_assemble(forms["length"][k])
                for k in forms["T"]
            ]
            T_gas = float(np.mean(means))

        n = self._rp_step_value(self._rp_moles, "gas_moles")
        if V_free <= 0.0:
            raise RuntimeError("models.rod_pressure: the free volume is zero.")
        p = n * R_GAS * T_gas / V_free

        self.rod_pressure, self.rod_free_volume = p, V_free
        self.rod_gas_temperature, self.rod_gas_moles = T_gas, n

        for bc_list in self.traction.values():
            for bc in bc_list:
                if bc.get("rod_pressure"):
                    bc["const"].value = np.array(-p * bc.get("rod_pressure_scale", 1.0),
                                                 dtype=dolfinx.default_scalar_type)

        print(f"  [rod pressure] n = {n:.4e} mol, T = {T_gas:.1f} K, "
              f"V_free = {V_free:.4e} m3 → p = {p:.4e} Pa")
        return p

    def write_rod_pressure(self, step, t, path="output/rod_pressure.csv"):
        """Append the converged value of the step (rank 0 only)."""
        if self.mesh.comm.rank != 0:
            return
        with open(path, "w" if step == 0 else "a") as f:
            if step == 0:
                f.write("step,time_s,gas_moles,gas_temperature_K,free_volume_m3,pressure_Pa\n")
            f.write(f"{step},{t:.6e},{self.rod_gas_moles:.8e},{self.rod_gas_temperature:.6f},"
                    f"{self.rod_free_volume:.8e},{self.rod_pressure:.8e}\n")
