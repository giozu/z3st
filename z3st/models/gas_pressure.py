# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Ideal-gas rod pressure, p = nR T_gas / V(u), for the RodPressure BC.

Axisymmetric (x[0] = r, x[1] = z). The moles are fixed by p0 at T0 in the
undeformed geometry. The hot volume is enclosed by the deformed inner clad
surface, minus a rigid fuel column of radius r_fuel:

    V_hot = ∫ π (r + u_r)² dz  -  π r_fuel² H0

and the plenum V_plenum is either at the gas temperature (default) or at a
fixed T_plenum (cold dead volume, e.g. lines and transducers of a burst rig):

    p = nR / (V_hot / T_gas + V_plenum / T_plenum)

The integral runs along the inner generatrix; dz = t·∇(z + u_z) with the
tangent t = (-n_z, n_r), and the sign is flipped because the outward normal of
the inner surface points to -r. T_gas is the mean temperature on the surface.

Closed end (optional cap region): the end plug carries p over the bore
section π Ri², spread over the cap surface as an axial tension
p · π Ri² / A_cap, with A_cap = ∫ 2π r ds on the undeformed cap.
"""

import dolfinx
import numpy as np
import ufl
from petsc4py import PETSc


class GasPressureModel:
    def __init__(self, mesh, inner_id, p0, T0, r_fuel=0.0, V_plenum=0.0, cap_id=None, T_plenum=None):
        self.mesh, self.inner_id, self.cap_id = mesh, inner_id, cap_id
        self.p0, self.T0 = float(p0), float(T0)
        self.r_fuel, self.V_plenum = float(r_fuel), float(V_plenum)
        self.T_plenum = None if T_plenum is None else float(T_plenum)
        self.p = self.p0
        self.step = None  # step of the last update
        self.nR = None    # set at the first update, when the measures exist

    def _integral(self, expr, ds):
        form = dolfinx.fem.form(expr * ds)
        return self.mesh.comm.allreduce(dolfinx.fem.assemble_scalar(form))

    def _setup(self, ds_tags):
        x, n = ufl.SpatialCoordinate(self.mesh), ufl.FacetNormal(self.mesh)
        self.ds = ds_tags[self.inner_id]
        self.H0 = -self._integral(n[0], self.ds)
        self.A_bore = -self._integral(ufl.pi * x[0] ** 2 * n[0], self.ds) / self.H0  # π Ri²
        V0 = self.volume()
        self.nR = self.p0 * self._inverse_temperature_volume(V0, self.T0)
        print(f"  [INFO] Gas: V0 = {V0:.4e} m^3, H0 = {self.H0:.4e} m, nR = {self.nR:.4e} J/K")
        if self.cap_id is not None:
            A_cap = self._integral(2.0 * ufl.pi * x[0], ds_tags[self.cap_id])
            self.cap_ratio = self.A_bore / A_cap
            print(f"  [INFO] Gas: cap load = {self.cap_ratio:.4f} · p")

    def volume(self, u=None):
        """Gas volume (m^3); u = None gives the undeformed volume."""
        x, n = ufl.SpatialCoordinate(self.mesh), ufl.FacetNormal(self.mesh)
        if u is None:
            r, dz = x[0], n[0]
        else:
            r = x[0] + u[0]
            dz = n[0] * (1.0 + u[1].dx(1)) - n[1] * u[1].dx(0)
        return -self._integral(ufl.pi * r**2 * dz, self.ds) - np.pi * self.r_fuel**2 * self.H0 + self.V_plenum

    def _inverse_temperature_volume(self, V, T_gas):
        """Σ V_i / T_i (m^3/K), so that p = nR / Σ V_i / T_i."""
        if self.T_plenum is None:
            return V / T_gas
        return (V - self.V_plenum) / T_gas + self.V_plenum / self.T_plenum

    def update(self, step, ds_tags, u, T=None):
        """Gas pressure (Pa) for the displacement u and temperature field T, once per step."""
        if self.nR is None:
            self._setup(ds_tags)
        if self.step == step:
            return self.p
        V = self.volume(u)
        if T is None:
            T_gas = self.T0
        else:
            one = dolfinx.fem.Constant(self.mesh, PETSc.ScalarType(1.0))
            T_gas = self._integral(T, self.ds) / self._integral(one, self.ds)
        self.p, self.step = self.nR / self._inverse_temperature_volume(V, T_gas), step
        print(f"  [INFO] Gas: T_gas = {T_gas:.1f} K, V = {V:.4e} m^3 → p = {self.p / 1e6:.4f} MPa")
        return self.p

    def traction(self, region_id):
        """Normal traction (Pa) on the inner surface (-p) or on the cap (axial tension)."""
        return -self.p if region_id == self.inner_id else self.p * self.cap_ratio
