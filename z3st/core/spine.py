# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

import importlib
import inspect
import sys
from typing import Any

import dolfinx
import ufl
import numpy as np
import yaml
from mpi4py import MPI

from z3st.core.config import Config
from z3st.core.finite_element_setup import FiniteElementSetup
from z3st.core.mesh import load_mesh
from z3st.core.mesh.manager import MeshManager
from z3st.core.solver import Solver
from z3st.models.contact_model import ContactModel
from z3st.models.cracking_model import CrackingModel
from z3st.models.creep_model import CreepModel
from z3st.models.damage_model import DamageModel
from z3st.models.cohesive_model import CohesiveModel
from z3st.models.gap_model import GapModel
from z3st.models.mechanical_model import MechanicalModel
from z3st.models.thermal_model import ThermalModel
from z3st.models.cluster_dynamic_model import ClusterDynamicsModel
from z3st.models.plasticity_model import PlasticityModel
from z3st.models.porosity_migration_model import PorosityMigrationModel


class Spine(
    Config, FiniteElementSetup, Solver, ThermalModel, MechanicalModel, GapModel, ContactModel, DamageModel, CohesiveModel, ClusterDynamicsModel, PlasticityModel, CreepModel, CrackingModel, PorosityMigrationModel
):
    """Main Z3ST simulation driver."""

    def __init__(self, input_file, mesh_file, geometry):

        self.current_step = 0

        mesh, cell_tags, facet_tags = load_mesh(mesh_file, comm=MPI.COMM_WORLD)

        self.mgr = MeshManager(mesh, cell_tags, facet_tags, geometry=geometry)
        self.mgr.summary()

        # Store references
        self.mesh = self.mgr.mesh
        self.cell_tags = self.mgr.cell_tags
        self.facet_tags = self.mgr.facet_tags
        self.label_map = self.mgr.label_map
        self.geometry = self.mgr.geometry
        self.geometry_type = self.mgr.geometry_type
        self.area = getattr(self.mgr, "area", 0.0)
        self.perimeter = getattr(self.mgr, "perimeter", 0.0)
        self.inner_radius = getattr(self.mgr, "inner_radius", 0.0)
        self.normal = self.mgr.normal
        self.tdim = self.mgr.tdim
        self.fdim = self.mgr.fdim

        # Initialize modules
        Config.__init__(self, input_file)
        FiniteElementSetup.__init__(self)
        Solver.__init__(self)

        # Initialize models
        if self.on.get("thermal", False):
            ThermalModel.__init__(self)
        if self.on.get("mechanical", False):
            MechanicalModel.__init__(self)
        if self.on.get("contact", False):
            ContactModel.__init__(self)
        if self.on.get("damage", False):
            DamageModel.__init__(self)
        if self.on.get("cohesive", False):
            CohesiveModel.__init__(self)
        if self.on.get("cluster", False):
            ClusterDynamicsModel.__init__(self)
        if self.on.get("plasticity", False):
            PlasticityModel.__init__(self)
        if self.on.get("porosity", False):
            PorosityMigrationModel.__init__(self)

    def parameters(self, lhr):
        # Gravity body force (m/s²), opt-in via mechanical.gravity
        self.g = float(self.input_file.get("mechanical", {}).get("gravity", 0.0))
        self.lhr = lhr
        # Rescale the elastic constants
        if getattr(self, "materials", None):
            self.update_cracking()

    def resolve_function(self, path: str):
        module_path, func_name = path.rsplit(".", 1)
        mod = importlib.import_module(module_path)
        return getattr(mod, func_name)

    def call_material_function(self, func, T, material):
        """Call a material hook with optional material/model state-bus args.

        """
        try:
            params = inspect.signature(func).parameters
        except (TypeError, ValueError):
            return func(T)

        kwargs = {}
        if "material" in params:
            kwargs["material"] = material
        if "model" in params:
            kwargs["model"] = self
        return func(T, **kwargs)

    def load_materials(self, **materials):
        print(f"[spine.load_materials]")

        self.materials = {}
        
        lc = getattr(self, "dmg_cfg", {}).get("lc")

        for name, mat in materials.items():
            print(f"Material loaded: {name}")

            if "E" in mat and "nu" in mat:
                # E and/or nu may be a symbolic "module.func" card; the derived
                # elastic constants are then built as UFL expressions in the T
                # field by initialize_fields (T does not exist yet here).
                # NOTE: symbolic E/nu is not yet compatible with the per-step
                # cracking rescale.
                def _is_symbolic(v):
                    if not isinstance(v, str):
                        return False
                    try:
                        float(v)
                        return False
                    except ValueError:
                        return True
                E_sym = _is_symbolic(mat["E"])
                nu_sym = _is_symbolic(mat["nu"])
                if E_sym:
                    print(f"  → E defined as symbolic function: {mat['E']}")
                    mat["_E_func"] = self.resolve_function(mat["E"])
                else:
                    mat["E"] = float(mat["E"])
                if nu_sym:
                    print(f"  → nu defined as symbolic function: {mat['nu']}")
                    mat["_nu_func"] = self.resolve_function(mat["nu"])
                else:
                    mat["nu"] = float(mat["nu"])
                if E_sym or nu_sym:
                    print(f"  → '{name}': elastic constants deferred to UFL(T)")
                else:
                    mat["lmbda"] = mat["E"] * mat["nu"] / ((1 + mat["nu"]) * (1 - 2 * mat["nu"]))
                    mat["G"] = mat["E"] / (2 * (1 + mat["nu"]))
                    mat["bulk_modulus"] = mat["E"] / (3 * (1 - 2 * mat["nu"]))
            else:
                print(
                    f"  [INFO] '{name}' has no elasticity parameters — skipping mechanical properties."
                )

            if "k" in mat:
                if isinstance(mat["k"], dict) and \
                        str(mat["k"].get("type", "")).lower() in ("neural_network", "nn"):
                    print(f"  → k defined as neural network: {mat['k'].get('weights')}")
                    from z3st.models.nn_conductivity import load_from_card
                    mat["_k_model"] = load_from_card(mat["k"])
                elif isinstance(mat["k"], dict) and \
                        str(mat["k"].get("type", "")).lower() in ("gpr", "gaussian_process"):
                    print(f"  → k defined as Gaussian-process model: "
                          f"{mat['k'].get('model', mat['k'].get('path'))}")
                    from z3st.models.gpr_conductivity import load_from_card
                    mat["_k_model"] = load_from_card(mat["k"], material=mat)
                elif isinstance(mat["k"], dict) and \
                        str(mat["k"].get("type", "")).lower() in ("magni", "magni_mox"):
                    print("  → k defined as Magni MA-MOX data-driven model")
                    from z3st.models.magni_conductivity import load_from_card
                    mat["_k_model"] = load_from_card(mat["k"], material=mat)
                elif isinstance(mat["k"], str):
                    print(f"  → k defined as symbolic function: {mat['k']}")
                    k_func = self.resolve_function(mat["k"])
                    mat["_k_func"] = k_func
                else:
                    print(f"  → k defined as constant: {mat['k']}")
            else:
                print(f"  → k not defined for {name}")

            sigma_c = mat.get("sigma_c")
            Gc = mat.get("Gc")

            # YAML quirk: scientific notation without explicit +/- in the exponent
            # (e.g. `1.0e9`) is parsed as a string, not a float. A symbolic Gc
            # string (e.g. "module.func") fails the float() and keeps its string
            # form for the resolver below.
            if isinstance(sigma_c, str):
                try:
                    sigma_c = float(sigma_c)
                    mat["sigma_c"] = sigma_c
                except ValueError:
                    pass  # leave as-is (no symbolic sigma_c path is currently used)
            if isinstance(Gc, str):
                try:
                    Gc = float(Gc)
                    mat["Gc"] = Gc
                except ValueError:
                    pass  # "module.func" symbolic path, handled below

            if "Gc" in mat:
                if isinstance(mat["Gc"], str):
                    print(f"  → Gc defined as symbolic function: {mat['Gc']}")
                    Gc_func = self.resolve_function(mat["Gc"])
                    mat["_Gc_func"] = Gc_func
                else:
                    print(f"  → Gc defined as constant: {mat['Gc']}")
            else:
                print(f"  → Gc not defined for {name}")

            # Cohesive fracture prescribes the strength surface directly, so
            # p_c/tau_c are read from the card and never derived from lc.
            if self.on.get("cohesive", False) and "p_c" in mat:
                if "_Gc_func" in mat:
                    raise ValueError(
                        f"Material '{name}': the cohesive model needs a numeric Gc "
                        f"(the strain-hardening check ell <= ell_ch/4 is evaluated "
                        f"on scalars); a symbolic Gc is not supported."
                    )
                for key in ("Gc", "p_c", "tau_c"):
                    if key in mat:
                        mat[key] = float(mat[key])
                print(f"  → cohesive strength: p_c = {mat['p_c']:.3e} Pa"
                      + (f", tau_c = {mat['tau_c']:.3e} Pa" if "tau_c" in mat else ""))

            dmg_type = getattr(self, "dmg_cfg", {}).get("type")

            if lc:
                if sigma_c is not None or (
                    Gc is not None and isinstance(Gc, (int, float, np.floating, np.integer))
                ):
                    # The Gc ↔ sigma_c identities below need a numeric Young's
                    # modulus.
                    if not isinstance(mat.get("E"), (int, float, np.floating, np.integer)):
                        raise ValueError(
                            f"Material '{name}': the Gc <-> sigma_c conversion "
                            "requires a numeric E on the card; a symbolic "
                            "(temperature-dependent) E cannot be combined with "
                            "lc + sigma_c/Gc. Provide Gc AND sigma_c explicitly "
                            "instead."
                        )
                if sigma_c is not None:
                    if dmg_type == "AT2":
                        Gc = (256/27) * lc * (sigma_c**2) / mat["E"]
                        print(f"  - Material '{name}': Gc (AT2) from sigma_c = {sigma_c:.2e} Pa")

                    elif dmg_type == "AT1":
                        Gc = (8/3) * lc * (sigma_c**2) / mat["E"]
                        print(f"  - Material '{name}': Gc (AT1) from sigma_c = {sigma_c:.2e} Pa")

                    mat["Gc"] = float(Gc)

                elif Gc is not None and isinstance(Gc, (int, float, np.floating, np.integer)):
                    if dmg_type == "AT2":
                        sigma_c = ((27 * mat["E"] * Gc) / (256 * lc))**0.5
                        print(f"  - Material '{name}': sigma_c (AT2) from Gc = {Gc:.2f} J/m2")

                    elif dmg_type == "AT1":
                        sigma_c = ((3 * mat["E"] * Gc) / (8 * lc))**0.5
                        print(f"  - Material '{name}': sigma_c (AT1) from Gc = {Gc:.2f} J/m2")

                    mat["sigma_c"] = float(sigma_c)

            constitutive_mode = mat.get("constitutive", "lame").lower()
            mat["constitutive_mode"] = constitutive_mode
            print(f"  → constitutive model: {constitutive_mode}")

            if self.on.get("plasticity", False) and constitutive_mode == "lame" \
                    and "yield_strength" in mat:
                mat["constitutive_mode"] = "plasticity"
                constitutive_mode = "plasticity"
                print(f"  → constitutive model promoted to: plasticity (yield_strength present)")

            # Plasticity and damage are not supported together. The J2 stress is
            # degraded by g(d), but the plastic work does not enter the crack
            # driving force psi+, and the return map does not subtract the
            # eigenstrain. The combination therefore runs without being a
            # ductile-fracture model, which is worse than refusing it. Mirrors
            # the creep guard below.
            if constitutive_mode == "plasticity" and self.on.get("damage", False):
                raise ValueError(
                    f"Material '{name}': plasticity cannot be combined with damage. "
                    f"The plastic work does not drive the phase field, so the "
                    f"combination is not a ductile-fracture model. Switch one off."
                )

            # Material inelastic eigenstrain
            # A material card may expose an ``eigenstrain`` callable "module.func"
            # It is resolved here and consumed by MechanicalModel.eigenstrain
            if isinstance(mat.get("eigenstrain"), str):
                print(f"  → eigenstrain defined as callable: {mat['eigenstrain']}")
                mat["_eigenstrain_func"] = self.resolve_function(mat["eigenstrain"])

            # Radial power form factor f(r, bu), source-bus analogue of the eigenstrain callable
            # Resolved here and consumed by set_power
            if isinstance(mat.get("radial_profile"), str):
                print(f"  → radial_profile defined as callable: {mat['radial_profile']}")
                mat["_radial_profile_func"] = self.resolve_function(mat["radial_profile"])

            # Axial power form factor f(z)
            if isinstance(mat.get("axial_profile"), str):
                print(f"  → axial_profile defined as callable: {mat['axial_profile']}")
                mat["_axial_profile_func"] = self.resolve_function(mat["axial_profile"])

            if mat.get("cracking") is not None:
                if str(mat["cracking"]).lower() != "isotropic":
                    raise ValueError(
                        f"Material '{name}': cracking model '{mat['cracking']}' unknown "
                        f"(only 'isotropic' is implemented)."
                    )
                for key in ("cracking_lhr0", "cracking_n0", "cracking_n_inf", "cracking_tau"):
                    if key in mat:
                        mat[key] = float(mat[key])
                if "lmbda" in mat:
                    mat["lmbda"] = dolfinx.fem.Constant(
                        self.mesh, dolfinx.default_scalar_type(mat["lmbda"]))
                    mat["G"] = dolfinx.fem.Constant(
                        self.mesh, dolfinx.default_scalar_type(mat["G"]))
                print(f"  → cracking: Isotropic softening "
                      f"(LHR0 = {float(mat.get('cracking_lhr0', 5.0e3))/1e3:.1f} kW/m, "
                      f"n_inf = {float(mat.get('cracking_n_inf', 12.0)):.0f})")

            if mat.get("creep") is not None:
                if str(mat["creep"]).lower() != "norton":
                    raise ValueError(
                        f"Material '{name}': creep model '{mat['creep']}' unknown "
                        f"(only 'norton' is implemented)."
                    )
                for key in ("creep_A0", "creep_n", "creep_Q"):
                    if key not in mat:
                        raise ValueError(f"Material '{name}': creep requires '{key}'.")
                    mat[key] = float(mat[key])
                # Optional irradiation creep ε̇_irr = B·φ·σ_eq: both keys or neither.
                has_B, has_phi = "creep_irr_B" in mat, "fast_flux" in mat
                if has_B != has_phi:
                    raise ValueError(
                        f"Material '{name}': irradiation creep requires BOTH "
                        f"'creep_irr_B' and 'fast_flux' (got only one)."
                    )
                if has_B:
                    mat["fast_flux"] = float(mat["fast_flux"])
                    try:
                        mat["creep_irr_B"] = float(mat["creep_irr_B"])
                        print(f"  → irradiation creep: B = {mat['creep_irr_B']:.3e} Pa^-1/(n/m^2), "
                              f"phi = {mat['fast_flux']:.3e} n/(m^2.s)")
                    except ValueError:
                        # "module.func": B(T), called like the other card hooks.
                        mat["_creep_irr_B_func"] = self.resolve_function(mat["creep_irr_B"])
                        print(f"  → irradiation creep: B = {mat['creep_irr_B']}(T), "
                              f"phi = {mat['fast_flux']:.3e} n/(m^2.s)")
                if constitutive_mode != "lame":
                    raise ValueError(
                        f"Material '{name}': creep is only supported with the "
                        f"'lame' constitutive route (got '{constitutive_mode}')."
                    )
                if (self.on.get("damage", False) or self.on.get("plasticity", False)
                        or self.on.get("cohesive", False)):
                    raise ValueError(
                        "Creep cannot yet be combined with damage, plasticity or "
                        "cohesive fracture in the same run."
                    )
                # Creep calculated on the quadrature points of the mechanical residual:
                # the measures (Solver._build_measures) and the writer projection use this degree.
                if self.q_degree is None:
                    self.q_degree = 2 * int(self.input_file.get("mechanical", {}).get("order", 1)) + 1

                print(f"  → creep: Norton, A0 = {mat['creep_A0']:.3e} Pa^-n/s, "
                      f"n = {mat['creep_n']:.2f}, Q = {mat['creep_Q']:.3e} J/mol")

            # Without T_ref the thermal eigenstrain alpha*(T - T_ref) is dropped
            # silently (MechanicalModel.eigenstrain), and the initial
            # temperature falls back to T_ref when T_initial is absent.
            if "alpha" in mat and "T_ref" not in mat:
                raise ValueError(f"Material '{name}': 'alpha' requires 'T_ref'.")
            if self.on.get("thermal", False) and "T_initial" not in mat and "T_ref" not in mat:
                raise ValueError(
                    f"Material '{name}': the thermal model needs 'T_initial' or 'T_ref'."
                )

            mat["__label__"] = name
            self.materials[name] = mat
            # Full per-key material dump only under --debug
            if "--debug" in sys.argv:
                for k in sorted(mat.keys()):
                    v = mat[k]
                    print(f"  {k:<15} → {v} ({type(v).__name__})")

    def set_boundary_conditions(self):
        print("\n")
        print("--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---")
        print(f"--. spine - set_boundary_conditions --..")
        print("--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---")
        print("\n")

        with open(self.input_file["boundary_conditions_path"], "r") as f:
            print(
                f"Loading boundary conditions from '{self.input_file['boundary_conditions_path']}'"
            )
            self.boundary_conditions = yaml.safe_load(f)

        if self.on.get("thermal", False): self.set_thermal_boundary_conditions(self.V_t)
        # Under the cohesive route the displacement lives in the first block of
        # the mixed space, so its BCs must be built on that subspace.
        if self.on.get("mechanical", False):
            self.set_mechanical_boundary_conditions(
                self.W.sub(0) if self.on.get("cohesive", False) else self.V_m
            )
        if self.on.get("damage", False) or self.on.get("cohesive", False):
            self.set_damage_boundary_conditions(self.V_d)

    def initialize_fields(self):
        print(f"[spine.initialize_fields]")

        self.q_third = None
        self.burnup = None
        self.fluence = None

        # Fast fluence state field (n/m2), one value per cell. A material with a
        # ``fast_flux`` on its card accumulates it (see update_state); material
        # hooks read it as ``model.fluence``.
        if any("fast_flux" in m for m in self.materials.values()):
            self.fluence = dolfinx.fem.Function(
                dolfinx.fem.functionspace(self.mesh, ("DG", 0)), name="Fluence")
            self.fluence.x.array[:] = 0.0
            print("Initialized fast fluence field (fast_flux on a material card).")
        self.gas_swelling = None      # SCIANTIX total gaseous swelling ΔV/V (eigenstrain bus)
        self.fg_fields = None         # dict of per-dof FG concentration Functions (at/m^3, output)
        self.sciantix_field = None    # the per-dof SciantixField driver
        # Lumped gas pressure of a coated particle (models.particle_gas; default off)
        self.particle_gas = None
        gas_cfg = self.input_file.get("models", {}).get("particle_gas")
        if gas_cfg:
            from z3st.models.particle_gas import ParticleGas
            self.particle_gas = ParticleGas(
                gas_cfg, self.input_file["time"],
                energy_per_fission=self.sciantix_energy_per_fission,
                sciantix_lib=self.sciantix_lib, sciantix_ic=self.sciantix_ic)
        self._sciantix_dofs = None    # V_t dof indices the field covers
        self.T = None
        self.u = None
        self.D = None
        self.c = None
        self.porosity = None

        # Temperature
        if self.on.get("thermal", False):
            self.q_third = dolfinx.fem.Function(self.V_t, name="q_third")
            self.q_third.x.array[:] = 0.0
            self.set_power()

            # Burnup state field (MWd/kgU). A fissile material accumulates its own
            # local burnup from the deposited fission power (see update_state).
            # Created once, here, and never zeroed. Absent when no material is
            # fissile.
            if any(m.get("fissile", False) for m in self.materials.values()):
                self.burnup = dolfinx.fem.Function(self.V_t, name="Burnup")
                self.burnup.x.array[:] = 0.0
                print("Initialized burnup field (fissile material present).")

                # SCIANTIX gaseous-swelling field (fission-gas coupling, opt-in via
                # models.fission_gas; default off).
                if self.on.get("fission_gas", False):
                    self._init_sciantix_field()

            print("\nInitializing the temperature field...")
            self.T = dolfinx.fem.Function(self.V_t, name="Temperature")
            for name, mat in self.materials.items():
                print(f"  → Setting initial temperature for material: '{name}'")
                dofs = self.mgr.locate_domain_dofs(label=self.label_map[name], V=self.V_t)
                T_init = mat.get("T_initial", mat["T_ref"])
                self.T.x.array[dofs] = T_init
                print(f"    Set {len(dofs)} DOFs to {T_init:.2f} K")

            self.T.x.scatter_forward()
            # Staggered temperature iterate T^k, persistent across steps. Symbolic
            # k(T), E(T), nu(T) below are built on it, so the thermal solve is a
            # Picard iteration within the step and mechanics sees the properties
            # at the current temperature. self.T stays T^n (backward Euler).
            # Outside the staggered loop the two hold the same values.
            self.T_iter = self.T.copy()
            self.T_iter.name = "Temperature_iterate"
            T_vals = self.T.x.array
            print(
                f"  Initial T: min={T_vals.min():.2f} K, max={T_vals.max():.2f} K, mean={T_vals.mean():.2f} K"
            )

        # Displacement
        if self.on.get("mechanical", False):
            print("\nInitializing the displacement field...")
            self.u = dolfinx.fem.Function(self.V_m, name="Displacement")
            self.u.x.array[:] = 0.0
            self.u.x.scatter_forward()
            u_vals = self.u.x.array
            print(
                f"  Initial u: min={u_vals.min():.2e} m, max={u_vals.max():.2e} m, mean={u_vals.mean():.2e} m"
            )

        # Damage variables
        if self.on.get("damage", False):
            print("\nInitializing the damage field...")
            self.D = dolfinx.fem.Function(self.V_d, name="Damage")
            self.D.x.array[:] = 0.0  # undamaged initial state
            # History space: one value per cell (DG0, default), or one per
            # quadrature point of a degree-2 rule (2 x 2 Gauss points on
            # quadrilaterals, 3 on triangles), as in fully integrated FE codes.
            history = str(self.dmg_cfg.get("history", "cell")).lower()
            if history == "quadrature":
                import basix.ufl
                self.H_qdeg = 2
                el_H = basix.ufl.quadrature_element(
                    self.mesh.topology.cell_name(), value_shape=(), degree=self.H_qdeg)
                self.Q_H = dolfinx.fem.functionspace(self.mesh, el_H)
            elif history == "cell":
                self.H_qdeg = None
                self.Q_H = self.Q
            else:
                raise ValueError(
                    f"damage.history must be 'cell' or 'quadrature' (got '{history}').")
            self.H = dolfinx.fem.Function(self.Q_H, name="CrackDrivingForce")
            self.H.x.array[:] = 0.0
            # Optional notch as an initial history field (Borden et al. 2012,
            # used by Ambati et al. 2015): H0 = B * (1 - d / w) within a
            # distance w of the segment [start, end], H being normalised by
            # Gc / (2 lc). Default w = lc / 2, Borden's l0 in this convention.
            notch = self.dmg_cfg.get("notch_history")
            if notch is not None:
                if str(self.dmg_cfg.get("type", "AT2")).upper() != "AT2":
                    raise ValueError("damage.notch_history requires damage.type: AT2.")
                p = np.asarray(notch["start"], dtype=float)
                q = np.asarray(notch["end"], dtype=float)
                B = float(notch.get("B", 1.0e3))
                w = float(notch.get("half_width", 0.5 * float(self.dmg_cfg["lc"])))
                x = ufl.SpatialCoordinate(self.mesh)
                xy = ufl.as_vector([x[0], x[1]])
                pq = ufl.as_vector(list(q - p))
                t = ufl.dot(xy - ufl.as_vector(list(p)), pq) / float(np.dot(q - p, q - p))
                t = ufl.min_value(ufl.max_value(t, 0.0), 1.0)
                r = xy - ufl.as_vector(list(p)) - t * pq
                d = ufl.sqrt(ufl.dot(r, r))
                H0 = ufl.conditional(ufl.lt(d, w), B * (1.0 - d / w), 0.0)
                self.H.interpolate(
                    dolfinx.fem.Expression(H0, self.Q_H.element.interpolation_points))
                print(f"  Notch history: {int(np.count_nonzero(self.H.x.array))} "
                      f"history points with H0 > 0 (B = {B:g}, w = {w:.3e} m)")

        # Cohesive fracture: the mixed (u, eigenstrain) state and its phase
        # field. self.u stays allocated above and is kept as the mirror of the
        # displacement block, so output and get_results are unaffected.
        if self.on.get("cohesive", False):
            print("\nInitializing the cohesive state (u, eigenstrain, alpha)...")
            self.w = dolfinx.fem.Function(self.W, name="CohesiveState")
            self.w.x.array[:] = 0.0
            # Parent-space dof indices of the displacement block, for the
            # mirror into self.u after every solve.
            self._w_u_dofs = np.asarray(
                self.W.sub(0).collapse()[1], dtype=np.int32).ravel()
            self.D = dolfinx.fem.Function(self.V_d, name="Damage")
            self.D.x.array[:] = 0.0
            self.check_strain_hardening()

        # CD variables
        if self.on.get("cluster", False):
            print("\nInitializing the cluster density field...")
            self.c = dolfinx.fem.Function(self.V_c, name="ClusterDensity")
            self.c.x.array[:] = 0.0
            self.c_n = dolfinx.fem.Function(self.V_c, name="ClusterDensity_old")
            self.c_n.x.array[:] = 0.0

            print("\nSetting cluster initial conditions...")
            self.set_cluster_initial_conditions()

        # Porosity variables
        if self.on.get("porosity", False):
            print("\nInitializing the porosity field...")
            self.porosity = dolfinx.fem.Function(self.V_p, name="Porosity")
            self.porosity.x.array[:] = 0.0
            self.porosity_n = dolfinx.fem.Function(self.V_p, name="Porosity_old")
            self.porosity_n.x.array[:] = 0.0

            print("\nSetting porosity initial conditions...")
            self.set_porosity_initial_conditions()

        # Material properties
        for name, mat in self.materials.items():
            if "_k_func" in mat and self.T:
                k_func = mat["_k_func"]
                mat["k"] = self.call_material_function(k_func, self.T_iter, mat)
                print("\nk expression for", name, "→", mat["k"])

            # Data-driven conductivity
            if "_k_model" in mat and self.T is not None:
                k_fn = dolfinx.fem.Function(self.V_t, name=f"k_model_{name}")
                k_fn.x.array[:] = mat["_k_model"](self.T.x.array)
                k_fn.x.scatter_forward()
                mat["k"] = k_fn
                print(f"\nk data-driven field for {name} → Function on V_t "
                      f"(min={k_fn.x.array.min():.3f}, max={k_fn.x.array.max():.3f} W/m/K)")

            # Porosity-dependent conductivity
            if mat.get("thermal_conductivity_model") == "kato_porosity" and self.T is not None:
                k_fn = dolfinx.fem.Function(self.V_t, name=f"k_porosity_{name}")
                mat["k"] = k_fn
                print(f"\nInitialized porosity-dependent thermal conductivity field for {name}")

            # Temperature-dependent elastic constants: build lmbda/G/bulk_modulus
            # as UFL expressions in the staggered iterate T_iter, so the
            # per-iteration T propagates by reference into both the mechanical
            # form and the (pre-compiled) output-writer stress expression.
            if "_E_func" in mat or "_nu_func" in mat:
                if getattr(self, "T", None) is None:
                    raise ValueError(
                        f"Material '{name}': temperature-dependent E/nu requires an "
                        f"active thermal field (set models.thermal: true)."
                    )
                E_T = self.call_material_function(mat["_E_func"], self.T_iter, mat) if "_E_func" in mat else mat["E"]
                nu_T = self.call_material_function(mat["_nu_func"], self.T_iter, mat) if "_nu_func" in mat else mat["nu"]
                mat["lmbda"] = E_T * nu_T / ((1 + nu_T) * (1 - 2 * nu_T))
                mat["G"] = E_T / (2 * (1 + nu_T))
                mat["bulk_modulus"] = E_T / (3 * (1 - 2 * nu_T))
                print(f"\nE/nu expression for {name} → lmbda, G built as UFL(T)")

            if "_Gc_func" in mat:
                Gc_func = mat["_Gc_func"]
                mat["Gc"] = Gc_func(self.mesh)
                print("\nGc expression for", name, "→", mat["Gc"])

                # Calculate sigma_c from Gc using UFL/dolfinx compatible operations
                lc = getattr(self, "dmg_cfg", {}).get("lc")
                dmg_type = getattr(self, "dmg_cfg", {}).get("type")
                
                if dmg_type == "AT2" and "E" in mat:
                    mat["sigma_c"] = ufl.sqrt((27 * mat["E"] * mat["Gc"]) / (256 * lc))
                    print(f"  - Material '{name}': sigma_c (AT2) evaluated from Gc expression")

                if dmg_type == "AT1" and "E" in mat:
                    mat["sigma_c"] = ufl.sqrt((3 * mat["E"] * mat["Gc"]) / (8 * lc))
                    print(f"  - Material '{name}': sigma_c (AT1) evaluated from Gc expression")

        if self.on.get("porosity", False):
            self.update_porosity_dependent_properties(self.T, self.porosity)


    def material_mean(self, fn, name, integral=False):
        """Weighted FE mean of ``fn`` over material ``name``,

            ∫_Ωm w fn dx / ∫_Ωm w dx,   w = 2πr (axisymmetric) or 1,

        or the integral ∫_Ωm w fn dx itself when ``integral`` is set. Global
        over ranks (``assemble_scalar`` is rank-local, hence the allreduce).
        The forms are compiled once per (Function, material) and consume
        ``fn`` by reference, so a Function updated in place needs no rebuild.
        """
        cache = self.__dict__.setdefault("_material_mean_forms", {})
        key = (id(fn), name)
        if key not in cache:
            x_sc = ufl.SpatialCoordinate(self.mesh)
            w = 2.0 * ufl.pi * x_sc[0] if self.regime == "axisymmetric" else 1.0
            dx_m = ufl.Measure("dx", domain=self.mesh, subdomain_data=self.cell_tags,
                               subdomain_id=self.label_map[name])
            one = dolfinx.fem.Constant(self.mesh, dolfinx.default_scalar_type(1.0))
            vol = self.mesh.comm.allreduce(
                dolfinx.fem.assemble_scalar(dolfinx.fem.form(w * one * dx_m)), op=MPI.SUM)
            cache[key] = (dolfinx.fem.form(w * fn * dx_m), vol)
        form, vol = cache[key]
        val = self.mesh.comm.allreduce(dolfinx.fem.assemble_scalar(form), op=MPI.SUM)
        if integral:
            return val
        return val / vol if vol > 0 else 0.0

    def set_power(self):
        if self.q_third is None:
            return

        print(f"[UPDATING q_third]")
        self.q_third.x.array[:] = 0.0
        if not hasattr(self, "_scratch_shape"):
            self._scratch_shape = dolfinx.fem.Function(self.V_t)

        # Sources add WITHIN a material (fissile + gamma_heating) but not ACROSS
        # materials. q_third is nodal (CG1), and a node on the interface between
        # two materials belongs to both dof sets: a plain += gave it both
        # materials' sources, i.e. twice the value when they agree (liner bonded
        # to a gamma-heated wall: +2-3 % of the deposited power). Such a node now
        # takes the mean over the HEATED materials touching it; a node between a
        # heated and an unheated material keeps the heated value, as before.
        q_sum = np.zeros_like(self.q_third.x.array)
        n_src = np.zeros_like(self.q_third.x.array)
        fissile_names = []

        for name, mat in self.materials.items():
            dofs = self.mgr.locate_domain_dofs(label=self.label_map[name], V=self.V_t)
            q_mat = np.zeros(len(dofs))

            if mat.get("fissile", False):
                print("Fissile material")
                # With `power_density` in the input, self.lhr already is W/m3.
                direct = "power_density" in self.input_file
                q_val = self.lhr if direct else self.lhr / self.area

                # Power form factors. A fissile material may shape its own
                # volumetric source through the callables ``radial_profile``
                # f(r, bu) and/or ``axial_profile`` f(z) (e.g. the chopped
                # cosine). Each callable receives the dof coordinates and the
                # current local burnup. The composite f = f_r·f_z is divided by
                # its weighted FE mean over the material,
                #     mean = ∫_Ωm w f dx / ∫_Ωm w dx,
                # so ∫_Ωm w q''' dx = (LHR/A)·∫_Ωm w dx for any profile: the
                # shaping redistributes the linear heat rate without changing
                # its integral. A nodal mean would not (a rim-peaked profile on a
                # uniform radial grid under-weights the rim and over-generates).
                # Default (no callables): f ≡ 1, the flat source, untouched.
                shape = np.ones(len(dofs))
                rprof = mat.get("_radial_profile_func")
                zprof = mat.get("_axial_profile_func")
                if rprof is not None or zprof is not None:
                    coords = self.V_t.tabulate_dof_coordinates()[dofs]
                    bu_vals = (
                        self.burnup.x.array[dofs]
                        if self.burnup is not None
                        else np.zeros(len(dofs))
                    )
                    if rprof is not None:
                        shape = shape * np.asarray(rprof(coords, bu_vals, mat, model=self), dtype=float)
                    if zprof is not None:
                        shape = shape * np.asarray(zprof(coords, bu_vals, mat, model=self), dtype=float)
                    shape_fn = self._scratch_shape
                    shape_fn.x.array[:] = 0.0
                    shape_fn.x.array[dofs] = shape
                    shape_fn.x.scatter_forward()
                    mean = self.material_mean(shape_fn, name)
                    if mean > 0:
                        shape = shape / mean
                    else:
                        print(f"  [WARNING] power profile on '{name}' has "
                              f"non-positive mean ({mean:.3e}); shaping skipped.")
                        shape = np.ones(len(dofs))

                # Accumulate: multiple sources on the same material (e.g.
                # fissile + gamma_heating below) add.
                q_mat += q_val * shape
                print(f"  q_third += {q_val:.3e} W/m³ × f(r,bu)·f(z) (fissile, weighted mean f = 1)")
                if not direct:
                    print(f"  Heat flux = {self.lhr / self.perimeter:.3e} W/m2")
                # The integrated-power diagnostic needs the final q_third, so
                # it is assembled after the loop over materials.
                fissile_names.append(name)

            if float(mat.get("gamma_heating", 0.0)) > 0.0:
                if self.geometry_type not in ("rect", "cyl", "cylinder", "cyl-cyl", "sphere"):
                    raise ValueError(
                        f"Material '{name}': gamma_heating has no profile for "
                        f"geometry_type='{self.geometry_type}'."
                    )
                q_third_0 = float(mat["gamma_heating"])
                mu = float(mat["mu_gamma"])
                # Reference surface of the cylindrical/spherical decay: the
                # material's own gamma_inner_radius, else the geometry
                # inner_radius. cyl-cyl has two bodies and no single
                # inner_radius, so it needs gamma_inner_radius.
                gamma_Ri = float(mat.get("gamma_inner_radius", self.inner_radius or 0.0))
                if self.geometry_type != "rect" and gamma_Ri == 0.0:
                    raise ValueError(
                        f"Material '{name}': gamma_heating with geometry_type="
                        f"'{self.geometry_type}' needs a non-zero reference radius "
                        f"(K_0(0) and 1/r diverge at r = 0). Set gamma_inner_radius "
                        f"in the card or inner_radius in geometry.yaml."
                    )

                def f(x, q_third_0=q_third_0, mu=mu, gamma_Ri=gamma_Ri):
                    if self.geometry_type == "rect":
                        return q_third_0 * np.exp(-x[0] * mu)
                    elif self.geometry_type in ["cyl", "cylinder", "cyl-cyl"]:
                        import scipy.special as sp

                        if (
                            self.regime == "axisymmetric"
                            or self.regime == "2d"
                        ):
                            # x[0] is the radial coordinate: r in axisymmetric
                            # (x[1] = z), and the cross-section x in 2d, where
                            # the profile is meant to be swept about x = 0.
                            radius = x[0]
                        elif self.regime == "3d":
                            # 3D cartesian case, x[0] = x, x[1] = y
                            radius = np.sqrt(x[0] ** 2 + x[1] ** 2)

                        return q_third_0 * sp.k0(mu * radius) / sp.k0(mu * gamma_Ri)
                    elif self.geometry_type == "sphere":
                        r = np.sqrt(x[0] ** 2 + x[1] ** 2 + x[2] ** 2)
                        return (
                            q_third_0
                            * (gamma_Ri / r)
                            * np.exp(-mu * (r - gamma_Ri))
                        )

                f_func = dolfinx.fem.Function(self.V_t)
                f_func.interpolate(f)
                # Accumulate: fissile + gamma_heating on the same material combine.
                q_mat += f_func.x.array[dofs]

            if np.any(q_mat != 0.0):
                q_sum[dofs] += q_mat
                n_src[dofs] += 1.0

        self.q_third.x.array[:] = q_sum / np.maximum(n_src, 1.0)
        self.q_third.x.scatter_forward()

        unit = {"axisymmetric": "W", "3d": "W", "2d": "W/m",
                "1d": "W/m²"}.get(self.regime, "W")
        
        # Integrated-power diagnostic: the exact FE integral of the source over
        # each fissile material, with the regime weight. For a rod it equals
        # LHR·Lz to round-off for any profile.
        for name in fissile_names:
            P_int = self.material_mean(self.q_third, name, integral=True)
            print(f"  [INFO] Integrated fissile power in {name}: {P_int:.6e} {unit}")

    def update_state(self, dt):
        """Advance each material's own history over a step of ``dt`` seconds.
        Called once per step, after ``set_power`` and *before* the solve, so the
        step sees bu^{n+1} = bu^n + q'''^{n+1}·dt (right-endpoint rule).

        Particle gas: with ``models.particle_gas`` the lumped gas model advances
        and its pressure replaces the traction on its boundary region.

        Fast fluence: a material with ``fast_flux`` (n/(m2 s)) on its card
        accumulates Phi += fast_flux * dt on its cells (field ``fluence``, n/m2).

        Burnup: a fissile material accumulates its local burnup from the deposited
        fission power. The volumetric source ``q_third`` [W/m³] is the energy
        deposited per unit fuel volume per second; dividing by the heavy-metal mass
        density ``ρ·HM_frac`` gives the specific power per unit heavy metal [W/kgU],
        whose time integral is the burnup. The unit conversion W·s/kgU → MWd/kgU
        divides by 86400 s/day × 1e6 W/MW = 8.64e10::

            Δbu = q_third · dt / (ρ · HM_frac · 8.64e10)   [MWd/kgU]

        No feedback is applied here — burnup is only recorded. Downstream
        behaviours that consume it (fuel-k(bu), swelling(bu,T), FGR) read this
        field.
        """
        # Fast fluence: each material adds its own flux times dt on its cells.
        if self.fluence is not None and dt > 0.0:
            for name, mat in self.materials.items():
                if "fast_flux" in mat:
                    cells = self.cell_tags.find(self.label_map[name])
                    self.fluence.x.array[cells] += float(mat["fast_flux"]) * dt
            self.fluence.x.scatter_forward()
            print(f"[update_state] fast fluence max = {self.fluence.x.array.max():.4e} n/m2")

        # Particle gas pressure: the load of this step on its boundary region.
        # ponytail: no rollback of the gas state, add it to snapshot_state for adaptive time steps
        if self.particle_gas is not None and dt > 0.0:
            pressure = self.particle_gas.advance(dt)
            loaded = [bc for bcs in self.traction.values() for bc in bcs
                      if bc["region_name"] == self.particle_gas.region]
            if not loaded:
                raise ValueError(f"particle_gas: no Neumann condition on region "
                                 f"'{self.particle_gas.region}'")
            for bc in loaded:
                bc["raw"] = -pressure
            self.particle_gas.write()

        if self.burnup is None or dt <= 0.0:
            return

        SECONDS_PER_MWD = 8.64e10  # 86400 s/day × 1e6 W/MW

        # Capture burnup at step-start so SCIANTIX gets the (old, new) pair
        bu_old = (self.burnup.x.array[self._sciantix_dofs].copy()
                  if self.sciantix_field is not None else None)

        for name, mat in self.materials.items():
            if not mat.get("fissile", False):
                continue
            rho = mat.get("rho")
            if rho is None:
                print(f"  [update_state] '{name}' is fissile but has no 'rho'; "
                      f"skipping burnup accumulation.")
                continue
            hm = float(mat.get("heavy_metal_fraction", 0.8815))
            dofs = self.mgr.locate_domain_dofs(label=self.label_map[name], V=self.V_t)
            q = self.q_third.x.array[dofs]
            self.burnup.x.array[dofs] += q * dt / (float(rho) * hm * SECONDS_PER_MWD)

        self.burnup.x.scatter_forward()
        # Weighted FE mean per fissile material. With the weighted power
        # normalisation of set_power it equals the flat closed form
        # Σ LHR·dt / (A·ρ·HM·8.64e10) for any power profile.
        for name, mat in self.materials.items():
            if mat.get("fissile", False) and mat.get("rho") is not None:
                print(f"  [INFO] Mean burnup in {name}: "
                      f"{self.material_mean(self.burnup, name):.6e} MWd/kgU")
        print(f"[update_state] burnup max = {self.burnup.x.array.max():.4e} MWd/kgU")

        # --. SCIANTIX gaseous swelling (opt-in; rides the eigenstrain bus) --..
        if self.sciantix_field is not None:
            self._update_sciantix(dt, bu_old)

    def _init_sciantix_field(self):
        """Build the per-dof SCIANTIX field over the fissile region (opt-in coupling).

        One SCIANTIX integration point per ``V_t`` dof of every fissile material,
        seeded from the case's ``input_initial_conditions.txt``. Requires
        ``libsciantix.so`` (``config.sciantix_lib`` or ``$SCIANTIX_LIB``) plus
        ``input_settings.txt`` and ``input_initial_conditions.txt`` in the run
        directory — the same files a SCIANTIX standalone run needs.
        """
        from z3st.coupling.sciantix.sciantix_binding import SciantixField

        dof_lists = [
            self.mgr.locate_domain_dofs(label=self.label_map[name], V=self.V_t)
            for name, mat in self.materials.items() if mat.get("fissile", False)
        ]
        self._sciantix_dofs = (
            np.unique(np.concatenate(dof_lists)) if dof_lists else np.array([], dtype=np.int64)
        )
        # RADAR burnup is MWd/kgU (per kg heavy metal), while the
        # binding's H_BURNUP_OLD/NEW history slots are MWd/kgUO2 — SCIANTIX must
        # see bu·hm or every burnup-driven model runs ~1/hm (≈13%) too burnt.
        n_dofs = (self.V_t.dofmap.index_map.size_local
                  + self.V_t.dofmap.index_map.num_ghosts)
        hm_full = np.full(n_dofs, 0.8815)
        for name, mat in self.materials.items():
            if mat.get("fissile", False):
                dofs = self.mgr.locate_domain_dofs(label=self.label_map[name], V=self.V_t)
                hm_full[dofs] = float(mat.get("heavy_metal_fraction", 0.8815))
        self._sciantix_hm = hm_full[self._sciantix_dofs]
        self.gas_swelling = dolfinx.fem.Function(self.V_t, name="Gaseous swelling")
        self.gas_swelling.x.array[:] = 0.0

        # Per-dof total fission-gas (Xe + Kr) concentration fields [at/m^3], for the
        # Paraview output and the FG plots — one Function per SCIANTIX gas state.
        # Names mirror SciantixField.gas_concentrations() keys.
        self.fg_fields = {
            "produced":       dolfinx.fem.Function(self.V_t, name="FG produced (at_m3)"),
            "in_grain":       dolfinx.fem.Function(self.V_t, name="FG in grain (at_m3)"),
            "grain_boundary": dolfinx.fem.Function(self.V_t, name="FG at grain boundary (at_m3)"),
            "released":       dolfinx.fem.Function(self.V_t, name="FG released (at_m3)"),
        }
        for fn in self.fg_fields.values():
            fn.x.array[:] = 0.0

        n = int(self._sciantix_dofs.size)
        if n == 0:
            print("[sciantix] no fissile dofs; gaseous-swelling field stays zero.")
            return
        print(f"[sciantix] building SCIANTIX field over {n} fissile dofs ...")
        self.sciantix_field = SciantixField(
            n, libpath=self.sciantix_lib, ic_path=self.sciantix_ic
        )
        print("[sciantix] field initialised (library loaded, initial conditions seeded).")

    def _update_sciantix(self, dt, bu_old):
        """Advance every SCIANTIX point by ``dt`` and refresh ``gas_swelling``.

        Local conditions per dof: temperature from ``self.T``; volumetric fission
        rate from the deposited power, ``fission_rate = q_third / E_fission``
        [fiss/m³ s] with ``E_fission`` from ``config.sciantix_energy_per_fission``;
        and the host burnup pair (``bu_old`` captured at step-start, ``bu_new`` the
        just-updated ``self.burnup``) transferred to SCIANTIX (it does not compute
        burnup in a coupling build — Z3ST's RADAR model owns it).
        """
        dofs = self._sciantix_dofs
        T = self.T.x.array[dofs]
        fission_rate = self.q_third.x.array[dofs] / self.sciantix_energy_per_fission
        # Convert MWd/kgU (Z3ST RADAR) → MWd/kgUO2 (SCIANTIX history slots).
        bu_old_uo2 = bu_old * self._sciantix_hm if bu_old is not None else None
        bu_new_uo2 = self.burnup.x.array[dofs] * self._sciantix_hm
        gs = self.sciantix_field.step(dt, T, fission_rate,
                                      burnup_old=bu_old_uo2, burnup_new=bu_new_uo2)
        self.gas_swelling.x.array[dofs] = gs
        self.gas_swelling.x.scatter_forward()
        print(f"[update_state] gaseous swelling max = {self.gas_swelling.x.array.max():.4e} (ΔV/V)")

        # Fission-gas (Xe + Kr) concentration fields for output / FG plots.
        conc = self.sciantix_field.gas_concentrations()
        for key, fn in self.fg_fields.items():
            fn.x.array[dofs] = conc[key]
            fn.x.scatter_forward()
        prod = self.fg_fields["produced"].x.array[dofs]
        rel = self.fg_fields["released"].x.array[dofs]
        fgr = float(rel.sum() / prod.sum()) if prod.sum() > 0 else 0.0
        print(f"[update_state] fission gas: produced max = {prod.max():.4e} at/m³, "
              f"fuel-avg FGR = {fgr:.4f}")

    _SNAPSHOT_FIELDS = (
        "T", "u", "w", "D", "H", "burnup", "fluence", "gas_swelling", "c", "c_n",
        "p", "ep", "p_n", "ep_n",
        "porosity", "porosity_n",
    )  # dolfinx Functions
    _SNAPSHOT_DICTS = ("eps_cr", "_dgamma0")
    _SNAPSHOT_MATERIAL_KEYS = ("E", "nu", "bulk_modulus", "_lhr_max")
    _SNAPSHOT_MATERIAL_CONSTANTS = ("lmbda", "G")

    def snapshot_state(self):
        """Deep-copy every step-level state field so a time step can be rolled
        back and retried at a smaller dt.

        The roster lives in the class constants ``_SNAPSHOT_FIELDS`` /
        ``_SNAPSHOT_DICTS`` / ``_SNAPSHOT_MATERIAL_*``. Captured (only those
        present, per active physics):

        - primary fields T, u, D and the crack-driving history H;
        - the mixed cohesive state w = (u, eigenstrain), when that route is on;
        - the burnup accumulator and the cluster pair c / c_n;
        - the plasticity history p, ep, p_n, ep_n;
        - the per-material creep dicts eps_cr and _dgamma0;
        - per-material cracking scalars (``_lhr_max`` is a running max that
          does not decrease) and the live lmbda/G Constants.

        Not captured: iteration scratch (``_aitken_R_prev``,
        ``_aitken_p_R_prev``, ``_h_gap_prev``); solve_staggered resets those at
        entry.

        Take the snapshot at the very start of a (sub)step, before
        parameters()/set_power()/update_state() run, so ``_lhr_max`` and burnup
        are captured at their last-converged values.
        """
        # Heterogeneous by design: the SCIANTIX entry below is a list, not a dict.
        snap: dict[str, Any] = {"fields": {}, "dicts": {}, "materials": {}}
        for name in self._SNAPSHOT_FIELDS:
            fn = getattr(self, name, None)
            if isinstance(fn, dolfinx.fem.Function):
                snap["fields"][name] = fn.x.array.copy()
        for name in self._SNAPSHOT_DICTS:
            d = getattr(self, name, None)
            if isinstance(d, dict):
                snap["dicts"][name] = {
                    k: v.x.array.copy()
                    for k, v in d.items()
                    if isinstance(v, dolfinx.fem.Function)
                }
        for mname, mat in getattr(self, "materials", {}).items():
            msnap = {k: mat[k] for k in self._SNAPSHOT_MATERIAL_KEYS if k in mat}
            for k in self._SNAPSHOT_MATERIAL_CONSTANTS:
                v = mat.get(k)
                if hasattr(v, "value"):  # live dolfinx Constant
                    msnap[k + ".value"] = float(v.value)
            if msnap:
                snap["materials"][mname] = msnap
        # SCIANTIX per-point C-state (variables/diffusion_modes/history).
        if self.sciantix_field is not None:
            snap["sciantix"] = self.sciantix_field.snapshot()
        return snap

    def restore_state(self, snap):
        """Inverse of :meth:`snapshot_state`: write every captured field, dict
        and material scalar back in place. scatter_forward keeps ghost dofs
        consistent after the in-place array overwrite."""
        for name, arr in snap.get("fields", {}).items():
            fn = getattr(self, name)
            fn.x.array[:] = arr
            fn.x.scatter_forward()
        for name, saved in snap.get("dicts", {}).items():
            d = getattr(self, name)
            for k, arr in saved.items():
                d[k].x.array[:] = arr
                d[k].x.scatter_forward()
        for mname, msnap in snap.get("materials", {}).items():
            mat = self.materials[mname]
            for key, val in msnap.items():
                if key.endswith(".value"):
                    target = mat.get(key[: -len(".value")])
                    if hasattr(target, "value"):
                        target.value = val
                else:
                    mat[key] = val
        if "sciantix" in snap and self.sciantix_field is not None:
            self.sciantix_field.restore(snap["sciantix"])

    def solve(self, max_iters=100, dt=0.0):
        print("\n")
        print("--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---")
        print(f"--. spine - solve --..")
        print("--.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---")
        print("\n")

        print(f"Current step = {self.current_step} | dt = {dt:.2e} s")

        # True on convergence, False if it exhausts max_iter.
        return self.solve_staggered(
            max_iter=max_iters,
            dt=dt,
            rtol_th=self.th_cfg.get("rtol", 1e-6) if self.on.get("thermal") else 1e-6,
            rtol_mech=self.mech_cfg.get("rtol", 1e-6) if self.on.get("mechanical") else 1e-6,
            rtol_dmg=self.dmg_cfg.get("rtol", 1e-6) if hasattr(self, 'dmg_cfg') else 1e-6,
            stag_tol_th=self.th_cfg.get("stag_tol", 1e-4) if self.on.get("thermal") else 1e-4,
            stag_tol_mech=self.mech_cfg.get("stag_tol", 1e-4) if self.on.get("mechanical") else 1e-4,
            stag_tol_dmg=self.dmg_cfg.get("stag_tol", 1e-4) if hasattr(self, 'dmg_cfg') else 1e-4
        )

    def get_results(self):
        if not (self.on.get("mechanical", False) or self.on.get("thermal", False)):
            return

        print("Computing symbolic result fields (strain, stress, ...)")
        self.stress = {}
        self.stress_mech = {}
        self.stress_th = {}
        self.energy_density = {}
        
        if self.on.get("mechanical", False):
            self.strain = self.epsilon(self.u)
        else:
            self.strain = None

        if self.on.get("cohesive", False):
            # tr_eta / dev_eta, not to be confused with the material's p_c.
            u_coh, tr_eta, dev_eta = self.split_state(self.w)

        for name, mat in self.materials.items():
            if self.on.get("cohesive", False):
                # The cohesive stress derives from the undegraded elastic energy
                # evaluated on the elastic strain (eps - eta); the degradation
                # acts on the strength potential, not here.
                self.energy_density[name] = self.psi_cohesive_elastic(
                    self.epsilon(u_coh), tr_eta, dev_eta, mat
                )
                self.stress_mech[name] = self.sigma_cohesive(
                    u_coh, tr_eta, dev_eta, mat)
            elif self.on.get("mechanical", False):
                # Elastic energy uses the elastic strain (eps - alpha*(T - T_ref)*I)
                # so uniform thermal expansion does not appear as stored elastic energy.
                T_field = getattr(self, "T", None) if self.on.get("thermal", False) else None
                self.energy_density[name] = self.elastic_energy_density(self.u, mat, T=T_field)
                self.stress_mech[name] = self.sigma_mech(self.u, mat)
            
            # Same predicate and temperature as the momentum balance, so the
            # written stress includes swelling and material eigenstrains also
            # when the thermal model is off.
            # A card with no E and nu (a thermal-only material) has no stress.
            if "lmbda" in mat and self.applies_eigenstress(mat):
                T_eig = self.T if self.on.get("thermal", False) else None
                self.stress_th[name] = self.sigma_th(T_eig, mat)
                      
            if name in self.stress_mech and name in self.stress_th:
                self.stress[name] = self.stress_mech[name] + self.stress_th[name]
            elif name in self.stress_mech:
                self.stress[name] = self.stress_mech[name]
            elif name in self.stress_th:
                self.stress[name] = self.stress_th[name]
            
            if self.on.get("mechanical", False) and self.creep_active(mat):
                T_field = self.T if self.on.get("thermal", False) else None
                sigma_cr, eps_el_cr = self.creep_output_stress(self.u, mat, T_field)
                self.stress[name] = sigma_cr
                self.energy_density[name] = 0.5 * ufl.inner(sigma_cr, eps_el_cr)

