# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

from z3st.core.solver import as_bool

MODEL_NAMES = ("thermal", "mechanical", "damage", "cluster",
               "plasticity", "contact", "porosity", "cohesive")

# Constitutive routes that cannot share a mechanical solve with the cohesive
# phase-field model: it owns its own mixed (u, eigenstrain) unknown and its own
# variational step, so there is no displacement-only solve left for them to
# augment. "damage" additionally competes for the same phase field.
_COHESIVE_CONFLICTS = ("damage", "plasticity")


class Config:
    """
    Configuration manager for Z3ST simulations.

    Parses the user input YAML and initializes the global configuration used by
    the other modules. Loads:

    * active physical models (thermal, mechanical, gap conductance)
    * solver settings (linear/non-linear, tolerances, coupling scheme)
    * paths for geometry, mesh, and boundary conditions
    * number of time steps
    """

    def __init__(self, input_file):
        """
        Initialize the Config class from a YAML input dictionary.

        Parameters
        ----------
        input_file : dict
            Parsed YAML configuration file containing all simulation parameters.
        """
        print("__Config initializer__")

        self.input_file = input_file

        # --. Active models --..
        # A switch may be a bool or a configuration block; a non-empty block is on.
        models = self.input_file.get("models", {})
        self.on = {name: bool(models.get(name, False)) for name in MODEL_NAMES}

        if self.on["cohesive"]:
            if not self.on["mechanical"]:
                raise ValueError(
                    "models.cohesive requires models.mechanical: true "
                    "(the cohesive model is a mechanical constitutive route)."
                )
            clash = [n for n in _COHESIVE_CONFLICTS if self.on[n]]
            if clash:
                raise ValueError(
                    f"models.cohesive cannot be combined with {clash}. "
                    f"The cohesive phase-field model replaces the displacement-only "
                    f"mechanical step and owns the phase field itself."
                )

        # --. Fission-gas behaviour via SCIANTIX coupling (default OFF) --..
        # ``models.fission_gas`` may be a bool or a block:
        #   fission_gas:
        #     enabled: true
        #     lib: /path/to/libsciantix.so       # else $SCIANTIX_LIB
        #     initial_conditions: input_initial_conditions.txt
        #     energy_per_fission: 3.2e-11        # J/fission (≈ 200 MeV)
        # SCIANTIX also reads input_settings.txt from the run directory.
        fg = models.get("fission_gas", False)
        if fg is True:
            fg = {"enabled": True}            # bare "fission_gas: true" shorthand
        elif not isinstance(fg, dict):
            fg = {"enabled": bool(fg)}         # any other scalar (False/0/None)
        self.on["fission_gas"] = bool(fg.get("enabled", False))
        self.sciantix_lib = fg.get("lib", None)
        # A path, or false to skip the seeding (SciantixField takes None for that).
        _ic = fg.get("initial_conditions", "input_initial_conditions.txt")
        self.sciantix_ic = None if _ic in (False, None) else str(_ic)
        self.sciantix_energy_per_fission = float(fg.get("energy_per_fission", 3.2e-11))

        gap_config = self.input_file.get("models", {}).get("gap_conductance", {})
        self.gap_model = gap_config.get("type", None)
        self.h_gap_value = float(gap_config.get("value", 0.0))
        self.gap_surface_a = gap_config.get("surface_a", "lateral_1")
        self.gap_surface_b = gap_config.get("surface_b", "inner_2")

        # Contact-coupled gap conductance (Todreas & Kazimi, Nuclear Systems I,
        # 3rd ed., Eq. 8.141/8.142): on gap closure a contact term proportional
        # to the pellet-clad contact pressure is added to the open-gap value.
        cc = gap_config.get("contact_coupling", {})
        self.gap_contact_coupling = bool(cc.get("enabled", False))
        self.gap_meyer_hardness = float(cc.get("meyer_hardness", 9.65e8))   # Pa (Zircaloy ~ 14e4 psi)
        self.gap_contact_thickness = float(cc.get("gas_thickness", 4.0e-6))  # m (roughness-based gas space on contact)

        # Under-relaxation of the gap conductance between staggered iterations
        # (h ← ω·h_new + (1−ω)·h_prev). 1.0 = off.
        self.gap_relax = float(gap_config.get("relax", 1.0))
        
        # --. Paths --..
        self.geometry_path = self.input_file.get("geometry_path", None)
        self.mesh_path = self.input_file.get("mesh_path", None)
        self.boundary_conditions_path = self.input_file.get("boundary_conditions_path", None)
        self.n_steps = self.input_file.get("n_steps", 10)
        # Normalised to lowercase ("2D" → "2d"). Downstream regime branches
        # assume one of these values.
        self.regime = self.input_file.get("regime", "2d").lower()
        valid_regimes = {"1d", "2d", "3d", "axisymmetric", "beam"}
        if self.regime not in valid_regimes:
            raise ValueError(
                f"Invalid regime '{self.regime}'. Must be one of {sorted(valid_regimes)}."
            )
        # The porosity forms carry no
        # 2*pi*r weight, so in r-z they would drop the v_r*p/r term of the
        # divergence. Weight both the SUPG and the DG forms to lift this.
        if self.on.get("porosity", False) and self.regime == "axisymmetric":
            raise ValueError("Porosity migration is not implemented in the axisymmetric regime.")
        if self.regime == "beam":
            self._check_beam_input()

        print(f"  → Geometry            : {self.geometry_path}")
        print(f"  → Mesh                : {self.mesh_path}")
        print(f"  → Boundary conditions : {self.boundary_conditions_path}")
        print(f"  → Time steps          : {self.n_steps}")
        print(f"  → Regime              : {self.regime}")
        print(f"  → Models active       :")
        for model, active in self.on.items():
            print(f"      {model:<10} → {'ON' if active else 'OFF'}")
        print(f"  → Gap conductance     : {self.gap_model} (value = {self.h_gap_value})")
        print("\n")

    def _check_beam_input(self):
        """Refuse the options ``regime: beam`` does not implement (models/beam_model.py)
        and set ``self.beam_cfg`` from the ``beam:`` block of input.yaml."""
        mech = self.input_file.get("mechanical", {})
        others = [name for name, active in self.on.items() if active and name not in ("mechanical", "thermal")]
        if others or not self.on["mechanical"]:
            raise ValueError(
                f"regime beam implements models.mechanical and thermal only (got {others or 'mechanical off'})."
            )
        if mech.get("solver") != "linear" or mech.get("linear_solver") != "direct_mumps":
            raise ValueError("regime beam requires mechanical.solver: linear and linear_solver: direct_mumps.")
        if as_bool(mech.get("remove_rigid_nullspace", False)) or float(mech.get("gravity", 0.0)) != 0.0:
            raise ValueError("regime beam does not implement remove_rigid_nullspace or gravity.")
        if self.input_file.get("time_adaptivity", {}).get("enabled", False):
            raise ValueError("regime beam does not implement time_adaptivity.")

        cfg = dict(self.input_file.get("beam") or {})
        unknown = set(cfg) - {"theory", "shear_coefficient", "thermal_shear", "temperature"}
        if unknown:
            raise ValueError(f"beam: unknown keys {sorted(unknown)}.")
        cfg["theory"] = str(cfg.get("theory", "timoshenko")).lower()
        cfg["order"] = int(mech.get("order", 3))   # degree of w; u_z and theta P2
        cfg["shear_coefficient"] = float(cfg.get("shear_coefficient", 0.5))
        cfg["thermal_shear"] = as_bool(cfg.get("thermal_shear", False))
        if cfg["theory"] not in ("timoshenko", "euler"):
            raise ValueError("beam.theory: timoshenko or euler.")
        if cfg["order"] not in (2, 3):
            raise ValueError("regime beam: mechanical.order 3 (w P3, u_z and theta P2) or 2 (all P2).")
        if cfg["theory"] == "euler" and cfg["order"] != 3:
            raise ValueError("beam.theory euler needs mechanical.order 3 (w' and theta in the same space).")
        if cfg["thermal_shear"] and (cfg["theory"] != "timoshenko" or cfg.get("temperature") is None
                                     or self.on["thermal"]):
            raise ValueError("beam.thermal_shear needs theory timoshenko, beam.temperature and models.thermal off.")
        self.beam_cfg = cfg
