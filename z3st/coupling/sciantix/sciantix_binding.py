# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST <-> SCIANTIX coupling — Python binding (PROTOTYPE / DRAFT)
# Author: Giovanni Zullo
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Thin ctypes binding to the SCIANTIX C-linkage coupling entry point.

SCIANTIX exposes, for the TRANSURANUS coupling, an ``extern "C"`` API in
``coupling/TUSrcCoupling.h`` (SCIANTIX 2.5)::

    void getSciantixOptions(int options[], double scaling_factors[],
                            double thermochemistry[],
                            ThermochemistrySettings** thermochemistry_settings);
    void callSciantix(int options[], double history[], double variables[],
                      double scaling_factors[], double diffusion_modes[],
                      double thermochemistry[],
                      const ThermochemistrySettings* thermochemistry_settings);

so no new C/C++ is needed beyond compiling SCIANTIX as a SHARED library (see
README.md). This wrapper loads that library, owns the per-point state arrays,
and exposes a single ``advance(dt, T0, T1, fission_rate, ...)`` step returning
the engineering outputs Z3ST consumes: gaseous swelling, burnup, FGR.

Arrays in, arrays out: all state is carried in ``history`` (old/new pairs),
``variables`` and ``diffusion_modes`` between calls. One ``SciantixSolver``
instance == one integration point (e.g. a radial ring).

Supported SCIANTIX version: 2.5 (branch ``pre-release/SCIANTIXv2.5``). Index map
and array sizes checked against that source (``include/MainVariables.h``,
``src/operations/SetVariablesFunctions.C``, ``src/operations/SetVariables.C``,
``src/coupling/TUSrcCoupling.C``, ``src/file_manager/InputReading.C`` and
``Initialization.C``). Earlier versions (2.2) have a different signature and a
positional input format and are not supported any more.

Thermochemistry (``iThermochimica`` > 0, OpenCalphad) is not driven from here:
the thermochemistry array is passed zero-filled and the settings pointer is
whatever SCIANTIX returns (null when the option is off).

Three facts handled in ``load_initial_conditions`` / ``_apply_initialization``:

  1. In coupling mode SCIANTIX does NOT read input_initial_conditions.txt (that is
     standalone-only, file_manager/InputReading.C): the host seeds ``variables[]``
     (grain radius, fuel density, U and Pu content, ...). The file is read by key,
     in the SCIANTIX 2.5 format ``<value(s)>  #  <Key> (<description>)``.
  2. The standalone's one-time ``Initialization()`` (file_manager/Initialization.C),
     also skipped by the coupling entry, sets grain-boundary defaults
     (``variables[25] = 2e13`` unless given, ``[35] = 0.5``, ``[37] = 1.0``) and
     converts the U and Pu vectors from % of heavy atoms to at/m3. Without the
     grain-boundary defaults the intergranular model returns nan.
  3. The same routine projects the initial intragranular gas on the diffusion
     modes. This is done here too, so a point can start from an irradiated state
     (non-zero gas in the grain), not only from fresh fuel.

Burnup ownership: the production design is a -DCOUPLING_TU build, where SCIANTIX
skips its own Burnup()/EffectiveBurnup()/Densification and reads burnup from
history[7] (old) / history[8] (new). The host owns burnup: Z3ST computes it with
its RADAR model and feeds it via ``advance(..., burnup_old=, burnup_new=)``.

Z3ST integration is wired in (SciantixField + spine + materials.sciantix_swelling;
README section 4).
"""

import ctypes
import os

import numpy as np

# --. array sizes (SCIANTIX 2.5, include/MainVariables.h) --..
OPTIONS_SIZE = 40
HISTORY_SIZE = 20
VARIABLES_SIZE = 300
SCALING_FACTORS_SIZE = 20
N_DIFFUSION_MODES = 40
# 18 mode blocks in a plain build, 12 in a -DCOUPLING_TU build (Xe, Kr, He, Xe133).
# The buffer is sized for 18: a COUPLING_TU library uses the first 12 blocks only.
N_MODE_BLOCKS = 18
DIFFUSION_MODES_SIZE = N_MODE_BLOCKS * N_DIFFUSION_MODES
THERMOCHEMISTRY_SIZE = 300

# --. history[] layout — what the HOST writes each step (old/new pairs) --..
# (src/operations/SetVariablesFunctions.C::initializeHistoryVariable)
H_TEMPERATURE_OLD = 0     # (K)            x scaling_factors[4]
H_TEMPERATURE_NEW = 1
H_FISSION_RATE_OLD = 2    # (fiss/m^3 s)   x scaling_factors[5]
H_FISSION_RATE_NEW = 3
H_HYDRO_STRESS_OLD = 4    # (MPa)
H_HYDRO_STRESS_NEW = 5
H_TIME_STEP = 6           # (s) -> physics_variable["Time step"] (SetVariables.C:47)
# Burnup transfer (COUPLING build only): with -DCOUPLING_TU, SCIANTIX SKIPS its own
# Burnup/EffectiveBurnup/Densification (Simulation.C:43) and READS burnup from these
# two history slots instead — old from history[7], new from history[8]
# (SetVariables.C:74). So the HOST owns burnup (Z3ST RADAR model) and feeds it in.
# In a NON-coupling build these slots are Time(h)/step-number (output-only) instead.
H_BURNUP_OLD = 7          # (MWd/kgUO2)  COUPLING_TU build only
H_BURNUP_NEW = 8          # (MWd/kgUO2)  COUPLING_TU build only
H_STEAM_PRESSURE_OLD = 9  # (atm)
H_STEAM_PRESSURE_NEW = 10

# --. variables[] layout — outputs the host READS --..
# (src/operations/SetVariablesFunctions.C::initializeSciantixVariable; verified
# against the named SciantixVariable("Xe ...", variables[i]) registrations)
V_XE_PRODUCED = 1               # (at/m^3)  "Xe produced"
V_XE_INGRAIN = 2                # (at/m^3)  "Xe in grain"          (intragranular)
V_XE_GRAINBOUNDARY = 5          # (at/m^3)  "Xe at grain boundary"
V_XE_RELEASED = 6               # (at/m^3)  "Xe released"
V_KR_PRODUCED = 7               # (at/m^3)  "Kr produced"
V_KR_INGRAIN = 8                # (at/m^3)  "Kr in grain"
V_KR_GRAINBOUNDARY = 11         # (at/m^3)  "Kr at grain boundary"
V_KR_RELEASED = 12              # (at/m^3)  "Kr released"
V_INTRAGRAN_GAS_SWELLING = 24   # (/)  intragranular gas-bubble swelling, DV/V
V_INTERGRAN_GAS_SWELLING = 36   # (/)  intergranular gas swelling, DV/V  (dominant at high T)
V_BURNUP = 38                   # (MWd/kgUO2)

# Total fission gas (Xe + Kr) in each state -> (produced, in-grain, gb, released)
# variables[] index pairs; summed to a single per-state concentration (at/m^3).
_FG_STATES = {
    "produced":       (V_XE_PRODUCED, V_KR_PRODUCED),
    "in_grain":       (V_XE_INGRAIN, V_KR_INGRAIN),
    "grain_boundary": (V_XE_GRAINBOUNDARY, V_KR_GRAINBOUNDARY),
    "released":       (V_XE_RELEASED, V_KR_RELEASED),
}

# --. initial conditions: key of input_initial_conditions.txt -> (variables[] start
# index, count). Mirrors src/file_manager/InputReading.C (SCIANTIX 2.5). The
# coupling entry (callSciantix) does NOT read that file, so the host must seed
# these before the first call. A missing key leaves zeros, as in SCIANTIX.
# Values are stored verbatim (the U and Pu lines are % of heavy atoms and are
# converted to at/m^3 in _apply_initialization).
_IC_KEYS = {
    "Grain_radius[0]": (0, 1),                 # (m)
    "Initial_composition_Xe": (1, 6),          # produced, in grain, solution, bubbles, gb, released
    "Initial_composition_Kr": (7, 6),
    "Initial_composition_He": (13, 6),
    "Initial_intragranular_bubbles": (19, 2),  # concentration (bub/m^3), radius (m)
    "Burn_up[0]": (38, 1),                     # (MWd/kgUO2)
    "Effective_burn_up[0]": (39, 1),
    "Irradiation_time[0]": (65, 1),            # (h)
    "Fuel_density[0]": (40, 1),                # (kg/m^3)
    "Initial_composition_U": (41, 5),          # U234 .. U238 (% of heavy atoms)
    "Initial_composition_Xe133": (48, 7),
    "Initial_composition_Kr85m": (57, 7),
    "Initial_stoichiometry_deviation[0]": (66, 1),
    "Chromium_content": (150, 1),              # (ppm)
    "Initial_composition_Pu": (171, 5),        # Pu238 .. Pu242 (% of heavy atoms), MOX
    "q": (177, 1),                             # Pu / heavy metal (-), MOX
    "Intergranular_bubble_concentration[0]": (25, 1),   # optional (bub/m^2)
    "Surface_tension": (203, 1),               # optional (N/m)
}
OPT_FUEL_MATRIX = 11    # options[] slot of iFuelMatrix (2 = MOX)

# variables[] slots projected on the diffusion modes, one per mode block, in the
# block order of Initialization.C (blocks 12-17 exist in a plain build only).
_MODE_BLOCK_SOURCE = (2, 3, 4, 8, 9, 10, 14, 15, 16, 49, 50, 51, 58, 59, 60, 92, 93, 94)


def read_named_entries(path):
    """Parse a SCIANTIX 2.5 input file: one entry per line, ``<value(s)> # <Key> (...)``,
    the key being the first token after the ``#``. Returns {key: [floats]}."""
    entries = {}
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            before, hash_, after = line.partition("#")
            if not before.strip():
                continue                      # blank or comment line
            key = after.split()[0] if hash_ and after.split() else ""
            if not key:
                raise ValueError(
                    f"{path}, line {n}: no key after '#'. SCIANTIX 2.5 input files "
                    f"need '<value(s)>  #  <Key> (<description>)' on every entry."
                )
            entries[key] = [float(tok) for tok in before.replace(",", " ").split()]
    return entries


class SciantixSolver:
    """One SCIANTIX integration point (e.g. one fuel radial ring).

    Holds the persistent state arrays and advances them one step per call.
    """

    def __init__(self, libpath=None, lib=None, options=None, scaling_factors=None,
                 thermo_settings=None):
        """Create one integration point.

        ``lib`` (a pre-loaded ``ctypes.CDLL``) and ``options`` / ``scaling_factors``
        (numpy arrays from another point) can be passed to SHARE them across a whole
        field of points — this avoids re-loading the ``.so`` and re-reading
        ``input_settings.txt`` per point (see :class:`SciantixField`). When
        ``options`` is omitted, the per-point defaults are pulled from SCIANTIX via
        ``getSciantixOptions`` (which reads ``input_settings.txt`` from the CWD).
        """
        if lib is not None:
            self._lib = lib
        else:
            libpath = libpath or os.environ.get("SCIANTIX_LIB", "libsciantix.so")
            self._lib = ctypes.CDLL(libpath)
        c_int_p = ctypes.POINTER(ctypes.c_int)
        c_dbl_p = ctypes.POINTER(ctypes.c_double)
        self._lib.callSciantix.argtypes = [c_int_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p,
                                           c_dbl_p, ctypes.c_void_p]
        self._lib.callSciantix.restype = None
        self._lib.getSciantixOptions.argtypes = [c_int_p, c_dbl_p, c_dbl_p,
                                                 ctypes.POINTER(ctypes.c_void_p)]
        self._lib.getSciantixOptions.restype = None

        # persistent state (contiguous, C-typed, owned by this instance)
        self.history = np.zeros(HISTORY_SIZE, dtype=np.float64)
        self.variables = np.zeros(VARIABLES_SIZE, dtype=np.float64)
        self.diffusion_modes = np.zeros(DIFFUSION_MODES_SIZE, dtype=np.float64)
        self.thermochemistry = np.zeros(THERMOCHEMISTRY_SIZE, dtype=np.float64)

        if options is not None:
            # share the model selection / scaling factors read once elsewhere
            self.options = np.array(options, dtype=np.int32)
            self.scaling_factors = np.array(scaling_factors, dtype=np.float64)
            self._thermo_settings = thermo_settings
        else:
            self.options = np.zeros(OPTIONS_SIZE, dtype=np.int32)
            self.scaling_factors = np.ones(SCALING_FACTORS_SIZE, dtype=np.float64)
            # pull SCIANTIX's options + scaling factors (reads input_settings.txt and
            # input_scaling_factors.txt from the CWD). The settings pointer is owned
            # by SCIANTIX; it stays null unless iThermochimica is on.
            self._thermo_settings = ctypes.c_void_p(None)
            self._lib.getSciantixOptions(self._ip(self.options), self._dp(self.scaling_factors),
                                         self._dp(self.thermochemistry),
                                         ctypes.byref(self._thermo_settings))
        self._initialised = False

    # ctypes pointer helpers
    @staticmethod
    def _ip(a):
        return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int))

    @staticmethod
    def _dp(a):
        return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    def load_initial_conditions(self, path="input_initial_conditions.txt"):
        """Seed the persistent ``variables[]`` state from a SCIANTIX
        ``input_initial_conditions.txt`` (2.5 format, entries read by key).

        REQUIRED before the first ``advance``: the coupling entry
        (``callSciantix``) does not read this file, so without seeding, fuel
        density and heavy-metal content are zero and burnup -> inf, gas -> nan.
        Unknown keys are an error, as in SCIANTIX. Returns self.
        """
        entries = read_named_entries(path)
        unknown = sorted(set(entries) - set(_IC_KEYS))
        if unknown:
            raise ValueError(f"{path}: unrecognised entries {unknown}.")
        mox = int(self.options[OPT_FUEL_MATRIX]) == 2
        for key, (start, count) in _IC_KEYS.items():
            if key not in entries or (key in ("Initial_composition_Pu", "q") and not mox):
                continue
            vals = entries[key]
            if len(vals) < count:
                raise ValueError(f"{path}: '{key}' has {len(vals)} values, expected {count}.")
            self.variables[start:start + count] = vals[:count]
        self._apply_initialization()
        return self

    def _apply_initialization(self):
        """Derived initial state that the standalone sets in its one-time
        ``Initialization()`` (``file_manager/Initialization.C``); the coupling entry
        skips it. Run once, after the raw ``variables[]`` are seeded.
        """
        v = self.variables
        if v[25] <= 0.0:
            v[25] = 2.0e13   # intergranular bubble concentration (bub/m2)
        v[35] = 0.5          # intergranular saturation fractional coverage
        v[37] = 1.0          # intergranular fractional intactness
        # heavy metal: % of heavy atoms -> at/m^3 (fuel density v[40], Pu fraction
        # q = v[177]; 0.8815 = heavy-metal mass fraction of the oxide)
        density, q, avogadro = v[40], v[177], 6.022e23
        for idx, mass in ((41, 234.04095), (42, 235.04393), (43, 236.04557),
                          (44, 237.04873), (45, 238.05079)):
            v[idx] *= density * (1.0 - q) * avogadro * 10.0 * 0.8815 / mass
        for idx, mass in ((171, 238.04956), (172, 239.05216), (173, 240.05381),
                          (174, 241.05685), (175, 242.05874)):
            v[idx] *= density * q * avogadro * 10.0 * 0.8815 / mass
        v[64] = 1.0          # intragranular similarity ratio
        # fabrication / residual porosity (theoretical density 10960 kg/m^3)
        v[70] = v[71] = 1.0 - density / 10960.0
        v[73] = 0.75 * v[71]
        # heavy metal and oxygen content (mol/m^3)
        v[161] = v[41:46].sum() / avogadro
        v[163] = v[171:176].sum() / avogadro
        v[162] = (2.0 + v[66]) * (v[161] + v[163])
        self.project_diffusion_modes()

    def project_diffusion_modes(self):
        """Project the intragranular concentrations in ``variables[]`` on the
        diffusion modes (``Initialization.C``): the modes of a uniform profile
        whose volume average is the given concentration. Zero gas gives zero
        modes (fresh fuel); a non-zero state is how a point starts from
        irradiated fuel. Call it again after overwriting the intragranular gas.
        """
        n = np.arange(1, N_DIFFUSION_MODES + 1)
        basis = -np.sqrt(8.0 / np.pi) * (-1.0) ** n / n
        for k, slot in enumerate(_MODE_BLOCK_SOURCE):
            target = self.variables[slot]
            modes = np.zeros(N_DIFFUSION_MODES)
            remainder = target
            for _ in range(20):
                modes += basis * remainder
                remainder = target - float(np.sum(basis * modes)) * 3.0 / (4.0 * np.pi)
            self.diffusion_modes[k * N_DIFFUSION_MODES:(k + 1) * N_DIFFUSION_MODES] = modes

    def advance(self, dt, T_old, T_new, fission_rate, hydro_stress=0.0,
                steam_pressure=0.0, burnup_old=None, burnup_new=None):
        """Advance this point by dt (s) with the given local conditions and
        return a dict of the engineering outputs.

        Parameters
        ----------
        dt            : time-step length (s)
        T_old, T_new  : temperature at the start/end of the step (K)
        fission_rate  : volumetric fission rate (fiss / m^3 s); held over the step
        hydro_stress  : hydrostatic stress (MPa), optional
        steam_pressure: steam pressure (atm), optional
        burnup_old, burnup_new : host-computed burnup (MWd/kgUO2) at the start/end of the
                        step. REQUIRED for a -DCOUPLING_TU build, where SCIANTIX does
                        not compute burnup and reads it from history[7]/[8] (the
                        intended design: Z3ST's RADAR model owns burnup). Leave None
                        for a non-coupling build (SCIANTIX integrates burnup itself).
        """
        h = self.history
        h[H_TEMPERATURE_OLD], h[H_TEMPERATURE_NEW] = T_old, T_new
        h[H_FISSION_RATE_OLD] = h[H_FISSION_RATE_NEW] = fission_rate
        h[H_HYDRO_STRESS_OLD] = h[H_HYDRO_STRESS_NEW] = hydro_stress
        h[H_STEAM_PRESSURE_OLD] = h[H_STEAM_PRESSURE_NEW] = steam_pressure
        h[H_TIME_STEP] = dt
        if burnup_new is not None:
            h[H_BURNUP_OLD] = burnup_new if burnup_old is None else burnup_old
            h[H_BURNUP_NEW] = burnup_new

        self._lib.callSciantix(
            self._ip(self.options), self._dp(self.history), self._dp(self.variables),
            self._dp(self.scaling_factors), self._dp(self.diffusion_modes),
            self._dp(self.thermochemistry), self._thermo_settings,
        )
        self._initialised = True
        return self.results()

    def results(self):
        v = self.variables
        xe_prod = v[V_XE_PRODUCED]
        intrag = v[V_INTRAGRAN_GAS_SWELLING]
        interg = v[V_INTERGRAN_GAS_SWELLING]
        return {
            "gaseous_swelling": float(intrag + interg),   # total DV/V -> eigenstrain bus
            "intragranular_gas_swelling": float(intrag),
            "intergranular_gas_swelling": float(interg),
            "burnup_MWd_kgUO2": float(v[V_BURNUP]),
            "fission_gas_release": float(v[V_XE_RELEASED] / xe_prod) if xe_prod > 0 else 0.0,
        }


# --.. ..- .-.. .-.. --- field driver (one SCIANTIX point per dof) --.. ..- .-.. .-.. ---
class SciantixField:
    """A field of SCIANTIX integration points, one per finite-element dof.

    Z3ST drives this: ``spine.initialize_fields`` builds one over the fissile dofs,
    ``spine.update_state(dt)`` calls :meth:`step` with the local temperature and
    fission-rate arrays each step, and the returned gaseous-swelling array is written
    into a dolfinx Function that the ``sciantix_swelling`` eigenstrain callable reads.
    The library is loaded once and the model selection
    (``options``/``scaling_factors``) is read once, then shared across all points;
    only the per-point state arrays (history/variables/diffusion_modes) are
    independent.

    The SCIANTIX C++ ``Simulation`` is a singleton scratch object re-initialised
    from the passed arrays on every call, so points are independent as long as each
    owns its own arrays — which they do.
    """

    def __init__(self, n_points, libpath=None, ic_path="input_initial_conditions.txt"):
        libpath = libpath or os.environ.get("SCIANTIX_LIB", "libsciantix.so")
        self._lib = ctypes.CDLL(libpath)
        # one template reads the models + initial conditions; the rest clone them
        template = SciantixSolver(lib=self._lib)
        if ic_path is not None:
            template.load_initial_conditions(ic_path)
        self.points = [template]
        for _ in range(1, n_points):
            pt = SciantixSolver(lib=self._lib, options=template.options,
                                scaling_factors=template.scaling_factors,
                                thermo_settings=template._thermo_settings)
            pt.variables[:] = template.variables          # same seeded initial state
            pt.diffusion_modes[:] = template.diffusion_modes
            self.points.append(pt)
        self.n_points = n_points

    def step(self, dt, T, fission_rate, hydro_stress=None,
             burnup_old=None, burnup_new=None, T_old=None):
        """Advance every point by ``dt`` (s) and return the per-point total gaseous
        swelling ΔV/V as a numpy array (length ``n_points``).

        ``T`` and ``fission_rate`` are per-point arrays (K, fiss/m^3 s);
        ``hydro_stress`` is an optional per-point array (MPa). ``burnup_old`` /
        ``burnup_new`` are per-point host burnup arrays (MWd/kgUO2) — pass them for a
        -DCOUPLING_TU build so SCIANTIX consumes Z3ST's RADAR burnup instead of
        computing its own (see :meth:`SciantixSolver.advance`).

        ``T_old`` is the optional per-point temperature at the START of the
        interval. When omitted the step is integrated isothermally at ``T`` —
        the explicit pre-solve coupling in spine can only supply the last
        converged temperature, so this is a first-order-in-dt approximation
        during ramps/quenches (exact on plateaus). A caller that advances
        SCIANTIX after the solve can pass the true (T_old, T_new) pair.
        """
        out = np.empty(self.n_points, dtype=np.float64)
        for i, pt in enumerate(self.points):
            hs = 0.0 if hydro_stress is None else float(hydro_stress[i])
            bo = None if burnup_old is None else float(burnup_old[i])
            bn = None if burnup_new is None else float(burnup_new[i])
            to = float(T[i]) if T_old is None else float(T_old[i])
            res = pt.advance(dt, to, float(T[i]), float(fission_rate[i]),
                             hydro_stress=hs, burnup_old=bo, burnup_new=bn)
            out[i] = res["gaseous_swelling"]
        return out

    def gas_concentrations(self):
        """Per-dof total fission-gas (Xe + Kr) concentrations in each state.

        Reads the *current* ``variables[]`` of every point (call after :meth:`step`)
        and returns a dict of numpy arrays, each length ``n_points`` (units at/m^3):

            ``produced``        gas created so far (Xe + Kr produced)
            ``in_grain``        retained intragranular (in grain)
            ``grain_boundary``  accumulated on grain faces (intergranular)
            ``released``        released to the free volume (FGR numerator)

        These are diagnostic/output fields (the eigenstrain only needs the swelling
        from :meth:`step`); Z3ST writes them to the Paraview output and the FG plots.
        """
        out = {key: np.empty(self.n_points, dtype=np.float64) for key in _FG_STATES}
        for i, pt in enumerate(self.points):
            v = pt.variables
            for key, (i_xe, i_kr) in _FG_STATES.items():
                out[key][i] = v[i_xe] + v[i_kr]
        return out

    # --. checkpoint / restore — for adaptive time-stepping rollback (CODE-FEATURE-4
    #     shares this invariant with the adaptive controller; see punch_list) --..
    def snapshot(self):
        return [(pt.variables.copy(), pt.diffusion_modes.copy(), pt.history.copy())
                for pt in self.points]

    def restore(self, snap):
        for pt, (var, modes, hist) in zip(self.points, snap):
            pt.variables[:] = var
            pt.diffusion_modes[:] = modes
            pt.history[:] = hist
