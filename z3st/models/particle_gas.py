# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Gas pressure inside a coated fuel particle.

The kernel and the buffer are not meshed: the gas is a lumped model that loads
the inner surface of the coating with a pressure, updated at every time step.
Fission gas (Xe, Kr) released by the kernel and the CO formed by the oxygen
freed by fission fill the open porosity of the buffer. With the ideal gas law
(IAEA-TECDOC-1674, Eq. 9.3)

    p = (F_d F_f + O_f) Bu R T / (V_m V_f / V_k),

with F_d the released fraction of the fission gas, F_f its yield per fission,
O_f the oxygen atoms freed per fission, Bu the burnup as fissions per initial
heavy-metal atom (FIMA), V_m the molar volume of the heavy metal in the kernel,
V_f the free volume and V_k the kernel volume.

O_f follows the correlation of Proksch et al. for UO2 kernels (IAEA-TECDOC-1674,
Eq. 9.16), log10[(O/f)/t^2] = -0.21 - 8500/T with t in days and T in K, up to
0.625 (Section 9.1.2.3 of the same report).

F_d is a number, or comes from SCIANTIX (``release: sciantix``): one point at
the kernel temperature and fission rate, through the binding of
``z3st.coupling.sciantix``.

Input (``models.particle_gas`` in input.yaml)::

    particle_gas:
      region: inner              # boundary region loaded by the gas (a Neumann BC must exist there)
      kernel_radius: 250.0e-6    # (m)
      buffer_thickness: 95.0e-6  # (m)
      void_fraction: 0.5         # open fraction of the buffer volume (default 0.5)
      kernel_density: 10800.0    # (kg/m3)
      kernel_molar_mass: 0.27003 # (kg per mole of heavy metal; default UO2)
      burnup: [0.0, 0.10]        # (FIMA) at the breakpoints of ``time``
      temperature: 1273.0        # (K) number, or a list at the breakpoints of ``time``
      gas_yield: 0.31            # Xe + Kr atoms per fission (default 0.31)
      release: 1.0               # released fraction, or ``sciantix``
      oxygen: proksch            # ``proksch`` or atoms per fission (0 for a UCO kernel)
"""

import os

import numpy as np

R_GAS = 8.314462618       # (J/(mol K))
N_AVOGADRO = 6.02214076e23
OXYGEN_LIMIT = 0.625      # (atoms per fission) IAEA-TECDOC-1674, Section 9.1.2.3


def proksch_oxygen(t_days, T):
    """Oxygen atoms freed per fission after t_days at temperature T (K)."""
    return min(t_days**2 * 10.0 ** (-0.21 - 8500.0 / T), OXYGEN_LIMIT)


def ideal_gas_pressure(moles_per_fima, burnup, T, molar_volume, free_to_kernel_volume):
    """IAEA-TECDOC-1674, Eq. 9.3. moles_per_fima = F_d F_f + O_f."""
    return moles_per_fima * burnup * R_GAS * T / (molar_volume * free_to_kernel_volume)


class ParticleGas:
    def __init__(self, cfg, time_points, energy_per_fission=3.2e-11, sciantix_lib=None,
                 sciantix_ic="input_initial_conditions.txt"):
        self.region = cfg["region"]
        r_k = float(cfg["kernel_radius"])
        r_b = r_k + float(cfg["buffer_thickness"])
        self.volume_ratio = float(cfg.get("void_fraction", 0.5)) * (r_b**3 - r_k**3) / r_k**3
        self.rho = float(cfg["kernel_density"])
        self.molar_mass = float(cfg.get("kernel_molar_mass", 0.27003))
        self.molar_volume = self.molar_mass / self.rho
        self.gas_yield = float(cfg.get("gas_yield", 0.31))
        self.release = cfg.get("release", 1.0)
        self.oxygen = cfg.get("oxygen", "proksch")
        self.energy_per_fission = energy_per_fission

        self.time_points = np.asarray(time_points, dtype=float)
        self.burnup_points = self._at_breakpoints(cfg["burnup"])
        self.temperature_points = self._at_breakpoints(cfg["temperature"])

        self.time = 0.0
        self.temperature_integral = 0.0   # (K s), for the time-averaged temperature
        self.point = None
        if self.release == "sciantix":
            from z3st.coupling.sciantix.sciantix_binding import SciantixSolver
            self.point = SciantixSolver(libpath=sciantix_lib)
            self.point.load_initial_conditions(sciantix_ic)
        self.history = []   # rows of (time, burnup, T, release, oxygen, pressure)

    def _at_breakpoints(self, value):
        values = np.atleast_1d(np.asarray(value, dtype=float))
        if values.size == 1:
            return np.full(self.time_points.size, values[0])
        if values.size != self.time_points.size:
            raise ValueError("particle_gas: burnup and temperature need one value per entry of 'time'")
        return values

    def advance(self, dt):
        """Advance by dt (s) and return the pressure (Pa) at the end of the step."""
        t_old, self.time = self.time, self.time + dt
        bu_old = np.interp(t_old, self.time_points, self.burnup_points)
        bu = np.interp(self.time, self.time_points, self.burnup_points)
        T_old = np.interp(t_old, self.time_points, self.temperature_points)
        T = np.interp(self.time, self.time_points, self.temperature_points)
        self.temperature_integral += 0.5 * (T_old + T) * dt

        release = self.release
        if self.point is not None:
            # fissions per unit volume and time, and burnup in MWd/kgUO2 for SCIANTIX
            atoms = N_AVOGADRO / self.molar_volume
            to_mwd = N_AVOGADRO * self.energy_per_fission / (self.molar_mass * 8.64e10)
            out = self.point.advance(dt, T_old, T, (bu - bu_old) * atoms / dt,
                                     burnup_old=bu_old * to_mwd, burnup_new=bu * to_mwd)
            release = out["fission_gas_release"]
        release = float(release)

        if self.oxygen == "proksch":
            oxygen = proksch_oxygen(self.time / 86400.0, self.temperature_integral / self.time)
        else:
            oxygen = float(self.oxygen)

        p = ideal_gas_pressure(release * self.gas_yield + oxygen, bu, T,
                               self.molar_volume, self.volume_ratio)
        self.history.append((self.time, bu, T, release, oxygen, p))
        print(f"[particle_gas] burnup {bu:.4f} FIMA, T {T:.1f} K, release {release:.4f}, "
              f"O/f {oxygen:.4f}, pressure {p / 1e6:.4f} MPa")
        return p

    def write(self, folder="output"):
        os.makedirs(folder, exist_ok=True)
        np.savetxt(os.path.join(folder, "particle_gas.csv"), np.array(self.history), delimiter=",",
                   header="time_s,burnup_FIMA,temperature_K,release,oxygen_per_fission,pressure_Pa",
                   comments="")


if __name__ == "__main__":
    # Hand values. Proksch at 1273.15 K, 100 d: 1e4 * 10**(-0.21 - 8500/1273.15)
    assert abs(proksch_oxygen(100.0, 1273.15) - 1.2991e-3) < 1e-7
    assert proksch_oxygen(1000.0, 1800.0) == OXYGEN_LIMIT
    # 0.31 mol of gas per mole of fissions, 10 % FIMA, 1273.15 K, UO2 at 10.8 Mg/m3,
    # free volume 0.5 * ((345/250)**3 - 1) of the kernel volume
    gas = ParticleGas(dict(region="inner", kernel_radius=250e-6, buffer_thickness=95e-6,
                           kernel_density=10800.0, burnup=[0.0, 0.10], temperature=1273.15,
                           oxygen=0.0), [0.0, 1.0e7])
    p = gas.advance(1.0e7)
    expected = 0.31 * 0.10 * 8.314462618 * 1273.15 / ((0.27003 / 10800.0) * 0.5 * (1.38**3 - 1.0))
    assert abs(p - expected) < 1e-9 * expected and abs(p / 1e6 - 16.12) < 0.01, p
    print("particle_gas.py: checks passed")
