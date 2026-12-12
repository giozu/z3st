# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: temperature-dependent properties of pure chromium (coatings)
# Author: Giovanni Zullo
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Pure chromium properties as symbolic material-card functions (T in K).

Young's modulus, ``E: z3st.materials.chromium.E``. Wagih et al. (2018) from
Armstrong & Harry (1964), valid 100-1250 °C; same correlation in OPERA-HPC
D2.1 (Table 5) and Aragon et al. (2025, Eq. 5):

    E(T) = 264110 - 10 T - 0.025 T^2   (MPa)
    E(823 K) = 238.9 GPa, E(1100 K) = 222.9 GPa, E(1173 K) = 218.0 GPa

Thermal strain, ``eigenstrain: z3st.materials.chromium.thermal_strain`` (remove
``alpha`` from the card, or it is counted twice). Expansion coefficient of
Holzwarth & Stamm (2002), in Aragon et al. (2025, Eq. 4), 20-1000 °C, θ in °C:

    α(θ) = (8.3159 + 1.80901e-3 θ + 6.45421e-7 θ^2 + 1.27483e-10 θ^3) e-6   (1/K)

taken as the instantaneous coefficient, so ε_th(T) = ∫ α dT from T_ref:
α(823 K) = 9.53e-6, α(1173 K) = 10.56e-6, ε_th(1173 K) - ε_th(823 K) = 3.51e-3.
Ma et al. (2021, Eq. 11) call the same fit a mean coefficient from 293 K,
which gives +17 % on ε_th(1173 K) - ε_th(823 K); Holzwarth & Stamm decide.

Conductivity ``k: z3st.materials.chromium.k`` and specific heat
``cp: z3st.materials.chromium.cp``, Aragon et al. (2025, Eqs. 1–2), 20–1000 °C:

    k(θ)  = 87.56671 - 0.04179 θ + 3.15147e-5 θ^2 - 2.06676e-8 θ^3   (W/(m K))
    cp(θ) = (0.48047 + 6.34753e-5 θ + 2.34120e-7 θ^2 - 1.27824e-10 θ^3) e3   (J/(kg K))
    k(823 K) = 70.7, cp(823 K) = 565

Post-processing (numpy, T in K, stresses in Pa): yield, fracture strength and
fracture strain of Ma et al. (2021, Eqs. 14–16), 293–1300 K, and the true hoop
burst stress of Cr-coated Zircaloy-4 of Aragon et al. (2025, Eq. 12), fitted
on Ridley et al. (2023) and Hazan et al. (2021), held at its 766 °C value below.
"""

import numpy as np
import ufl


def E(T):
    """Chromium Young's modulus E(T) (Pa) as a UFL expression in T (K)."""
    return (264110.0 - 10.0 * T - 0.025 * T**2) * 1e6


def _expansion(T):
    """∫ α dθ from 0 °C (Holzwarth & Stamm 2002), T in K."""
    th = T - 273.15
    return 1e-6 * (8.3159 * th + 1.80901e-3 / 2 * th**2
                   + 6.45421e-7 / 3 * th**3 + 1.27483e-10 / 4 * th**4)


def thermal_strain(T, material, model=None, dim=3):
    """Isotropic thermal eigenstrain (ε_th(T) - ε_th(T_ref)) I."""
    I = ufl.Identity(dim)
    if T is None:
        return 0.0 * I
    return (_expansion(T) - _expansion(float(material["T_ref"]))) * I


def k(T):
    """Thermal conductivity (W/(m K)), T in K."""
    th = T - 273.15
    return 87.56671 - 0.04179 * th + 3.15147e-5 * th**2 - 2.06676e-8 * th**3


def cp(T):
    """Specific heat (J/(kg K)), T in K."""
    th = T - 273.15
    return 1e3 * (0.48047 + 6.34753e-5 * th + 2.34120e-7 * th**2 - 1.27824e-10 * th**3)


def yield_stress(T):
    """0.2 % yield stress (Pa), Ma et al. (2021) Eq. 14."""
    return 1e6 * (513.17 - 1.394 * T + 1.856e-3 * T**2 - 8.244e-7 * T**3)


def fracture_stress(T):
    """Fracture strength (Pa), Ma et al. (2021) Eq. 16."""
    return 1e6 * (-4.835e-7 * T**3 + 1.08e-3 * T**2 - 0.8813 * T + 483.67)


def fracture_strain(T):
    """Fracture strain (-), Ma et al. (2021) Eq. 15."""
    return -4.875e-7 * T**2 + 1.315e-3 * T - 0.329


def burst_true_hoop_stress(T):
    """True hoop burst stress of Cr-coated Zircaloy-4 (Pa), Aragon et al. (2025) Eq. 12."""
    return 1e6 * 8.5716e7 * np.exp(-1.2133e-2 * np.maximum(T, 766.0 + 273.15))
