# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: temperature-dependent properties of pure chromium (coatings)
# Author: Giovanni Zullo
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Pure chromium properties as symbolic material-card functions (T in K).

Young's modulus, ``E: materials.chromium.E``. Wagih et al. (2018) from
Armstrong & Harry (1964), valid 100-1250 °C; same correlation in OPERA-HPC
D2.1 (Table 5) and Aragon et al. (2025, Eq. 5):

    E(T) = 264110 - 10 T - 0.025 T^2   (MPa)
    E(823 K) = 238.9 GPa, E(1100 K) = 222.9 GPa, E(1173 K) = 218.0 GPa

Thermal strain, ``eigenstrain: materials.chromium.thermal_strain`` (remove
``alpha`` from the card, or it is counted twice). Expansion coefficient of
Holzwarth & Stamm (2002), in Aragon et al. (2025, Eq. 4), 20-1000 °C, θ in °C:

    α(θ) = (8.3159 + 1.80901e-3 θ + 6.45421e-7 θ^2 + 1.27483e-10 θ^3) e-6   (1/K)

taken as the instantaneous coefficient, so ε_th(T) = ∫ α dT from T_ref:
α(823 K) = 9.53e-6, α(1173 K) = 10.56e-6, ε_th(1173 K) - ε_th(823 K) = 3.51e-3.
"""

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
