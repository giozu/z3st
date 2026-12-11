# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: temperature-dependent properties of Zircaloy cladding
# Author: Giovanni Zullo
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Zircaloy properties as symbolic material-card functions (T in K).

Young's modulus, ``E: materials.zircaloy.E``. MATPRO (CELMOD), alpha phase,
unirradiated, no cold work or oxygen effect:

    E(T) = 1.088e11 - 5.475e7 T   (Pa)
    E(823 K) = 63.7 GPa, E(1173 K) = 44.6 GPa

Above ~1090 K (alpha + beta) the alpha-phase line is extrapolated.
"""


def E(T):
    """Zircaloy Young's modulus E(T) (Pa) as a UFL expression in T (K)."""
    return 1.088e11 - 5.475e7 * T
