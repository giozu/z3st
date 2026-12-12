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

Conductivity ``k: z3st.materials.zircaloy.k``, MATPRO CTHCON, 300–1800 K:

    k(T) = 7.51 + 2.09e-2 T - 1.45e-5 T^2 + 7.67e-9 T^3   (W/(m K))

Specific heat ``cp: z3st.materials.zircaloy.cp``, MATPRO CCP table, linear
between points; the peak at 1090–1250 K is the alpha -> beta latent heat.
"""

import ufl

_CP_T = (300.0, 400.0, 640.0, 1090.0, 1093.0, 1113.0, 1133.0, 1153.0, 1173.0, 1193.0, 1213.0)
_CP = (281.0, 302.0, 331.0, 375.0, 502.0, 615.0, 719.0, 770.0, 619.0, 469.0, 356.0)


def E(T):
    """Zircaloy Young's modulus E(T) (Pa) as a UFL expression in T (K)."""
    return 1.088e11 - 5.475e7 * T


def k(T):
    """Thermal conductivity (W/(m K)), T in K."""
    return 7.51 + 2.09e-2 * T - 1.45e-5 * T**2 + 7.67e-9 * T**3


def cp(T):
    """Specific heat (J/(kg K)), T in K; constant outside 300–1213 K."""
    out = _CP[0]
    for T0, T1, c0, c1 in zip(_CP_T, _CP_T[1:], _CP, _CP[1:]):
        out = ufl.conditional(ufl.gt(T, T0), c0 + (c1 - c0) * (T - T0) / (T1 - T0), out)
    return ufl.conditional(ufl.gt(T, _CP_T[-1]), _CP[-1], out)
