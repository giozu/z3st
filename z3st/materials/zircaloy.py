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

Specific heat ``cp: z3st.materials.zircaloy.cp``, MATPRO CCP table (SCDAP/RELAP5 MATPRO Table 4-2), linear
between points; the peak at 1090–1250 K is the alpha -> beta latent heat.

LOCA: ``y: z3st.materials.zircaloy.y_beta``, equilibrium beta fraction
(OPERA-HPC D2.1 Eq. 11), used by the creep model to interpolate the alpha /
superplastic / beta laws; ``OVERSTRAIN`` and ``erbacher_burst_stress`` are the
burst criteria of Pastore et al. (2021), numpy, for post-processing.
"""

import numpy as np
import ufl

_CP_T = (300.0, 400.0, 640.0, 1090.0, 1093.0, 1113.0, 1133.0, 1153.0, 1173.0, 1193.0, 1213.0, 1233.0, 1248.0)
_CP = (281.0, 302.0, 331.0, 375.0, 502.0, 590.0, 615.0, 719.0, 816.0, 770.0, 619.0, 469.0, 356.0)


def E(T):
    """Zircaloy Young's modulus E(T) (Pa) as a UFL expression in T (K)."""
    return 1.088e11 - 5.475e7 * T


def k(T):
    """Thermal conductivity (W/(m K)), T in K."""
    return 7.51 + 2.09e-2 * T - 1.45e-5 * T**2 + 7.67e-9 * T**3


def cp(T):
    """Specific heat (J/(kg K)), T in K; constant outside 300–1248 K."""
    out = _CP[0]
    for T0, T1, c0, c1 in zip(_CP_T, _CP_T[1:], _CP, _CP[1:]):
        out = ufl.conditional(ufl.gt(T, T0), c0 + (c1 - c0) * (T - T0) / (T1 - T0), out)
    return ufl.conditional(ufl.gt(T, _CP_T[-1]), _CP[-1], out)


# High-temperature phase fraction y_s(T, H) (OPERA-HPC D2.1, Eq. 11)
def y_beta(T, material):
    """Volume fraction of beta-phase y_s in Zircaloy during alpha -> beta transition.
    T (temperature)         [K]
    H (hydrogen content)    [wppm]
    """
    H = float(material.get("hydrogen_content", 0.0))
    T_mid = 1159.0 - 0.096 * H
    delta_T = 44.0 - 0.026 * H
    
    return 0.5 * (1.0 + ufl.tanh((T - T_mid) / delta_T))


# LOCA burst criteria (Pastore et al. 2021), numpy, for post-processing.
OVERSTRAIN = 0.336  # true hoop strain at burst (= 40 % engineering), Eq. 10


def erbacher_burst_stress(T, y):
    """Erbacher overstress limit σ_b (Pa) for fresh cladding (η = η0), T in K,
    y the beta fraction: σ_b = a exp(-b T), ln a and b interpolated
    alpha -> 50/50 (y = 0.5) -> beta (Pastore et al. 2021, Eq. 12, Table 3)."""
    y = np.asarray(y, dtype=float)
    w_lo, w_hi = np.minimum(2.0 * y, 1.0), np.maximum(2.0 * y - 1.0, 0.0)
    ln_a = (1 - w_hi) * ((1 - w_lo) * np.log(830.0) + w_lo * np.log(3000.0)) + w_hi * np.log(2300.0)
    b = (1 - w_hi) * ((1 - w_lo) * 1e-3 + w_lo * 3e-3) + w_hi * 3e-3
    return 1e6 * np.exp(ln_a - b * np.asarray(T, dtype=float))
