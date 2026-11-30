# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: temperature-dependent thermal expansion of SUS316
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
SUS316 duct steel: mean coefficient of thermal expansion α_m(T) of the IWGFR/75 Part I
benchmark specification (PNC SN9450 88-003, section 4, file page 137), for the card of the
Joyo ex-core free-bowing cases (cases/sandbox/U_hex_beam/Joyo/SUS316_RT.yaml). T is in K in
the signatures.

The mean α_m applies from room temperature ("room temperature ~850 °C", file page 137), which
the same PNC attachment sets at 20 °C (file pages 130 and 132), so η(T) = α_m(T) (T - 293.15 K)
is the length change from 20 °C.
"""

T_C0 = 273.15                 # (K) 0 °C
T_ALPHA = 293.15              # (K) 20 °C, room temperature of the PNC attachment: reference of the mean α_m


def alpha_m(T):
    """Mean thermal expansion coefficient of SUS316 (1/K), T in K, numpy or UFL.

    α_m(t) = (15.0113 + 0.8726e-2 t - 0.5872e-5 t² + 0.1931e-8 t³)·1e-6, t = T - 273.15 in °C.

    Source: IWGFR/75 Part I, PNC SN9450 88-003 section 4 (SUS316ST, SUS316 20 % CW and SUS304ST),
    valid from room temperature to 850 °C. The formula reproduces the table of the page within
    0.005e-6 1/K, except at 20 °C (15.183e-6 against 15.16e-6).
    """
    T_C = T - T_C0
    return (15.0113 + 0.8726e-2 * T_C - 0.5872e-5 * T_C**2 + 0.1931e-8 * T_C**3) * 1e-6


def eta(T):
    """η = ΔL/L0 (-) from 20 °C, α_m(T) (T - 293.15), T in K."""
    return alpha_m(T) * (T - T_ALPHA)


def thermal_strain(T, T_ref, law=None):
    """Linear thermal strain from T_ref, (η(T) - η(T_ref)) / (1 + η(T_ref)) (-).

    Same form as materials/steel_1515Ti_Tdep.py; ``law`` is unused (one correlation).
    """
    eta_ref = float(eta(T_ref))
    return (eta(T) - eta_ref) / (1.0 + eta_ref)
