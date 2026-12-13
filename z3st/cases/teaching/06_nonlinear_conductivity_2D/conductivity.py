# SPDX-License-Identifier: Apache-2.0
"""Thermal conductivity law of teaching/06_nonlinear_conductivity_2D."""


def k(T, material):
    """k(T) = k0 (1 + beta T) (W/m/K).

    T is the temperature field of the solver, so the return value is a UFL
    expression and enters the weak form as it is. k0 and beta are read from
    the material card.
    """
    return float(material["k0"]) * (1.0 + float(material["beta"]) * T)
