#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Constant section hook of the beam verification cases (card key ``section``).

The thermal resultants are those of a free strain eps_th and free curvatures
kappa_x, kappa_y: r* = D (eps_th, kappa_x, kappa_y), with
D = [[EA, -Sx, -Sy], [-Sx, Kxx, Kxy], [-Sy, Kxy, Kyy]].
"""

import numpy as np


def stiffness(material):
    """D (3, 3) and the free (eps_th, kappa_x, kappa_y) of the card."""
    EA, Sx, Sy, Kxx, Kyy, Kxy = (float(material[k]) for k in ("EA", "Sx", "Sy", "Kxx", "Kyy", "Kxy"))
    D = np.array([[EA, -Sx, -Sy], [-Sx, Kxx, Kxy], [-Sy, Kxy, Kyy]])
    return D, np.array([float(material[k]) for k in ("eps_th", "kappa_x", "kappa_y")])


def section(z, material):
    """Section sums at z (m), see z3st/models/beam_model.py. z must lie in
    [z_min, z_max] of the card: each material is evaluated on its own cells."""
    if np.any(np.less(z, float(material["z_min"]))) or np.any(np.greater(z, float(material["z_max"]))):
        raise ValueError(f"{material['name']}: z outside the cells of the material.")
    D, k = stiffness(material)
    N, Mx, My = D @ k
    sums = {key: float(material[key]) for key in ("EA", "Sx", "Sy", "Kxx", "Kyy", "Kxy", "GA")}
    return {**sums, "N": N, "Mx": Mx, "My": My}
