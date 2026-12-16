# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Damage dose field and swelling eigenstrain of IAEA VP7A (IWGFR/75, App. 3,
EXAMPLE 7A: free bow of S/A 67 of EXAMPLE 5 at a core-centre dose of 100 dpa).

Nomenclature (lengths in m, dose in dpa):
    D       damage dose (dpa)
    D0      core-centre dose (dpa), card key D0
    S       volumetric swelling Delta V / V (-)
    eps*    linear swelling eigenstrain (-), eps* I the eigenstrain tensor
    r       distance from the core centre of the 127-S/A array (m), at 20 °C
    a       radius of zero dose (m)
    e       unit vector from the core centre to the S/A 67 axis (60 deg)
    eta     section coordinate along e, x . e (m)

IWGFR/75 EXAMPLE 5:
    D   = D0 (1 - r^2/a^2) sin(pi (z - z_cb)/l)   r < a, z_cb <= z <= z_cb + l   (eq. 1)
    D   = 0                                        elsewhere (cut-off at r = a)
    S   = 0.03 D/100                                                              (eq. 2)
    eps* = (1 + S)^(1/3) - 1                       ((1 + eps*)^3 = 1 + S)

S/A 67 sits on ring 5 along the 60 deg flat normal (DT7: Y/X = tan 60 deg); its
axis is at r0 = 5 p, p = outer flat-to-flat + 6 mm gap (EXAMPLE 3A).

card key dose_field selects the field (the verification ladder):
    vp7a     eq. 1 (default)
    uniform  D0 everywhere (V0)
    linear   D0 (1/2 - eta/F_mid) across the flats, F_mid the mid-wall flat-to-flat (V1);
             card key axial: uniform (default) or core_sine (the axial shape of eq. 1)

dose() accepts ufl.SpatialCoordinate and numpy arrays alike, so the solver and
the scripts evaluate the same field.
"""

import os

import numpy as np
import ufl
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "geometry.yaml")) as _f:
    _geo = yaml.safe_load(_f)

# Section of the wrapper (m)
T_WALL = float(_geo["t"])
F_OUT = float(_geo["D"]) * np.sqrt(3.0) / 2.0   # outer flat-to-flat, 0.1329 m
F_MID = F_OUT - T_WALL                          # mid-wall flat-to-flat, 0.150 cos 30 deg = 0.1299 m

# IWGFR/75 EXAMPLES 3A and 5 (20 °C)
A_CUT = 0.697                       # (m) radius of zero dose
PITCH = F_OUT + 0.006               # (m) S/A pitch, 6 mm gap
R0 = 5.0 * PITCH                    # (m) axis of S/A 67, ring 5
PHI = np.pi / 3.0                   # (rad) direction of S/A 67 from the core centre
E_DIR = (np.cos(PHI), np.sin(PHI))  # e
X0, Y0 = R0 * E_DIR[0], R0 * E_DIR[1]
Z_CORE_BOT = 1.5                    # (m) core bottom
L_CORE = 1.0                        # (m) core length
S_PER_DPA = 0.03 / 100.0            # (1/dpa) eq. 2


def _is_ufl(v):
    return isinstance(v, ufl.core.expr.Expr)


def _max0(v):
    """max(v, 0); valid for UFL and numpy."""
    return ufl.max_value(v, 0.0) if _is_ufl(v) else np.maximum(v, 0.0)


def core_sine(z):
    """sin(pi (z - z_cb)/l) inside the core, 0 outside (-)."""
    s = (z - Z_CORE_BOT) / L_CORE
    if _is_ufl(z):
        inside = ufl.And(ufl.ge(s, 0.0), ufl.le(s, 1.0))
        return ufl.conditional(inside, ufl.sin(np.pi * s), 0.0)
    return np.where((s >= 0.0) & (s <= 1.0), np.sin(np.pi * np.clip(s, 0.0, 1.0)), 0.0)


def eta(x):
    """Section coordinate along e (m), outward from the core centre."""
    return x[0] * E_DIR[0] + x[1] * E_DIR[1]


def dose(x, material):
    """Damage dose D (dpa) at x = (x, y, z)."""
    D0 = float(material["D0"])
    field = str(material.get("dose_field", "vp7a"))
    if field == "vp7a":
        r2 = (X0 + x[0]) ** 2 + (Y0 + x[1]) ** 2
        return D0 * _max0(1.0 - r2 / A_CUT**2) * core_sine(x[2])
    if field == "uniform":
        return D0 + 0.0 * x[0]
    if field == "linear":
        axial = str(material.get("axial", "uniform"))
        shape = core_sine(x[2]) if axial == "core_sine" else 1.0
        return D0 * (0.5 - eta(x) / F_MID) * shape
    raise ValueError(f"dose_field = {field!r}: vp7a, uniform or linear expected")


def swelling(D):
    """S = Delta V / V (-), eq. 2."""
    return S_PER_DPA * D


def eps_star(x, material):
    """Linear swelling eigenstrain (1 + S)^(1/3) - 1 (-)."""
    return (1.0 + swelling(dose(x, material))) ** (1.0 / 3.0) - 1.0


def eigenstrain(T, material, model=None, dim=3):
    """eps* I; T is not used (thermal model off, S independent of T)."""
    x = ufl.SpatialCoordinate(model.mesh)
    return eps_star(x, material) * ufl.Identity(dim)
