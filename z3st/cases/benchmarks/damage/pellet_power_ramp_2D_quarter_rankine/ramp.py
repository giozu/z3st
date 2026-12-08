# SPDX-License-Identifier: Apache-2.0
"""Helpers shared by non-regression.py and plot_damage.py of this case.

Reads output/fields.h5 directly: the steps, the linear heat rate of each step
(interpolated from the time/lhr history of input.yaml) and the hand values of
the parabolic temperature profile.
"""

import os

import h5py
import numpy as np
import yaml

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
H5_FILE = os.path.join(CASE_DIR, "output", "fields.h5")


def _yaml(name):
    with open(os.path.join(CASE_DIR, name)) as f:
        return yaml.safe_load(f)


inp, geo, mat = _yaml("input.yaml"), _yaml("geometry.yaml"), _yaml("mox.yaml")
R = float(geo["Ro"])
T_S = float(_yaml("boundary_conditions.yaml")["thermal"]["mox"][0]["temperature"])
k, E, nu, alpha = (float(mat[key]) for key in ("k", "E", "nu", "alpha"))
sigma_c = float(mat["sigma_c"])
K = alpha * E / (1.0 - nu)  # Pa/K, plane strain


def dT0(lhr):
    """Centre-to-rim temperature drop for a uniform source, lhr in W/m."""
    return lhr / (4.0 * np.pi * k)


def sigma_theta(lhr, eta):
    """Hoop stress of the intact pellet at eta = r/R: (K dT0 / 4)(3 eta^2 - 1),
    K dT0 / 2 at the rim."""
    return 0.25 * K * dT0(lhr) * (3.0 * eta**2 - 1.0)


# Galileo-Rankine: the rim hoop stress reaches sigma_c
LHR_ONSET_HAND = 2.0 * sigma_c / K * 4.0 * np.pi * k
# Same criterion at a depth 2 lc below the rim (the half-width of an AT1 crack
# band): the estimate of the onset of the phase-field model, see the README
lc = float(inp["damage"]["lc"])
LHR_ONSET_BAND = LHR_ONSET_HAND * 2.0 / (3.0 * (1.0 - 2.0 * lc / R) ** 2 - 1.0)


def read_output():
    """Return (points, triangles, lhr per step, series(name) -> list of arrays)."""
    if not os.path.exists(H5_FILE):
        raise FileNotFoundError(f"{H5_FILE} not found (run ./Allrun first)")
    h = h5py.File(H5_FILE, "r")
    pts = h["Mesh/mesh/geometry"][:]
    tri = h["Mesh/mesh/topology"][:]

    def keys(name):
        return sorted(h["Function/" + name].keys(), key=lambda s: float(s.replace("_", ".")))

    times = np.array([float(s.replace("_", ".")) for s in keys("Damage")])
    lhr = np.interp(times, inp["time"], inp["lhr"])

    def series(name):
        return [h["Function/" + name][s][:] for s in keys(name)]

    return pts, tri, lhr, series


def damaged_area(pts, tri, D):
    """Fraction of the area where D > 0.5 (cell average of the nodal D)."""
    P = pts[tri]
    u, v = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]
    A = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    return (A * (D[tri].mean(1) > 0.5)).sum() / A.sum()
