# SPDX-License-Identifier: Apache-2.0
"""Closed form and error measure of teaching/11_mesh_convergence_2D.

Used by non-regression.py and by convergence.py.
"""

import numpy as np

from z3st.utils.non_regression import line, load_case, load_yaml


def setup(case_dir):
    """Radii and wall temperatures of the case."""
    geom, _, _ = load_case(case_dir)
    bcs = load_yaml(case_dir, "boundary_conditions.yaml")["thermal"]["wall"]
    T = {b["region"]: float(b["temperature"]) for b in bcs}
    return float(geom["Ri"]), float(geom["Ro"]), T["inner_radius"], T["outer_radius"]


def analytic_T(r, Ri, Ro, Ti, To):
    """Steady conduction through a cylindrical wall: T is linear in ln r."""
    return Ti + (To - Ti) * np.log(r / Ri) / np.log(Ro / Ri)


def profile_error(vtu, case_dir):
    """Return (r, T, error): the nodal temperature along the bottom edge and
    its root-mean-square error divided by the temperature difference."""
    Ri, Ro, Ti, To = setup(case_dir)
    r, T = line(vtu, "Temperature", y=0.0, z=0.0, tol=1e-9)
    err = np.sqrt(np.mean((T - analytic_T(r, Ri, Ro, Ti, To)) ** 2)) / abs(Ti - To)
    return r, T, err
