#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Z3ST case: verification/beam_1D_euler, cantilever with stretching and bending in two
planes (regime: beam), theory of input.yaml: constant section with Sx, Sy,
Kxy != 0, free strain and curvatures, line load q and point loads at
mid-length a and tip L. One material per half, both with the same section;
two load steps, each checked.

Reference, from statics (a = x, y; [..]: only for z < a)::

    N   = F_z,L + q_z (L - z) [+ F_z,a]
    Q_a = F_a,L + q_a (L - z) [+ F_a,a]
    M_a = m_a,L + F_a,L (L - z) + q_a (L - z)^2 / 2 [+ m_a,a + F_a,a (a - z)]

    D (u_z', theta_x', theta_y') = (N + N*, M_x + M_x*, M_y + M_y*)
    w_a' = theta_a + Q_a / GA (timoshenko) or theta_a (euler),  all zero at z = 0
"""

import os

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial import Polynomial

from beam_section import section, stiffness
from z3st.utils.non_regression import case_hypotheses, case_paths, finish, load_case, load_yaml, metric
from z3st.utils.utils_extract_xdmf import extract_field_xdmf

# --.. ..- .-.. .-.. --- configuration --.. ..- .-.. .-.. ---
CASE_DIR, _, OUT_JSON = case_paths(__file__)
XDMF = os.path.join(CASE_DIR, "output", "fields.xdmf")
TOLERANCE = 1e-3

geom, inp, mat = load_case(CASE_DIR)
theory = inp.get("beam", {}).get("theory", "timoshenko")
L = float(geom["Lx"])
a = L / 2
bcs = [bc for group in load_yaml(CASE_DIR, "boundary_conditions.yaml")["mechanical"].values() for bc in group]


def at_step(bc, key, n, k):
    """Vector ``bc[key]`` of step k: constant, or one vector per step."""
    v = np.array(bc.get(key, [0.0] * n), float)
    return v[k] if v.ndim == 2 else v


s = section(0.0, mat)
D, _ = stiffness(mat)
D_inv = np.linalg.inv(D)
r_star = np.array([s["N"], s["Mx"], s["My"]])
nodal = ("u_z", "w_x", "w_y", "theta_x", "theta_y")
cellwise = ("N", "Q_x", "Q_y", "M_x", "M_y")
errors = {}

for step in range(2):
    points = {bc["region"]: (at_step(bc, "force", 3, step), at_step(bc, "moment", 2, step))
              for bc in bcs if bc["type"] == "Point_load"}
    # the same line load on both halves
    q = at_step(next(bc for bc in bcs if bc["type"] == "Line_load"), "force", 3, step)
    (F_L, m_L), (F_a, m_a) = points["top"], points["mid"]

    # --.. ..- .-.. .-.. --- reference, one polynomial per half --.. ..- .-.. .-.. ---
    z = Polynomial([0.0, 1.0])
    pieces = []
    start = dict.fromkeys(("u_z", "w_x", "w_y", "theta_x", "theta_y"), 0.0)
    for z0, z1, below in ((0.0, a, 1.0), (a, L, 0.0)):
        p = {"N": F_L[2] + q[2] * (L - z) + below * F_a[2]}
        for i, ax in enumerate("xy"):
            p[f"Q_{ax}"] = F_L[i] + q[i] * (L - z) + below * F_a[i]
            p[f"M_{ax}"] = (m_L[i] + F_L[i] * (L - z) + q[i] * (L - z) ** 2 / 2
                            + below * (m_a[i] + F_a[i] * (a - z)))
        rhs = [p["N"] + r_star[0], p["M_x"] + r_star[1], p["M_y"] + r_star[2]]
        d = [sum(D_inv[i, j] * rhs[j] for j in range(3)) for i in range(3)]   # u_z', theta_x', theta_y'
        p["u_z"] = d[0].integ(lbnd=z0, k=start["u_z"])
        for i, ax in enumerate("xy"):
            p[f"theta_{ax}"] = d[1 + i].integ(lbnd=z0, k=start[f"theta_{ax}"])
            shear = p[f"Q_{ax}"] / s["GA"] if theory == "timoshenko" else 0.0
            p[f"w_{ax}"] = (p[f"theta_{ax}"] + shear).integ(lbnd=z0, k=start[f"w_{ax}"])
        pieces.append(p)
        start = {k: p[k](z1) for k in start}

    # --.. ..- .-.. .-.. --- FEM fields --.. ..- .-.. .-.. ---
    curves = {}
    for name in nodal + cellwise:
        x, _, _, val = extract_field_xdmf(XDMF, name, step_index=step)
        order = np.argsort(x)
        x, val = x[order], val[order]
        if name in cellwise:   # cell means
            h = L / len(x)
            ref = np.array([
                (P := pieces[0 if c < a else 1][name].integ())(c + h / 2) - P(c - h / 2) for c in x
            ]) / h
        else:
            ref = np.where(x <= a, pieces[0][name](x), pieces[1][name](x))
            errors[f"{name}_tip_step{step + 1}"] = metric(val[-1], ref[-1])
        rel = float(np.max(np.abs(val - ref)) / np.max(np.abs(ref)))
        errors[f"{name}_max_step{step + 1}"] = metric(val[np.argmax(np.abs(val))], ref[np.argmax(np.abs(ref))], rel=rel)
        curves[name] = (x, val, ref)
        print(f"[RESULT] step {step + 1} {name:<8} max relative error = {rel:.3e}")

# --.. ..- .-.. .-.. --- plot, last step --.. ..- .-.. .-.. ---
units = {"u_z": "m", "w_x": "m", "w_y": "m", "theta_x": "rad", "theta_y": "rad",
         "N": "N", "Q_x": "N", "Q_y": "N", "M_x": "N m", "M_y": "N m"}
fig, axs = plt.subplots(2, 5, figsize=(22, 8), sharex=True)
for ax, (name, (x, val, ref)) in zip(axs.flat, curves.items()):
    ax.plot(x, val, "o", ms=3, label=f"z3st ({theory})")
    ax.plot(x, ref, "k--", lw=1, label="statics")
    ax.set(xlabel="z (m)", ylabel=f"{name} ({units[name]})")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(CASE_DIR, "output", "beam_1D.png"), dpi=150)

finish(errors, TOLERANCE, OUT_JSON, CASE_DIR, hypotheses=case_hypotheses(CASE_DIR))
