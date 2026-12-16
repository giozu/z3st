#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
regime: beam (native card, section of geometry.yaml) against the script of the
same theory on IAEA VP1 (euler: beam/beam_EB.py, timoshenko: beam/beam_ET.py),
same card, wall, T and mesh, and both against statics. One card and one theory
per folder.

Free cantilever under the thermal resultants only: N = Q = M = 0. With the
sums of beam/beam_common.py (y-z plane, the x-z one checked to vanish)::

    u_z' = (Kyy N* + Sy My*) / det,  theta_y' = (Sy N* + EA My*) / det,  det = EA Kyy - Sy^2
    w_y' = theta_y + gamma*_y   (gamma*_y = 0 unless beam.thermal_shear),  all zero at z = 0

integrated element by element with N_GAUSS Gauss points (T has kinks only at
the nodes 1.5 and 2.5 m).
"""

import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import yaml

U_HEX_BEAM = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.join(U_HEX_BEAM, "beam"))
import beam_common  # noqa: E402
import beam_EB  # noqa: E402
import beam_ET  # noqa: E402

from z3st.utils.non_regression import case_hypotheses, case_paths, error_metric, finish, load_yaml, metric  # noqa: E402
from z3st.utils.utils_extract_xdmf import extract_field_xdmf  # noqa: E402

TOLERANCE = 1e-3
N_GAUSS = 8
STATIONS = ("core_top", "LRP", "top")


def vp1_case(case_dir, inp):
    """beam_common case of VP1 with the card of this case; checks that wall and T are those of VP1."""
    c = beam_common.load_case(os.path.join(U_HEX_BEAM, "VP1"))
    c.mat_path = os.path.normpath(os.path.join(case_dir, inp["materials"]["steel"]))
    with open(c.mat_path) as fh:
        c.mat = yaml.safe_load(fh)
    sec = load_yaml(case_dir, "geometry.yaml")["section"]
    same = {"D": c.geo["D"], "t": c.geo["t"], "orientation": c.geo["orientation"], "wall": c.geo["wall"]}
    if any(sec[k] != v for k, v in same.items()) or inp["beam"]["temperature"] != c.bcs["thermal"]["steel"][0]["temperature"]:
        raise ValueError("section or temperature differ from VP1/geometry.yaml, VP1/boundary_conditions.yaml")
    return c


def statics(c, z, thermal_shear):
    """u_z (m), w_y (m), theta_y (rad) at the nodes z (m, sorted), and the sums at z."""
    E_fun, eps_fun = beam_common.card_functions(c.mat)
    T = beam_common.temperature(c)
    nu = float(c.mat["nu"])
    xg, wg = np.polynomial.legendre.leggauss(N_GAUSS)
    xg, wg = 0.5 * (xg + 1.0), 0.5 * wg
    u, w, th = (np.zeros(len(z)) for _ in range(3))
    for i in range(len(z) - 1):
        h = z[i + 1] - z[i]
        zq = z[i] + xg * h
        s = beam_common.section_sums(c.section, T, E_fun, eps_fun, zq)
        det = s["EA"] * s["Kyy"] - s["Sy"] ** 2
        du = (s["Kyy"] * s["N"] + s["Sy"] * s["My"]) / det
        dth = (s["Sy"] * s["N"] + s["EA"] * s["My"]) / det
        g = beam_ET.thermal_shear(c.section, T, E_fun, eps_fun, nu, zq, 0.05 * h)[1] if thermal_shear else 0.0
        u[i + 1] = u[i] + h * wg @ du
        th[i + 1] = th[i] + h * wg @ dth
        w[i + 1] = w[i] + h * th[i] + h * wg @ ((1.0 - xg) * h * dth + g)   # int (z_{i+1} - s) theta' + gamma* ds
    return {"u_z": u, "w_y": w, "theta_y": th}, beam_common.section_sums(c.section, T, E_fun, eps_fun, z)


def run(case_file):
    case_dir, _, out_json = case_paths(case_file)
    inp = load_yaml(case_dir, "input.yaml")
    theory = inp["beam"].get("theory", "timoshenko")
    thermal_shear = bool(inp["beam"].get("thermal_shear", False))
    c = vp1_case(case_dir, inp)
    label = {"euler": "beam_EB", "timoshenko": "beam_ET"}[theory]

    beam = {}
    for name in ("u_z", "w_x", "w_y", "theta_y", "N", "Q_y", "M_y"):
        x, _, _, val = extract_field_xdmf(os.path.join(case_dir, "output", "fields.xdmf"), name)
        order = np.argsort(x)
        beam[name] = (x[order], val[order])
    z = beam["w_y"][0]

    script = (beam_EB if theory == "euler" else beam_ET).solve(c)
    if not np.allclose(script["z"], z, atol=1e-12):
        raise ValueError(f"{label} and regime beam meshes differ")
    at_nodes = np.searchsorted(script["z_s"], script["z"])
    if not np.array_equal(script["z_s"][at_nodes], script["z"]):
        raise ValueError(f"{label} nodes not found among its sample heights z_s")
    ref_s = {k: script[f"{k}_s"][at_nodes] for k in ("u_z", "w_y", "theta_y")}
    ref, s = statics(c, z, thermal_shear)

    errors = {
        "planar_Sx": error_metric(np.max(np.abs(s["Sx"]) / np.sqrt(s["EA"] * s["Kxx"]))),
        "planar_Kxy": error_metric(np.max(np.abs(s["Kxy"]) / np.sqrt(s["Kxx"] * s["Kyy"]))),
        "planar_Mx": error_metric(np.max(np.abs(s["Mx"])) / np.max(np.abs(s["My"]))),
        "w_x_beam": error_metric(np.max(np.abs(beam["w_x"][1])) / np.max(np.abs(beam["w_y"][1]))),
    }
    node = {r: int(np.argmin(np.abs(z - c.stations[r]))) for r in STATIONS}
    for k in ("u_z", "w_y", "theta_y"):
        for who, val in (("beam", beam[k][1]), (label, ref_s[k])):
            for r in (STATIONS if k == "w_y" else ("top",)):
                errors[f"{k}_{r}_{who}_vs_statics"] = metric(val[node[r]], ref[k][node[r]])
        diff = np.max(np.abs(beam[k][1] - ref_s[k])) / np.max(np.abs(ref_s[k]))
        errors[f"{k}_beam_vs_{label}_max"] = metric(beam[k][1][-1], ref_s[k][-1], rel=diff)

    # resultants of a free cantilever: zero, scaled by the thermal ones
    N_sc, M_sc = np.max(np.abs(s["N"])), np.max(np.abs(s["My"]))
    errors["N_beam"] = error_metric(np.max(np.abs(beam["N"][1])) / N_sc)
    errors["M_y_beam"] = error_metric(np.max(np.abs(beam["M_y"][1])) / M_sc)
    errors["Q_y_beam"] = error_metric(np.max(np.abs(beam["Q_y"][1])) * c.H / M_sc)

    for key, val in errors.items():
        print(f"[RESULT] {key:<34} {val['numerical']:+.6e}  ref {val['reference']:+.6e}  rel {val['rel_error']:.2e}")

    labels = {"u_z": "u_z (mm)", "w_y": "w_y (mm)", "theta_y": "theta_y (mrad)"}
    fig, axs = plt.subplots(2, 3, figsize=(14, 8), sharex=True)
    for j, k in enumerate(labels):
        axs[0, j].plot(z, 1e3 * beam[k][1], "o", ms=3, label=f"z3st regime: beam ({theory})")
        axs[0, j].plot(z, 1e3 * ref_s[k], "-", lw=1.5, label=label)
        axs[0, j].plot(z, 1e3 * ref[k], "k--", lw=1, label="statics")
        axs[0, j].set(ylabel=labels[k])
        axs[1, j].plot(z, 1e3 * (beam[k][1] - ref[k]), "o", ms=3, label="regime beam - statics")
        axs[1, j].plot(z, 1e3 * (ref_s[k] - ref[k]), "-", lw=1.5, label=f"{label} - statics")
        axs[1, j].set(xlabel="z (m)", ylabel=f"difference, {labels[k]}")
        for ax in axs[:, j]:
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
    fig.suptitle(f"IAEA VP1, card {os.path.basename(c.mat_path)}, {theory}"
                 f"{' + thermal shear' if thermal_shear else ''}, {len(z) - 1} elements")
    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, "output", f"beam_vs_{label}.png"), dpi=150)

    finish(errors, TOLERANCE, out_json, case_dir, hypotheses=case_hypotheses(case_dir))
