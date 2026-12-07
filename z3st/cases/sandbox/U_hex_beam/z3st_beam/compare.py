#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
regime: beam against the closed form, beam_timoshenko_fx.py on the same
elements, and the z3st 3D section mean, all of the same IAEA case (one option
per folder).
"""

import os

import matplotlib.pyplot as plt
import numpy as np

from iaea_section import IAEA, bt, iaea
from z3st.utils.non_regression import case_hypotheses, case_paths, finish, load_case, metric
from z3st.utils.utils_extract_xdmf import extract_field_xdmf

TOLERANCE = 1e-3
STATIONS = {"core_top": 2.5, "ACLP": 3.0, "duct_top": 4.0}   # (m)


def run(case_file):
    case_dir, _, out_json = case_paths(case_file)
    _, _, mat = load_case(case_dir)
    cfg, mat3d, cf, sec, H = iaea(mat["iaea_case"])

    fem = {}
    for name in ("u_z", "w_y"):   # planar hook: the y-z plane
        x, _, _, val = extract_field_xdmf(os.path.join(case_dir, "output", "fields.xdmf"), name)
        order = np.argsort(x)
        fem[name] = (x[order], val[order])
    z, w = fem["w_y"]
    u = fem["u_z"][1]
    script = bt.solve(sec, H, len(z) - 1)
    w_s = np.interp(z, *script["w"])
    u_s = np.interp(z, *script["u_z"])
    three_d = bt.fields_3d(os.path.join(IAEA, mat["iaea_case"]), cfg, mat3d, cf)

    errors = {f"w_{k}": metric(np.interp(zs, z, w), cf.w(np.array([zs]))[0]) for k, zs in STATIONS.items()}
    errors["u_tip"] = metric(u[-1], cf.u_z(np.array([H]))[0])
    errors["w_vs_script"] = metric(w[-1], w_s[-1], rel=np.max(np.abs(w - w_s)) / np.max(np.abs(w_s)))
    errors["u_vs_script"] = metric(u[-1], u_s[-1], rel=np.max(np.abs(u - u_s)) / np.max(np.abs(u_s)))
    if three_d:
        # printed only: the 3D fields file is not on every machine
        print(f"[INFO] w tip, 3D minus beam: {1e3 * (three_d['w'][-1] - w[-1]):+.4f} mm")
    for key, val in errors.items():
        print(f"[RESULT] {key:<20} {val['numerical']:+.6e}  ref {val['reference']:+.6e}  rel {val['rel_error']:.2e}")

    fig, axs = plt.subplots(1, 2, figsize=(10, 6), sharey=True)
    for ax, name, val, ref, key in ((axs[0], "w", w, cf.w(z), "w"), (axs[1], "u", u, cf.u_z(z), "u_z")):
        ax.plot(1e3 * val, z, "-", lw=2, label="z3st regime: beam")
        ax.plot(1e3 * ref, z, "k--", lw=1, label="closed form")
        if three_d:
            ax.plot(1e3 * three_d[key], three_d["z"], ":", color="tab:red", lw=2, label="z3st 3D, section mean")
        ax.set(xlabel=f"{name} (mm)", ylabel="z (m)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle(f"IAEA {mat['iaea_case']}")
    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, "output", "beam_vs_reference.png"), dpi=150)

    finish(errors, TOLERANCE, out_json, case_dir, hypotheses=case_hypotheses(case_dir))
