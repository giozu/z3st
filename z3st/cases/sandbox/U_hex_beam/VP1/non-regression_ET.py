#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# beam_ET: checks of the Timoshenko beam with E(T) and alpha(T)
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Checks of beam_ET.py on the VP1 case (mesh.msh, 80 elements), each against a
result that does not use the weak form:

    1. constant card: nodal u_z, theta_y of beam1d (output/fields.npz). Not w_y: beam_ET carries the
       thermal shear (gamma*, section 5 of beam_EB_vs_ET_theory_NOTES.md), beam1d is Euler-Bernoulli
    2. E(T) card (Sobolev): free bow from the section sums alone. With no loads
       N = M = 0, so e = D^-1 r* at every z; u_z = int e_0, theta = int e_1
       (trapezoids on a fine grid), clamped at z = 0. Not w_y, as in 1
    4. tip force F on a constant card at T = T_ref: w = F H^3 / (3 EI) + F H / GA
    5. axial pull u_z(H) = F H / EA; tip force in y; tip moments in x and y
    6. a rotation prescribed at an interior station is reproduced
    7. gold: u_z, w_y (m), theta_y (rad) of both cards at core top, LRP and top (18 values) against
       output/non-regression_ET_gold.json, a copy of non-regression_ET.json made by hand from an accepted run.
       It catches a change of the code, not an error of the physics (relative tolerance 1e-8)

Run from VP1 (Allrun); needs output/fields.npz
(beam1d). Writes output/non-regression_ET.json.
"""

import json
import os
import sys

import numpy as np
import yaml

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "beam"))   # beam_common, beam_EB, beam_ET
import beam_ET as be  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SOBOLEV = os.path.join(HERE, "..", "..", "U_hex_shell", "IAEA", "VP1",
                       "1515Ti_Tdependent")
RES = {}
GOLD = os.path.join(HERE, "output", "non-regression_ET_gold.json")   # blessed copy of output/non-regression_ET.json


def check(name, err, tol, unit=""):
    ok = bool(err <= tol)
    RES[name] = {"error": float(err), "tolerance": tol, "status": "PASS" if ok else "FAIL"}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {err:.3e} {unit} (tol {tol:.0e})")
    return ok


def case_with(card=None, **bcs):
    """The VP1 case, the card of the file card, and the boundary_conditions blocks replaced by bcs."""
    c = be.load_case(HERE)
    if card:
        with open(card) as fh:
            c.mat = yaml.safe_load(fh)
    c.bcs = {**c.bcs, **bcs}
    return c


def against_gold(tol=1e-8):
    """Compare the 'numerical' entries of RES with those of output/non-regression_ET_gold.json.

    For each key of the gold, the relative difference |now - gold| / |gold| (-) goes through check().
    No gold file: print a [INFO] line and return True (as z3st: skipped, not failed).
    A key of the gold that is missing from RES counts as a failure.
    Returns True if every entry is within tol.
    """
    if not os.path.exists(GOLD):
        print("[INFO] No GOLD file found: regression check skipped")
        return True
    with open(GOLD) as fh:
        gold = json.load(fh)
    ok = True
    for key, entry in gold.items():
        if "numerical" not in entry:   # an entry of a check (error, tolerance, status), not a frozen value
            continue
        if key not in RES:
            print(f"[FAIL] {key}: in the GOLD, missing from this run")
            ok = False
            continue
        rel = abs(RES[key]["numerical"] - entry["numerical"]) / abs(entry["numerical"])
        ok &= check(f"gold, {key}", rel, tol)
    return ok


def main():
    ok = True

    # 1. constant card against beam1d, at the mesh nodes (m); not w_y: beam_ET has the thermal shear, beam1d none
    c = case_with()
    o = be.solve(c)
    d = np.load(os.path.join(HERE, "output", "fields.npz"))
    zn = o["z"]
    for key, ref, tol in (("u_z_s", "uz_s", 1e-12), ("theta_y_s", "duy_s", 1e-10)):
        ok &= check(f"constant card vs beam1d, {key}", np.abs(np.interp(zn, o["z_s"], o[key])
                    - np.interp(zn, d["z_s"], d[ref])).max(), tol, "m")
    for name in ("core_top", "LRP", "top"):   # values frozen in the gold (against_gold): u_z, w_y (m), theta_y (rad)
        i = int(np.argmin(np.abs(o["z_s"] - c.stations[name])))
        for key in ("u_z", "w_y", "theta_y"):
            RES[f"constant card, {key} at {name}"] = {"numerical": float(o[f"{key}_s"][i])}

    # 2. E(T) card: free bow from D^-1 r*
    card = os.path.join(SOBOLEV, "1515Ti_Tdep_local.yaml")
    c = case_with(card)
    o = be.solve(c)
    z = np.linspace(0.0, c.H, 40001)
    E_fun, eps_fun = be.card_functions(c.mat)
    T = be.temperature(c)
    s = be.section_sums(c.section, T, E_fun, eps_fun, float(c.mat["nu"]), z)
    D = np.stack([np.stack([s["EA"], -s["Sx"], -s["Sy"]], -1), np.stack([-s["Sx"], s["Kxx"], s["Kxy"]], -1),
                  np.stack([-s["Sy"], s["Kxy"], s["Kyy"]], -1)], 1)
    e = np.linalg.solve(D, np.stack([s["N"], s["Mx"], s["My"]], -1)[..., None])[..., 0]
    cum = lambda f: np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))])   # noqa: E731
    uz, th = cum(e[:, 0]), cum(e[:, 2])
    for key, ref, tol in (("u_z_s", uz, 1e-8), ("theta_y_s", th, 1e-7)):   # not w_y (same reason as in 1)
        ok &= check(f"E(T) free bow vs D^-1 r*, {key}", np.abs(np.interp(z, o["z_s"], o[key]) - ref).max(), tol, "m")
    for name in ("core_top", "LRP", "top"):   # values frozen in the gold (against_gold)
        i = int(np.argmin(np.abs(o["z_s"] - c.stations[name])))
        for key in ("u_z", "w_y", "theta_y"):
            RES[f"E(T) card, {key} at {name}"] = {"numerical": float(o[f"{key}_s"][i])}

    # 4. tip force in x, axial pull, constant card at T = T_ref (no thermal load): Timoshenko deflection
    iso = {"thermal": {"steel": [{"type": "expression", "region": "all", "temperature": "673.15 + 0.0 * x"}]}}
    clamp = {"type": "Dirichlet", "region": "bottom", "displacement": [0.0, 0.0, 0.0], "rotation": [0.0, 0.0]}
    F = 1.0e3
    c = case_with(mechanical={"steel": [clamp, {"type": "Neumann", "region": "top", "force": [F, 0.0, F]}]}, **iso)
    o = be.solve(c)
    E, nu, sec = float(c.mat["E"]), float(c.mat["nu"]), c.section
    GA = be.K_SHEAR * E * sec.A / (2.0 * (1.0 + nu))
    ok &= check("tip force, w_x(H) vs F H^3/(3EI) + F H/GA",
                abs(o["w_x_s"][-1] - (F * c.H**3 / (3 * E * sec.I_yy) + F * c.H / GA)), 1e-8, "m")
    ok &= check("axial pull, u_z(H) vs F H/EA", abs(o["u_z_s"][-1] - F * c.H / (E * sec.A)), 1e-12, "m")

    # 5. tip force in y and tip moments (moment m_a conjugate to theta_a): w = F H^3/(3 EI) + F H/GA,
    # theta = m H/EI, w = m H^2/(2 EI), EI of the plane (K_xx for x, K_yy for y; I_xx = int y^2, I_yy = int x^2)
    c = case_with(mechanical={"steel": [clamp, {"type": "Neumann", "region": "top", "force": [0.0, F, 0.0],
                                                "moment": [0.0, 0.0]}]}, **iso)
    o = be.solve(c)
    ok &= check("tip force, w_y(H) vs F H^3/(3EI) + F H/GA",
                abs(o["w_y_s"][-1] - (F * c.H**3 / (3 * E * sec.I_xx) + F * c.H / GA)), 1e-8, "m")
    m = 1.0e3
    for plane, I, mom in (("x", sec.I_yy, [m, 0.0]), ("y", sec.I_xx, [0.0, m])):
        c = case_with(mechanical={"steel": [clamp, {"type": "Neumann", "region": "top", "moment": mom}]}, **iso)
        o = be.solve(c)
        ok &= check(f"tip moment m_{plane}, theta_{plane}(H) vs m H/EI", abs(o[f"theta_{plane}_s"][-1] - m * c.H / (E * I)), 1e-10, "rad")
        ok &= check(f"tip moment m_{plane}, w_{plane}(H) vs m H^2/(2EI)", abs(o[f"w_{plane}_s"][-1] - m * c.H**2 / (2 * E * I)), 1e-10, "m")
        ok &= check(f"tip moment m_{plane}, M_{plane} = m", np.abs(o[f"M{plane}_s"] - m).max() / m, 1e-8, "(relative)")

    # 6. rotation prescribed at the interior station LRP (3 m)
    rot = {"type": "Dirichlet", "region": "LRP", "rotation": [0.0, 1.0e-3]}
    c = case_with(mechanical={"steel": [clamp, rot]}, **iso)
    o = be.solve(c)
    i = int(np.argmin(np.abs(o["z_s"] - 3.0)))
    ok &= check("rotation at LRP", abs(o["theta_y_s"][i] - 1.0e-3), 1e-12, "rad")

    # 7. frozen values of 1 and 2 against the gold
    ok &= against_gold()

    with open(os.path.join(HERE, "output", "non-regression_ET.json"), "w") as fh:
        json.dump(RES, fh, indent=2)
    print("ALL PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
