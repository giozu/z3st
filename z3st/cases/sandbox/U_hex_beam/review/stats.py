#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# stats: IWGFR VP1/VP2 participant statistics at the three stations
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Min, max, average (mm) and spread (%) of the participant bows of data/bow_*.csv (the 'Linear' row is the
linear theory, not a participant), also without the lowest value (n = 10). Z3ST and ANSYS bows (mm) are
read from the stored VP1 comparison U_hex_shell/results/bowing_corner-corner_IAEA_VP1/z-gradient/vs_Ansys_summary.json;
the spread is (max - min) / average in %.
"""
import json
import os
import csv, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
base = os.path.join(HERE, "data")
files = {"core top (2500)": "bow_core_top.csv", "LRP (3000)": "bow_LRP.csv", "URP (4000)": "bow_URP.csv"}
ANSYS = os.path.join(HERE, "..", "..", "U_hex_shell", "results", "bowing_corner-corner_IAEA_VP1", "z-gradient", "vs_Ansys_summary.json")
stations = json.load(open(ANSYS))["stations"]
z3st = {k: next(s["w_z3st_mm"] for s in stations if s["z_m"] == z) for k, z in zip(files, (2.5, 3.0, 4.0))}
ansys = {k: next(s["w_Ansys z_gradient_mm"] for s in stations if s["z_m"] == z) for k, z in zip(files, (2.5, 3.0, 4.0))}
for k, f in files.items():
    rows = list(csv.DictReader(open(base + "/" + f, encoding="utf-8-sig")))
    part = [r for r in rows if not r["Participant"].startswith("Linear")]
    theory = [r for r in rows if r["Participant"].startswith("Linear")][0]
    for col in ("VP1 bow (mm)", "VP2 bow (mm)"):
        v = [float(r[col]) for r in part]
        avg = st.mean(v)
        spread = (max(v) - min(v)) / avg * 100
        # 10 without the lowest (Mitsubishi is the lowest at every station; avg10.py drops it by name)
        v10 = sorted(v)[1:]
        avg10 = st.mean(v10)
        spread10 = (max(v10) - min(v10)) / avg10 * 100
        print(k, col, "n", len(v), "min", min(v), "max", max(v), "avg %.4f" % avg, "spread %.3f%%" % spread,
              "| avg10 %.4f spread10 %.3f%%" % (avg10, spread10), "| theory", theory[col])
        if col.startswith("VP1"):
            z = z3st[k]
            print("   Z3ST %.4f: vs avg %.2f%%, vs theory %.2f%%, inside band: %s; ANSYS %.4f vs avg %.2f%%" % (
                z, (z - avg) / avg * 100, (z - float(theory[col])) / float(theory[col]) * 100,
                min(v) <= z <= max(v), ansys[k], (ansys[k] - avg) / avg * 100))
    # which participants are below/above Z3ST
    v1 = [(r["Participant"], float(r["VP1 bow (mm)"])) for r in part]
    print("   below Z3ST:", [n for n, x in v1 if x < z3st[k]])
