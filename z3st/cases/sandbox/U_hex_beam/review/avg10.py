#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# avg10: AVERAGE(10) table: participant average without Mitsubishi against theory, beam_ET and Z3ST
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Average (mm) of the participants excluding Mitsubishi (data/bow_*.csv), compared in % with the beam_ET
and Z3ST bows (mm, read from the run files, see below) and with the closed form (VP1: 1.000, 3.250, 12.250 mm; VP2: x 4/3).
Run VP1/Allrun_ET and VP2/Allrun_ET (beam_ET, constant card) and ./Allrun_review (fig_data_vp2.py first) before this script.
"""
import json
import os
import csv, statistics as st
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # U_hex_beam
base = os.path.join(HERE, "data")
files = {"core top": "bow_core_top.csv", "LRP": "bow_LRP.csv", "URP": "bow_URP.csv"}
STN = {"core top": 2.5, "LRP": 3.0, "URP": 4.0}   # stations (m)
theory = {"VP1": {"core top": 1.000, "LRP": 3.250, "URP": 12.250}, "VP2": {"core top": 4/3, "LRP": 13/3, "URP": 49/3}}


def beam_et(case):
    """beam_ET w_y (mm) of the constant card at the stations, from CASE/output/fields_ET_const.npz."""
    d = np.load(os.path.join(ROOT, case, "output", "fields_ET_const.npz"))
    return {h: float(np.interp(z, d["z_s"], d["w_y_s"]) * 1e3) for h, z in STN.items()}


beam = {"VP1": beam_et("VP1"), "VP2": beam_et("VP2")}
rows = json.load(open(os.path.join(ROOT, "VP1", "output", "IAEA_VP1_beam1d_vs_z3st_summary.json")))["rows"]   # Z3ST VP1 (mm)
w_vp2 = json.load(open(os.path.join(HERE, "output", "fig_data_vp2.json")))["Q1"]["w_mm"]                       # Z3ST VP2 Q1 (mm)
z3 = {"VP1": {h: next(r["z3st_mm"] for r in rows if r["z_mm"] == 1000 * z) for h, z in STN.items()}, "VP2": dict(zip(STN, w_vp2))}
for vp, col in (("VP1", "VP1 bow (mm)"), ("VP2", "VP2 bow (mm)")):
    for h, f in files.items():
        rows = list(csv.DictReader(open(base + "/" + f, encoding="utf-8-sig")))
        part = [(r["Participant"], float(r[col])) for r in rows if not r["Participant"].startswith("Linear")]
        ex = [x for x in part if "Mitsubishi" not in x[0]]
        v = [x[1] for x in ex]; avg = st.mean(v)
        print("%s %-8s avg10 %.4f [%.3f, %.3f] n=%d | beam_ET %.3f (%.2f %% vs avg) | Z3ST %.3f (%.2f %% vs avg) | beam vs theory %.3f %%" % (vp, h, avg, min(v), max(v), len(v), beam[vp][h], (beam[vp][h]/avg-1)*100, z3[vp][h], (z3[vp][h]/avg-1)*100, (beam[vp][h]/theory[vp][h]-1)*100))
