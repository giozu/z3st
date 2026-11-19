#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Hoop stress, rod pressure and clad creep strain over storage time for the cases in results/."""
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
source = sys.argv[1] if len(sys.argv) > 1 else "ref"
swelling = sys.argv[2] if len(sys.argv) > 2 else "best"
creep = sys.argv[3] if len(sys.argv) > 3 else "none"
start = sys.argv[4] if len(sys.argv) > 4 else "placeholder"
tag = f"{source}_{swelling}_{creep}" + ("" if start == "placeholder" else f"_{start}")
colors = {"uo2": "#0072B2", "mox": "#D55E00"}
styles = {"0": ":", "0.2": "--", "1": "-"}

fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
print(f"{'case':<10}{'hoop 0 y':>9}{'max':>7}{'at y':>6}{'100 y':>7} (MPa)"
      f"{'V_free 0 y':>12}{'100 y':>7} (cm3){'gap 100 y':>10} (um){'creep 1 y':>10}{'100 y':>7} (%)")
for path in sorted(glob.glob(os.path.join(HERE, "results", f"*_f*_{tag}.csv"))):
    fuel, f = os.path.basename(path)[:-4].split("_")[:2]
    d = np.genfromtxt(path, delimiter=",", names=True)
    lab = f"{fuel.upper()}, {float(f[1:]) * 100:.0f} % of decay He released"
    ax[0].plot(d["time_y"], d["hoop_wall_MPa"], styles[f[1:]], color=colors[fuel], label=lab)
    ax[1].plot(d["time_y"], d["pressure_MPa"], styles[f[1:]], color=colors[fuel], label=lab)
    ax[2].plot(d["time_y"], d["creep_hoop_pct"], styles[f[1:]], color=colors[fuel], label=lab)
    i = int(np.argmax(d["hoop_wall_MPa"]))
    print(f"{fuel + ' ' + f:<10}{d['hoop_wall_MPa'][0]:>9.1f}{d['hoop_wall_MPa'][i]:>7.1f}"
          f"{d['time_y'][i]:>6.0f}{d['hoop_wall_MPa'][-1]:>7.1f}"
          f"{d['free_volume_cm3'][0]:>18.2f}{d['free_volume_cm3'][-1]:>7.2f}{d['gap_um'][-1]:>16.1f}"
          f"{np.interp(1.0, d['time_y'], d['creep_hoop_pct']):>15.2f}{d['creep_hoop_pct'][-1]:>7.2f}")
ax[0].axhline(90, color="k", lw=0.8)
ax[0].text(1, 91, "90 MPa", fontsize=8)
ax[0].set_ylabel("clad hoop stress, wall average (MPa)")
ax[1].set_ylabel("rod internal pressure (MPa)")
ax[2].set_ylabel("clad hoop creep strain, wall average (%)")
for a in ax:
    a.set_xlabel("time in storage (years)")
    a.grid(alpha=0.3)
ax[0].legend(fontsize=7)
fig.tight_layout()
out = os.path.join(HERE, "results", f"hoop_stress_{tag}.png")
fig.savefig(out, dpi=150)
print(f"[INFO] figure: {out}")
