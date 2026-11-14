#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Hoop stress and rod pressure over storage time for the cases in results/."""
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
source = sys.argv[1] if len(sys.argv) > 1 else "ref"
colors = {"uo2": "#0072B2", "mox": "#D55E00"}
styles = {"0": ":", "0.2": "--", "1": "-"}

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
print(f"{'case':<16}{'hoop at 0 y':>12}{'max':>8}{'at y':>7}{'100 y':>8}   (MPa, wall average)")
for path in sorted(glob.glob(os.path.join(HERE, "results", f"*_{source}.csv"))):
    fuel, f, _ = os.path.basename(path)[:-4].split("_")
    d = np.genfromtxt(path, delimiter=",", names=True)
    lab = f"{fuel.upper()}, {float(f[1:]) * 100:.0f} % of decay He released"
    ax[0].plot(d["time_y"], d["hoop_wall_MPa"], styles[f[1:]], color=colors[fuel], label=lab)
    ax[1].plot(d["time_y"], d["pressure_MPa"], styles[f[1:]], color=colors[fuel], label=lab)
    i = int(np.argmax(d["hoop_wall_MPa"]))
    print(f"{fuel + ' ' + f:<16}{d['hoop_wall_MPa'][0]:>12.1f}{d['hoop_wall_MPa'][i]:>8.1f}"
          f"{d['time_y'][i]:>7.0f}{d['hoop_wall_MPa'][-1]:>8.1f}")
ax[0].axhline(90, color="k", lw=0.8)
ax[0].text(1, 91, "90 MPa", fontsize=8)
ax[0].set_ylabel("clad hoop stress, wall average (MPa)")
ax[1].set_ylabel("rod internal pressure (MPa)")
for a in ax:
    a.set_xlabel("time in storage (years)")
    a.grid(alpha=0.3)
ax[0].legend(fontsize=7)
fig.tight_layout()
out = os.path.join(HERE, "results", f"hoop_stress_{source}.png")
fig.savefig(out, dpi=150)
print(f"[INFO] figure: {out}")
