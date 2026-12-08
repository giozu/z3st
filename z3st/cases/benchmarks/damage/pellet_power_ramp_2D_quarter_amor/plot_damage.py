#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Damage field at four heat rates along the ramp -> output/damage_steps.png.
Dashed circle: r/R = 1/sqrt(3), where the hoop stress of the intact pellet
changes sign (compressed inside)."""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from ramp import CASE_DIR, R, inp, read_output

pts, tri, lhr, series = read_output()
Dser = series("Damage")
x, y = pts[:, 0] * 1e3, pts[:, 1] * 1e3
trg = mtri.Triangulation(x, y, tri)
split = inp["damage"]["split"]

k_on = int(np.argmax([D.max() > 0.5 for D in Dser]))  # first step with a crack
steps = [k_on - 1, k_on, int(np.argmin(np.abs(lhr - 4.1e3))), len(lhr) - 1]
fig, axes = plt.subplots(1, 4, figsize=(16, 4.6))
for ax, k in zip(axes.flat, steps):
    ax.tripcolor(trg, np.ravel(Dser[k]), vmin=0, vmax=1, cmap="inferno", shading="gouraud")
    ax.add_patch(plt.Circle((0, 0), R * 1e3 / np.sqrt(3), fill=False, ls="--", color="c", lw=0.8))
    ax.set_aspect("equal")
    ax.set_xlim(x.min() - 0.1, x.max() + 0.1)
    ax.set_ylim(y.min() - 0.1, y.max() + 0.1)
    ax.set_title(f"q' = {lhr[k]/1e3:.2f} kW/m")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
fig.suptitle(f"Damage, split: {split}. Dashed: r/R = 0.577, hoop stress changes sign")
plt.tight_layout()
out = os.path.join(CASE_DIR, "output", "damage_steps.png")
plt.savefig(out, dpi=110)
print(f"[INFO] wrote {out}")
