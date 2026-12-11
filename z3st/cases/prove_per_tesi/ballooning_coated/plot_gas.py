#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""ballooning_coated: gas temperature, volume and pressure vs time, from log_z3st.md."""

import re

import matplotlib.pyplot as plt

re_step = re.compile(r"\[STEP \d+/\d+\] t = ([\d.eE+-]+) s")
re_gas = re.compile(r"Gas: T_gas = ([\d.eE+-]+) K, V = ([\d.eE+-]+) m\^3 → p = ([\d.eE+-]+) MPa")

data = {}  # t -> (T, V, p); one gas update per step
t = None
with open("log_z3st.md") as f:
    for line in f:
        if m := re_step.search(line):
            t = float(m.group(1))
        elif (m := re_gas.search(line)) and t is not None:
            data[t] = tuple(float(g) for g in m.groups())

times = sorted(data)
T, V, p = zip(*(data[t] for t in times))

fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
ax1.plot(times, T, color="C3")
ax1.set_ylabel("T gas (K)")
ax2.plot(times, [v * 1e6 for v in V], color="C0")
ax2.set_ylabel("V gas (cm³)")
ax3.plot(times, p, color="C2")
ax3.set_ylabel("p (MPa)")
ax3.set_xlabel("Time (s)")
for ax in (ax1, ax2, ax3):
    ax.grid(alpha=0.5)
fig.tight_layout()
fig.savefig("output/gas_history.png", dpi=200)
print(f"t = {times[-1]:.1f} s: T = {T[-1]:.1f} K, V = {V[-1]:.4e} m^3, p = {p[-1]:.3f} MPa")
