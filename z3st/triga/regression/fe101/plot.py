from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import yaml

from z3st.utils.utils_extract_vtu import extract_field

case = Path(__file__).resolve().parent
files = sorted((case / "output").glob("*.vtu"))
if not files and len(sys.argv) == 1:
    raise SystemExit("Nessun file VTU in output/. Uso: python plot.py [file.vtu]")
vtu = Path(sys.argv[1]) if len(sys.argv) > 1 else files[-1]
planes = yaml.safe_load((case / "geometry.yaml").read_text())["axial_planes_m"]
z_mid = (planes["fuel_bottom"] + planes["fuel_top"]) / 2


# Profilo radiale alla mezzeria
r_t, z_t, _, temperature = extract_field(vtu, field_name="Temperature")
r_s, z_s, _, cell_stress = extract_field(vtu, field_name="Stress (cells)")
mid_t = np.isclose(z_t, z_t[np.abs(z_t - z_mid).argmin()], rtol=0, atol=1e-9)
mid_s = np.isclose(z_s, z_s[np.abs(z_s - z_mid).argmin()], rtol=0, atol=1e-9)

fig, ax_s = plt.subplots(layout="constrained")
ax_s.plot(r_s[mid_s] * 1e3, cell_stress[mid_s, 4] * 1e-6, "o", color="tab:orange")
ax_s.set(xlabel="r [mm]", ylabel=r"$\sigma_{	heta	heta}$ [MPa]")
ax_t = ax_s.twinx()
ax_t.plot(r_t[mid_t] * 1e3, temperature[mid_t], "ks", markersize=3)
ax_t.set_ylabel("T [K]")
fig.savefig(vtu.with_name("midplane.png"), dpi=200)

# Profilo assiale a r = 0
r_s, z_s, _, point_stress = extract_field(vtu, field_name="Stress (points)")
axis_t = np.isclose(r_t, 0, atol=1e-9)
axis_s = np.isclose(r_s, 0, atol=1e-9)

fig, ax_s = plt.subplots(layout="constrained")
ax_s.plot(z_s[axis_s] * 1e3, point_stress[axis_s, 4] * 1e-6, "o", color="tab:orange")
ax_s.set(xlabel="z [mm]", ylabel=r"$\sigma_{	heta	heta}$ [MPa]")
ax_t = ax_s.twinx()
ax_t.plot(z_t[axis_t] * 1e3, temperature[axis_t], "ks", markersize=3)
ax_t.set_ylabel("T [K]")
fig.savefig(vtu.with_name("axis.png"), dpi=200)
