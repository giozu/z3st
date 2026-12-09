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


def profile(field):
    r, z, _, values = extract_field(vtu, field_name=field)
    layer = z[np.abs(z - z_mid).argmin()]
    mask = np.isclose(z, layer, rtol=0, atol=1e-9)
    order = np.argsort(r[mask])
    return r[mask][order] * 1e3, values[mask][order]


r_t, temperature = profile("Temperature")
r_s, stress = profile("Stress (cells)")

fig, ax_s = plt.subplots(layout="constrained")
ax_s.plot(r_s, stress[:, 4] * 1e-6, "o", color="tab:orange")
ax_s.set(xlabel="r [mm]", ylabel=r"$\sigma_{\theta\theta}$ [MPa]")
ax_t = ax_s.twinx()
ax_t.plot(r_t, temperature, "ks", markersize=3)
ax_t.set_ylabel("T [K]")
fig.savefig(vtu.with_name("midplane.png"), dpi=200)
