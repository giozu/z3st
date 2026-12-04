"""Generate profile and Monte Carlo uncertainty figures from tabulated results."""
import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import os
from pathlib import Path

STUDY = Path(__file__).resolve().parent
OUT = Path(os.environ.get("OPENMC_STUDY_WORK", STUDY)).resolve() / "results"


def plot(case, option):
    data = json.loads((OUT / f"{case}_{option}.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    rse_max = max(np.max(data[k]["error_percent"]) for k in ("reference", "fine"))
    for name, label, colour in (
        ("reference", "Archivio meeting", "#34495e"),
        ("paired_coarse", "Tally originale nel pilot", "#a94e12"),
        ("fine", "Tally assiale 2× nel pilot", "#007f72"),
    ):
        d = data[name]
        r, z = np.array(d["r_edges_cm"]), np.array(d["z_edges_cm"])
        axis_z = 10 * (z - z[0])
        axes[0, 0].stairs(np.array(d["axial_W"])/np.diff(axis_z), axis_z, label=label, color=colour)
        axes[0, 1].stairs(np.array(d["radial_W"])/np.diff(r*10), r*10, label=label, color=colour)
        if name != "paired_coarse":
            ax = axes[1, 0 if name == "reference" else 1]
            image = ax.pcolormesh(axis_z, r*10, np.array(d["error_percent"]).T, cmap="viridis",
                                  vmin=0, vmax=rse_max, shading="flat")
            ax.set(title=label, xlabel="z dal fondo del fuel (mm)", ylabel="r (mm)")
    axes[0, 0].set(xlabel="z dal fondo del fuel (mm)", ylabel="Potenza per lunghezza (W/mm)",
                  title="Profilo assiale, integrato radialmente")
    axes[0, 1].set(xlabel="r (mm)", ylabel="Potenza per larghezza anulare (W/mm)",
                  title="Profilo radiale, integrato assialmente")
    axes[0, 0].legend(fontsize=8, loc="best")
    axes[0, 1].legend(fontsize=8, loc="best")
    fig.colorbar(image, ax=axes[1, :], label="Errore statistico relativo (%)")
    fig.suptitle(f"{case.upper()} · opzione {option}")
    fig.savefig(OUT / f"{case}_{option}_profiles.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("fe101", "fe103"))
    parser.add_argument("option", choices=("A", "B"))
    args = parser.parse_args()
    plot(args.case, args.option)
