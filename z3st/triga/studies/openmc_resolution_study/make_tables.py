"""Generate compact comparison tables and numerical profile summaries."""
import json
import os
from pathlib import Path

import numpy as np

STUDY = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("OPENMC_STUDY_WORK", STUDY)).resolve()
OUT = ROOT / "results"


def read(name):
    return json.loads((OUT / name).read_text())


def md_table(headers, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |"
                     for row in (headers, ["---"] * len(headers), *rows))


def fmt(values, decimals=3):
    return " / ".join(f"{float(value):.{decimals}f}" for value in values)


def openmc_tables(data):
    rows = []
    for key, label in (("reference", "Archivio meeting"), ("paired_coarse", "Pilot, tally originale"),
                       ("fine", "Pilot, tally assiale 2×")):
        d = data[key]
        rows.append([label, np.size(d["watts"]), f'{d["power_W"]:.6f}',
                     fmt(np.array(d["q_min_volmean_max_W_m3"])/1e6), fmt(d["error_min_mean_max_percent"]),
                     fmt(d["q_peak_r_interval_mm"]), fmt(d["q_peak_z_interval_mm"]),
                     ", ".join(f'z{p["z"]}/r{p["r"]}: {p["error_percent"]:.2f}%' for p in d["worst_bins"][:3])])
    table = md_table(["Sorgente", "Bin", "Potenza (W)", "q‴ min/media vol./max (MW/m³)",
                      "Errore min/media/max (%)", "Bin massimo r (mm)", "Bin massimo z (mm)", "Tre bin più rumorosi"],
                     rows)
    d, a, b = [data[k] for k in ("fine", "reference", "paired_coarse")]
    dz = np.diff(d["z_edges_cm"]) * 10
    fine_density = np.asarray(d["axial_W"])/dz
    density_on_fine = np.asarray(b["axial_W"]).repeat(2)/(2*dz)
    profile = {
        "axial_ref_W": a["axial_W"], "axial_paired_coarse_W": b["axial_W"], "axial_fine_W": d["axial_W"],
        "radial_ref_W": a["radial_W"], "radial_paired_coarse_W": b["radial_W"], "radial_fine_W": d["radial_W"],
        "fine_vs_paired_axial_max_bin_percent": float(100*np.max(np.abs(fine_density/density_on_fine-1))),
        "fine_vs_paired_axial_integrated_L1_percent":
            float(100*np.sum(np.abs((fine_density-density_on_fine)*dz))/d["power_W"]),
        "fine_vs_paired_max_local_bin_percent": float(50*np.max(np.abs(
            data["comparison"]["child_difference_relative_to_parent_mean"]))),
        "q_peak_fine_vs_paired_percent": 100*(d["q_min_volmean_max_W_m3"][-1] /
                                             b["q_min_volmean_max_W_m3"][-1]-1),
        "relative_statistical_error_fine_over_ref_min_mean_max": (
            np.array(d["error_min_mean_max_percent"])/a["error_min_mean_max_percent"]).tolist(),
    }
    return table, profile


def coupling_tables(case, option):
    keys = ("reference", f"{option}_paired", f"{option}_fine")
    labels = ("Archivio meeting", "Pilot, tally originale", "Pilot, tally assiale 2×")
    values, rows, stress = [], [], []
    for key, name in zip(keys, labels):
        f = OUT / f"z3st_{case}_{key}/metrics.json"
        if not f.exists():
            return None, None
        m = json.loads(f.read_text())
        values.append({
            "Tmax_K": m["Tmax_K"], "r_Tmax_mm": m["Tmax_rz_m"][0]*1e3, "z_Tmax_mm": m["Tmax_rz_m"][1]*1e3,
            "gap_min_um": m["gap"]["minimum_m"]*1e6, "z_gap_min_mm": m["gap"]["minimum_z_m"]*1e3,
            "fuel_elongation_um": m["delta_length_m"]["fuel"]*1e6,
            "assembly_elongation_um": m["delta_length_m"]["assembly"]*1e6,
            "max_abs_ur_um": m["max_abs_ur_m"]*1e6,
            "h_gap_W_m2K": m["h_gap_W_m2K"], "contact_pressure_Pa": m["contact_pressure_Pa"],
            "power_source_W": m["preflight"]["power_source_W"], "power_residual_W": m["preflight"]["power_delta_W"],
        })
        stress.append({k: v["interior"]/1e6 for k, v in m["stress_fixed_bands_Pa"].items() if v["interior"] is not None})
    def subtract(a, b):
        return {key: a[key]-b[key] if a[key] is not None else None for key in a}
    absolute = dict(zip(keys, values))
    differences = {"fine_minus_reference": subtract(values[-1], values[0]),
                   "fine_minus_paired": subtract(values[-1], values[1])}
    def print_row(name, d):
        return [name, *["—" if value is None else f"{value:.2e}" if key == "power_residual_W" else f"{value:.4f}"
                        for key, value in d.items()]]
    rows = [print_row(name, metrics) for name, metrics in zip(labels, values)]
    rows.extend(print_row(name, d) for name, d in zip(("Δ fine − archivio", "Δ fine − pilot originale"),
                                                     differences.values()))
    head = ["Sorgente", "Tmax (K)", "r Tmax (mm)", "z Tmax (mm)", "Gap min (µm)", "z gap (mm)", "ΔL fuel (µm)",
            "ΔL assieme (µm)", "Max ur ass. (µm)", "h gap (W/m² K)", "Contatto (Pa)", "P (W)", "P FEM − P (W)"]
    stress_delta = subtract(stress[-1], stress[1])
    stress_rows = [[labels[i], *[f"{v:.4f}" for v in stress[i].values()]] for i in range(len(labels))]
    stress_rows.append(["Δ fine − pilot originale", *[f"{v:+.4f}" for v in stress_delta.values()]])
    return (md_table(head, rows) + "\n\n" + md_table(["Von Mises interiore (MPa)", *stress[-1].keys()],
                                                      stress_rows)), (absolute, differences, stress, stress_delta)


def main():
    report, comp = [], {}
    for case in ("fe101", "fe103"):
        for option in ("A", "B"):
            if not (OUT / f"{case}_{option}.json").exists():
                continue
            data = read(f"{case}_{option}.json")
            table, profile = openmc_tables(data)
            fem, mechanics = coupling_tables(case, option)
            text = f"### {case.upper()} · opzione {option}\n\n{table}"
            if fem is not None:
                text += f"\n\n{fem}"
            report.append(text)
            comp[f"{case}_{option}"] = {"profiles": profile, "coupling": mechanics}
    (OUT / "comparisons.md").write_text("\n\n".join(report) + "\n")
    (OUT / "comparisons.json").write_text(json.dumps(comp, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
