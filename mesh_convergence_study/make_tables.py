"""Generate signed differences and report tables from study and archived metrics."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEVELS = ("coarse", "intermediate", "nominal", "refined")


def load(fe, level):
    path = (ROOT / f"{fe}_{level}/metrics.json" if level in LEVELS[:2]
            else ROOT / "results" / f"{fe}_{level}.json")
    return json.loads(path.read_text())


def quantities(m):
    return {
        "Tmax_K": m["Tmax_K"],
        "gap_min_um": 1e6 * m["gap"]["minimum_m"],
        "fuel_elongation_um": 1e6 * m["delta_length_m"]["fuel"],
        "assembly_elongation_um": 1e6 * m["delta_length_m"]["assembly"],
        "ur_max_um": 1e6 * m["max_abs_ur_m"],
    }


def pct(value, ref):
    return 100 * (value - ref) / ref


def table(head, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |"
                     for row in (head, ["---"] * len(head), *rows))


def compare(fe):
    rows, thermal_gap, mechanics, stress, checks, values = [], [], [], [], [], {}
    ref = load(fe, "refined")
    qref = quantities(ref)
    for level in LEVELS:
        m = load(fe, level)
        q = quantities(m)
        delta = {key: pct(value, qref[key]) for key, value in q.items()}
        r, z = [x * 1000 for x in m["Tmax_rz_m"]]
        dr, dz = [abs(a - b) * 1000 for a, b in zip(m["Tmax_rz_m"], ref["Tmax_rz_m"])]
        zg = m["gap"]["minimum_z_m"] * 1000
        dzg = abs(m["gap"]["minimum_z_m"] - ref["gap"]["minimum_z_m"]) * 1000
        tf, ass = q["fuel_elongation_um"], q["assembly_elongation_um"]
        rows.append([level, m["cell_count"], f'{q["Tmax_K"]:.3f}', f'{delta["Tmax_K"]:+.3f}',
                     f"{r:.3f}, {z:.3f}", f"{dr:.3f}, {dz:.3f}",
                     f'{q["gap_min_um"]:.3f}', f'{delta["gap_min_um"]:+.3f}', f"{zg:.3f}", f"{dzg:.3f}"])
        p = m["contact_pressure_Pa"]
        thermal_gap.append([level, f'{m["Tmin_K"]:.3f}', f'{m["h_gap_W_m2K"]:.3f}',
                           f'{m["gap"]["mean_m"]*1e6:.3f}', "—" if p is None else f"{p:.3g}",
                           "aperto" if m["gap_state"] == "open" else "contatto"])
        mechanics.append([level, f"{tf:.3f} / {tf/1000:.6f}", f'{delta["fuel_elongation_um"]:+.3f}',
                          f"{ass:.3f} / {ass/1000:.6f}", f'{delta["assembly_elongation_um"]:+.3f}',
                          f'{q["ur_max_um"]:.3f}', f'{delta["ur_max_um"]:+.3f}'])
        stress_delta = {}
        for name, regions in m["stress_fixed_bands_Pa"].items():
            interior = regions["interior"]
            ref_inner = ref["stress_fixed_bands_Pa"][name]["interior"]
            change = None if interior is None or ref_inner is None else pct(interior, ref_inner)
            stress_delta[name] = change
            stress.append([level, name, *[f"{regions[key]/1e6:.3f}" if regions[key] is not None else "—"
                                         for key in ("interior", "lower", "upper")],
                           f"{change:+.2f}" if change is not None else "—"])
        values[level] = {"metrics": q, "delta_percent": delta, "Tmax_rz_mm": [r, z], "gap_min_z_mm": zg,
                         "absolute_delta_Tmax_rz_mm": [dr, dz], "absolute_delta_gap_min_z_mm": dzg,
                         "stress_interior_delta_percent": stress_delta}
        if level in LEVELS[:2]:
            p = json.loads((ROOT / f"{fe}_{level}/preflight.json").read_text())
            n = p["cells_by_material"]
            checks.append([level, " × ".join(map(str, p["fuel_subdivisions"])), p["cells_total"], n["fuel"],
                           p["cells_active_clad"], n["aluminum" if fe == "fe101" else "ss304"],
                           ", ".join(f"{x:.3f}" for x in p["fuel_dr_mm"]),
                           ", ".join(f"{x:.3f}" for x in p["fuel_dz_mm"]),
                           len(p["facet_tags"]), f'{p["mapped_power_W"]:.12f}',
                           f'{p["power_difference_W"]:+.2e}', f'{p["source_coverage_error"]:.2e}'])
    sections = [
        ("Preflight delle nuove mesh", table(
            ["Mesh", "Fuel (r × z)", "Totale", "Fuel", "Clad attivo", "Metallo totale", "Δr fuel (mm)",
             "Δz fuel (mm)", "Tag", "Potenza FEM (W)", "FEM − sorgente (W)", "Errore copertura"], checks)),
        ("Temperatura e gap minimo", table(
            ["Mesh", "Celle", "Tmax (K)", "ΔT %", "r,z Tmax (mm)", "|Δr|, |Δz| Tmax (mm)", "Gap min (µm)",
             "Δg %", "z gap min (mm)", "|Δz| gap (mm)"], rows)),
        ("Temperatura minima e stato del gap", table(
            ["Mesh", "Tmin (K)", "h gap (W/m² K)", "Gap medio (µm)", "Pressione (Pa)", "Stato"], thermal_gap)),
        ("Spostamenti", table(
            ["Mesh", "ΔL fuel (µm / mm)", "Δ %", "ΔL assieme (µm / mm)", "Δ %", "max |uᵣ| (µm)", "Δ %"],
            mechanics)),
        ("Von Mises massimo per materiale", table(
            ["Mesh", "Materiale", "Interno (MPa)", "Terminale inf. (MPa)", "Terminale sup. (MPa)",
             "Δ interno %"], stress)),
    ]
    text = f"## {fe.upper()}\n\n" + "\n\n".join(f"### {name}\n\n{content}" for name, content in sections)
    # Pipe characters in table headings must be escaped in Markdown.
    text = text.replace("|Δr|, |Δz|", "Δr assoluto, Δz assoluto").replace("|Δz| gap", "Δz assoluto gap")
    return values, text.replace("max |uᵣ|", "max valore assoluto uᵣ")


def main():
    data, sections = {}, []
    for fe in ("fe101", "fe103"):
        data[fe], text = compare(fe)
        sections.append(text)
    (ROOT / "results/convergence.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    (ROOT / "results/tables.md").write_text("\n\n".join(sections) + "\n")


if __name__ == "__main__":
    main()
