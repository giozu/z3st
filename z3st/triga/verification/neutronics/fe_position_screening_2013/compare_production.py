"""Compare the audited pilot and the single production statepoint."""
import argparse
import csv
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

from run_position_screening import CRITERIA, FIELDS, ROOT, read_results

METRICS = {
    "deposited_power_W": ("Potenza depositata [W]", "heating_rse"),
    "mean_q_W_m3": ("q''' medio [W/m³]", "heating_rse"),
    "max_bin_q_W_m3": ("q''' massimo locale [W/m³]", "max_bin_q_rse"),
    "fission_s": ("Fissioni [s⁻¹]", "fission_rse"),
    "thermal_flux_n_m2_s": ("Flusso termico [n/(m²·s)]", "thermal_flux_rse"),
    "fast_flux_n_m2_s": ("Flusso veloce [n/(m²·s)]", "fast_flux_rse"),
    "axial_peak": ("Peaking assiale", "axial_peak_rse_upper_bound"),
    "radial_peak": ("Peaking radiale", "radial_peak_rse_upper_bound"),
}
LOCAL = ("max_bin_q_W_m3", "axial_peak", "radial_peak")
SHAPE_OUTLIERS = ("axial_peak", "radial_peak", "axial_imbalance")
LOCAL_Z = 3.2


def scaled_metrics(rows, q, sd):
    for row, mean, se in zip(rows, q, sd, strict=True):
        if np.any(mean <= 0):
            raise ValueError(f"Missing local heating at {row['position']}")
        whole = row["mean_q_W_m3"]
        whole_se = whole * row["heating_rse"]
        low = np.maximum(0, mean - LOCAL_Z * se)
        high = mean + LOCAL_Z * se
        if whole - LOCAL_Z * whole_se <= 0 or low.sum() <= 0:
            raise ValueError(f"Unable to bound local metrics at {row['position']}")
        bounds = {}
        peak_bin = np.unravel_index(mean.argmax(), mean.shape)
        row["max_bin_q_W_m3"] = float(mean[peak_bin])
        row["max_bin_q_rse"] = float(se[peak_bin] / mean[peak_bin])
        row["max_bin_axial_index"], row["max_bin_radial_index"] = map(int, peak_bin)
        row["local_precision_pass"] = row["worst_local_heating_rse"] <= 0.05
        bounds["max_bin_q_W_m3"] = [float(low.max()), float(high.max())]

        # The sum of bin SEs bounds the SE of a band mean with unknown covariance.
        for key, axis in (("axial_peak", 1), ("radial_peak", 0)):
            band = mean.mean(axis=axis)
            band_se_bound = se.mean(axis=axis)
            row[key] = float(band.max() / whole)
            row[METRICS[key][1]] = float(band_se_bound.max() / band.max() + whole_se / whole)
            bounds[key] = [
                max(0.0, float((band - LOCAL_Z * band_se_bound).max())) / (whole + LOCAL_Z * whole_se),
                float((band + LOCAL_Z * band_se_bound).max()) / (whole - LOCAL_Z * whole_se),
            ]

        def imbalance(top, bottom):
            return float((top - bottom) / (top + bottom))

        half = mean.shape[0] // 2
        top, bottom = mean[half:].sum(), mean[:half].sum()
        row["axial_imbalance"] = imbalance(top, bottom)
        imbalance_se_bound = (2 * (bottom * se[half:].sum() + top * se[:half].sum())
                              / (top + bottom)**2)
        row["axial_imbalance_rse_upper_bound"] = (
            float(imbalance_se_bound / abs(row["axial_imbalance"]))
            if row["axial_imbalance"] else None
        )
        bounds["axial_imbalance"] = [
            imbalance(low[half:].sum(), high[:half].sum()),
            imbalance(high[half:].sum(), low[:half].sum()),
        ]
        for key, (_, rse) in METRICS.items():
            if key not in bounds:
                delta = 2 * row[key] * row[rse]
                bounds[key] = [row[key] - delta, row[key] + delta]
        row["screening_intervals"] = bounds


def describe_ranking(members, key):
    ordered = sorted(members, key=lambda r: (-r[key], r["position"]))
    leader, second = ordered[:2]
    low, high = leader["screening_intervals"][key]
    tied = [r["position"] for r in ordered[1:]
            if r["screening_intervals"][key][1] >= low and r["screening_intervals"][key][0] <= high]
    gap = leader[key] - second[key]
    second_low, second_high = second["screening_intervals"][key]
    rse = METRICS[key][1]
    delta_se_ratio = None
    if key not in LOCAL:
        se_bound = leader[key] * leader[rse] + second[key] * second[rse]
        delta_se_ratio = gap / se_bound if se_bound else None
    return ordered, {
        "order": [r["position"] for r in ordered],
        "point_leader": leader["position"],
        "runner_up": second["position"],
        "runner_up_gap_percent_of_leader": 100 * gap / leader[key],
        "runner_up_gap_screening_interval_percent_of_point_leader": [
            100 * (low - second_high) / leader[key],
            100 * (high - second_low) / leader[key],
        ],
        "runner_up_difference_status": "tied/uncertain" if second["position"] in tied else "intervals disjoint",
        "difference_over_upper_bound_SE": delta_se_ratio,
        "overall_status": "tied/uncertain" if tied else "intervals disjoint",
        "indistinguishable_from_leader": tied,
        "candidates": [leader["position"], *tied],
    }


def compare_ranks(pilot, production):
    before, after = pilot["order"], production["order"]
    old_rank = {p: i for i, p in enumerate(before)}
    d2 = sum((old_rank[p] - i)**2 for i, p in enumerate(after))
    n = len(after)
    return {
        "pilot_point_leader": before[0],
        "production_point_leader": after[0],
        "spearman_rho": 1 - 6 * d2 / (n * (n*n - 1)),
        "top5_shared": sorted(set(before[:5]) & set(after[:5])),
        "production_candidates_also_in_pilot_candidate_set": [
            p for p in production["candidates"] if p in pilot["candidates"]
        ],
    }


def shape_outliers(members, key):
    q1, q3 = np.quantile([abs(row[key]) for row in members], [0.25, 0.75])
    fence = float(q3 + 1.5 * (q3 - q1))
    flags, confirmed = [], []
    for row in members:
        if abs(row[key]) <= fence:
            continue
        flags.append(row["position"])
        low, high = row["screening_intervals"][key]
        if row["local_precision_pass"] and max(low, -high, 0) > fence:
            confirmed.append(row["position"])
    return {"upper_fence": fence, "point_estimate_flags": flags, "boundary_candidates": confirmed}


def load_run(root, batch):
    rows, info, q, sd = read_results(root / f"statepoint.{batch}.h5", root / "manifest.json")
    scaled_metrics(rows, q, sd)
    return rows, info


def format_pct(value):
    return f"{100 * value:.2f}%"


def interval_text(bounds):
    return f"[{bounds[0]:.6g}, {bounds[1]:.6g}]"


def report(rows, info, pilot_rows, pilot_info, log, output):
    ranking, pilot_ranking, comparisons, anomalies = {}, {}, {}, {}
    shortlist = {}
    summaries, tables = [], []
    for family, criteria in CRITERIA.items():
        population = [r for r in rows if r["family"] == family]
        baseline = [r for r in pilot_rows if r["family"] == family]
        ranking[family], pilot_ranking[family], comparisons[family], anomalies[family] = {}, {}, {}, {}
        tables.extend([f"## Ranking completi {family}", ""])
        for key, (label, rse) in METRICS.items():
            ordered, statistics = describe_ranking(population, key)
            _, previous = describe_ranking(baseline, key)
            ranking[family][key], pilot_ranking[family][key] = statistics, previous
            comparison = compare_ranks(previous, statistics)
            comparisons[family][key] = comparison
            candidates = statistics["candidates"]
            if key in criteria:
                for p in candidates:
                    shortlist.setdefault(p, []).append(key)
            difference_ratio = statistics["difference_over_upper_bound_SE"]
            significance = statistics["runner_up_difference_status"]
            if difference_ratio is not None:
                significance += f" ({difference_ratio:.2f} × SE limite)"
            summaries.append(
                f"| {family} | {label} | {previous['point_leader']} → "
                f"{statistics['point_leader']} | {comparison['spearman_rho']:.3f} | "
                f"{len(comparison['top5_shared'])}/5 | {statistics['runner_up']} | "
                f"{statistics['runner_up_gap_percent_of_leader']:.3f}% | {significance} | "
                f"{', '.join(statistics['indistinguishable_from_leader']) or '—'} |"
            )
            gap_interval = statistics["runner_up_gap_screening_interval_percent_of_point_leader"]
            tables.extend([f"### {label}", "",
                           f"Intervallo di screening del gap primo–secondo, in percentuale "
                           f"della stima del primo, [{gap_interval[0]:.3f}%, {gap_interval[1]:.3f}%].",
                           "",
                           "| Ordine puntuale | Posizione | Seriale | Stima | RSE o limite | Intervallo | Esito |",
                           "|---:|---|---|---:|---:|---|---|"])
            for i, row in enumerate(ordered, 1):
                position = row["position"]
                status = ""
                if position in candidates:
                    status = statistics["overall_status"]
                    if i == 1:
                        status = f"leader puntuale, {status}"
                if key in LOCAL and not row["local_precision_pass"]:
                    status = (status + "; " if status else "") + "almeno un bin oltre 5%"
                tables.append(f"| {i} | {position} | {row['serial']} | {row[key]:.7g} | "
                              f"{format_pct(row[rse])} | {interval_text(row['screening_intervals'][key])} | "
                              f"{status} |")
            tables.append("")
        for key in SHAPE_OUTLIERS:
            found = shape_outliers(population, key)
            anomalies[family][key] = found
            for p in found["boundary_candidates"]:
                shortlist.setdefault(p, []).append(key)

    lines = [
        "# Screening statico di produzione del core TRIGA Mark II 2013", "",
        "**Questo è uno screening delle condizioni istantanee associate alle posizioni del core 2013, "
        "non un ranking dell'ageing storico dei fuel elements reali.**", "",
        "The screening identifies which 2013 core positions maximize different instantaneous ageing drivers. "
        "It does not identify the real most-aged fuel element because the pre-2013 irradiation state and "
        "subsequent movement history are not yet available.", "",
        "La [metodologia](REPORT_METHOD.md) e l'[audit CSG](TALLY_AUDIT.md) documentano geometria, "
        "normalizzazione a 250 kW e cutoff termico 0–0,625 eV e veloce 1–20 MeV.", "",
        "## Run e convergenza", "",
        f"Un run statico di produzione con {info['particles']:,} particelle per batch, "
        f"{info['batches']} batch totali, {info['inactive']} inattivi, un processo MPI e otto thread. "
        f"Il seed {info['seed']} è indipendente dal seed {pilot_info['seed']} del pilot. "
        "L'XML coincide con quello auditato, salvo statistiche e seed.", "",
        f"`k_eff` produzione **{info['keff'][0]:.6f} ± {info['keff'][1]:.6f}** (1σ). "
        f"Pilot {pilot_info['keff'][0]:.6f} ± {pilot_info['keff'][1]:.6f}.", "",
    ]
    precision = info["precision"]
    width = precision["entropy_window_batches"]
    inactive, batch = info["inactive"], info["batches"]
    windows = precision["entropy_window_means_bits"]
    outside = log.count("outside of entropy box")
    active_entropy = np.array(info["entropy_bits_by_batch"][inactive:])
    active_k = np.array(info["k_generation"][inactive:])
    entropy_blocks = [float(a.mean()) for a in np.array_split(active_entropy, 5)]
    k_blocks = [float(a.mean()) for a in np.array_split(active_k, 5)]
    convergence = bool(precision["entropy_screen_pass"] and outside == 0
                       and max(entropy_blocks) - min(entropy_blocks) <= 0.05)
    lines.extend([
        f"Entropia media [bit] nei batch {inactive-width+1}–{inactive}, "
        f"{inactive+1}–{inactive+width}, {batch-width+1}–{batch}: "
        + ", ".join(f"{v:.5f}" for v in windows)
        + f". Spread {max(windows)-min(windows):.5f} bit, soglia 0,05. "
          f"Avvisi di sorgente fuori griglia {outside}. "
          f"Esito del controllo di convergenza {'superato' if convergence else 'da verificare'}.", "",
        "Medie nei cinque blocchi attivi consecutivi di uguale durata. "
        f"Entropia [bit] {', '.join(f'{v:.5f}' for v in entropy_blocks)}. "
        f"k per generazione {', '.join(f'{v:.5f}' for v in k_blocks)}.", "",
        f"Tempo di calcolo {info['runtime_s']['total']:.1f} s. "
        f"Heating nel fuel attivo {info['active_fuel_power_W']:.2f} W. "
        f"Tasso sorgente {info['source_particles_s']:.6g} s⁻¹. "
        f"RSE del tally comune di normalizzazione {format_pct(info['system_heating_rse'])}. "
        f"Massimo errore relativo di chiusura locale/integrato "
        f"{info['maximum_relative_heating_closure_error']:.3g}.", "",
        "Il log ripete l’avviso del pilot sulla tabella di probabilità Zr96 a 294 K."
        if "Negative value(s) found on probability table for nuclide Zr96" in log else "",
        "", "## Copertura e precisione", "",
        "| Tally | Copertura | RSE mediano | RSE P95 | RSE max | Oltre soglia |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    for key, metric in precision["metrics"].items():
        quantiles = metric["rse_quantiles"]
        lines.append(f"| {key} | {metric['nonzero']}/{metric['expected']} | "
                     f"{format_pct(quantiles['p50'])} | {format_pct(quantiles['p95'])} | "
                     f"{format_pct(quantiles['max'])} | {metric['above_target']} |")
    resolved = sum(r["local_precision_pass"] for r in rows)
    lines.extend([
        "", f"{resolved}/80 posizioni soddisfano il 5% in tutti i 30 bin. Le stime locali "
        "fuori soglia restano visibili con il relativo flag di precisione.", "",
        "## Confronto pilot–produzione e test di separazione", "",
        "I ranking sono ordinati per stima puntuale. La stabilità usa ρ di Spearman e "
        "l'intersezione delle prime cinque posizioni. Per il pilot, le stime locali sono "
        "ricalcolate dallo statepoint e usate a titolo esplorativo.", "",
        "Per gli integrati, gli intervalli sono stima ± 2 SE del tally. La normalizzazione "
        "comune si cancella nel confronto tra posizioni. La somma dei due SE è un limite "
        "superiore a quello della differenza con covarianza ignota. Per i massimi locali, "
        "si prende il massimo dei limiti inferiori e superiori dei 30 bin con moltiplicatore "
        "3,2 SE per tenere conto della selezione del massimo. Per i peaking si propagano "
        "gli estremi di numeratore e denominatore. Il SE di una banda è limitato dalla "
        "media dei SE dei suoi bin. Gli intervalli sono conservativi e non costituiscono "
        "un test globale a p-value esatto. Sovrapposizione significa **tied/uncertain**. "
        "Il gap percentuale è (primo − secondo)/primo. L’RSE del massimo locale si "
        "riferisce al bin di massimo puntuale. Per il peaking il valore tabulato è "
        "un limite superiore linearizzato all’RSE, con covarianze ignote.", "",
        "| Famiglia | Criterio | Leader pilot → produzione | ρ | Top 5 comuni | Secondo | Gap | Separazione primo/secondo | Altri candidati indistinguibili |",
        "|---|---|---|---:|---:|---|---:|---|---|",
        *summaries, "",
        "## Peaking e asimmetria", "",
        "I flag descrittivi usano Q3 + 1,5 IQR per famiglia. Un caso si aggiunge alla "
        "shortlist se supera la soglia con l'intero intervallo e tutti i suoi bin "
        "rispettano il 5% RSE. L'asimmetria qui è assiale.", "",
        "| Famiglia | Grandezza | Soglia | Flag puntuali | Casi supportati |",
        "|---|---|---:|---|---|",
    ])
    for family, metrics in anomalies.items():
        for key, item in metrics.items():
            lines.append(f"| {family} | {key} | {item['upper_fence']:.5g} | "
                         f"{', '.join(item['point_estimate_flags']) or '—'} | "
                         f"{', '.join(item['boundary_candidates']) or '—'} |")

    by_slot = {r["position"]: r for r in rows}
    merged = []
    lines.extend(["", f"## Shortlist accorpata · {len(shortlist)} posizioni", "",
                  "| Posizione | Seriale | Famiglia | Criteri | Valori principali | RSE o limite |",
                  "|---|---|---|---|---|---|"])
    for position in by_slot:
        if position not in shortlist:
            continue
        row = by_slot[position]
        values, errors, names = [], [], []
        for key in shortlist[position]:
            label, rse = METRICS.get(key, ("Asimmetria assiale", "axial_imbalance_rse_upper_bound"))
            names.append(label)
            values.append(f"{row[key]:.6g}")
            errors.append(format_pct(row[rse]))
        lines.append(f"| {position} | {row['serial']} | {row['family']} | "
                     f"{'<br>'.join(names)} | {'<br>'.join(values)} | {'<br>'.join(errors)} |")
        merged.append(dict(position=position, serial=row["serial"], family=row["family"],
                           criteria=shortlist[position],
                           values={key: row[key] for key in shortlist[position]},
                           rse_or_bound={
                               key: row[METRICS[key][1] if key in METRICS
                                        else "axial_imbalance_rse_upper_bound"]
                               for key in shortlist[position]
                           },
                           intervals={key: row["screening_intervals"][key] for key in shortlist[position]}))
    lines.extend([
        "", "## Dati di Pavia per passare alla storia dei fuel elements", "",
        "Servono inventari isotopici o burnup per seriale prima del 2013, mappe di carico "
        "datate e movimentazioni per seriale, oltre a registri di potenza, permanenza "
        "e configurazione del core. La metodologia elenca anche i dati di fabbricazione "
        "e ispezione utili a collegare esposizione e ageing.", "",
        *tables,
    ])
    (output / "POSITION_SCREENING_REPORT.md").write_text("\n".join(lines) + "\n")
    extra = ("max_bin_q_rse", "max_bin_axial_index", "max_bin_radial_index",
             "axial_peak_rse_upper_bound", "radial_peak_rse_upper_bound",
             "axial_imbalance_rse_upper_bound", "local_precision_pass")
    with (output / "position_screening_results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=(*FIELDS, *extra, "boundary_criteria"))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in (*FIELDS, *extra)} |
                            {"boundary_criteria": ";".join(shortlist.get(row["position"], []))})
    payload = dict(info, status="production_extracted", source_convergence_screen_pass=convergence,
                   source_outside_entropy_warnings=outside,
                   active_entropy_block_means_bits=entropy_blocks,
                   active_generation_k_block_means=k_blocks, rankings=ranking,
                   pilot=dict(pilot_info, rankings=pilot_ranking), pilot_production=comparisons,
                   shape_outliers=anomalies, distinct_boundary_count=len(merged),
                   boundary_shortlist=merged, positions=rows)
    (output / "position_screening_results.json").write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")


def verify_run_pair(pilot, production):
    models = [ET.parse(run / "model.xml").getroot() for run in (pilot, production)]
    for model in models:
        settings = model.find("settings")
        for tag in ("particles", "batches", "inactive", "seed"):
            settings.remove(settings.find(tag))
    if ET.tostring(models[0]) != ET.tostring(models[1]):
        raise ValueError("Pilot and production models differ beyond statistics and seed")
    manifests = [json.loads((run / "manifest.json").read_text()) for run in (pilot, production)]
    for key in ("positions", "power_W", "energy_edges_eV", "xs_xml_sha256"):
        if manifests[0][key] != manifests[1][key]:
            raise ValueError(f"Pilot and production differ in {key}")
    if tuple(manifests[1][k] for k in ("particles", "batches", "inactive")) != (10_000, 400, 50):
        raise ValueError("Unexpected production settings")
    log = (production / "transport.log").read_text()
    if not re.search(r"MPI Processes\s*\| 1\s", log) or not re.search(r"OpenMP Threads\s*\| 8\s", log):
        raise ValueError("Expected one MPI process with eight OpenMP threads")
    return log


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", type=Path, default=ROOT / "pilot_run")
    parser.add_argument("--production", type=Path, default=ROOT / "production_run")
    args = parser.parse_args()
    log = verify_run_pair(args.pilot, args.production)
    pilot_rows, pilot_info = load_run(args.pilot, 40)
    rows, info = load_run(args.production, 400)
    report(rows, info, pilot_rows, pilot_info, log, ROOT)


if __name__ == "__main__":
    main()
