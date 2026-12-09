"""Compare the two independent 400-batch production statepoints."""
import json
import re

import numpy as np

from compare_production import METRICS, SHAPE_OUTLIERS, compare_ranks, describe_ranking
from compare_production import load_run, shape_outliers
from run_position_screening import CRITERIA, ROOT

GROUPS = (
    ("FE101 · carico termico, flusso termico e fissione", "FE101", CRITERIA["FE101"],
     ("D9", "D11")),
    ("FE103 · carico termico e fissione", "FE103", ("mean_q_W_m3", "fission_s"),
     ("B2",)),
    ("FE103 · flusso veloce", "FE103", ("fast_flux_n_m2_s",), ("B3", "B4", "B5", "B6")),
)


def production_pair():
    runs = (ROOT / "production_run", ROOT / "production_replica_run")
    first_xml, second_xml = [(run / "model.xml").read_bytes() for run in runs]
    first_manifest, second_manifest = [
        json.loads((run / "manifest.json").read_text()) for run in runs
    ]
    first_seed, second_seed = (manifest["seed"] for manifest in (first_manifest, second_manifest))
    old_seed = f"<seed>{first_seed}</seed>".encode()
    new_seed = f"<seed>{second_seed}</seed>".encode()
    if (first_seed == second_seed or first_xml.count(old_seed) != 1
            or second_xml != first_xml.replace(old_seed, new_seed, 1)):
        raise ValueError("The production XML files must differ only in seed")
    excluded = {"seed", "model_xml_sha256"}
    if ({k: v for k, v in first_manifest.items() if k not in excluded}
            != {k: v for k, v in second_manifest.items() if k not in excluded}):
        raise ValueError("Production inputs differ beyond seed and XML hash")

    result = []
    for run in runs:
        rows, info = load_run(run, 400)
        log = (run / "transport.log").read_text()
        if (tuple(info[k] for k in ("particles", "batches", "inactive")) != (10_000, 400, 50)
                or not re.search(r"MPI Processes\s*\| 1\s", log)
                or not re.search(r"OpenMP Threads\s*\| 8\s", log)):
            raise ValueError("Unexpected production configuration")
        batch_entropy = np.asarray(info["entropy_bits_by_batch"])
        blocks = [float(v.mean()) for v in np.array_split(batch_entropy[info["inactive"]:], 5)]
        info["entropy_active_block_means_bits"] = blocks
        info["entropy_outside_warnings"] = log.count("outside of entropy box")
        info["source_convergence_screen_pass"] = bool(
            info["precision"]["entropy_screen_pass"]
            and not info["entropy_outside_warnings"]
            and max(blocks) - min(blocks) <= 0.05
        )
        result.append((rows, info))
    return result


def interval_overlap(a, b):
    return bool(max(a[0], b[0]) <= min(a[1], b[1]))


def value_change(a, b, metric):
    limits_a, limits_b = (r["screening_intervals"][metric] for r in (a, b))
    error = METRICS[metric][1]
    return {
        "first": a[metric],
        "second": b[metric],
        "percent_change_relative_to_first": 100 * (b[metric] / a[metric] - 1),
        "first_rse_or_upper_bound": a[error],
        "second_rse_or_upper_bound": b[error],
        "first_screening_interval": limits_a,
        "second_screening_interval": limits_b,
        "screening_intervals_overlap": interval_overlap(limits_a, limits_b),
    }


def build_comparison(first_rows, second_rows):
    rankings, anomalies = {}, {}
    for family in CRITERIA:
        populations = [[r for r in rows if r["family"] == family]
                       for rows in (first_rows, second_rows)]
        rankings[family] = {}
        for metric in METRICS:
            _, a = describe_ranking(populations[0], metric)
            _, b = describe_ranking(populations[1], metric)
            c = compare_ranks(a, b)
            rankings[family][metric] = {
                "first": a, "second": b, "spearman_rho": c["spearman_rho"],
                "top5_shared": c["top5_shared"],
                "same_candidate_set": set(a["candidates"]) == set(b["candidates"]),
                "candidates_only_first": sorted(set(a["candidates"]) - set(b["candidates"])),
                "candidates_only_second": sorted(set(b["candidates"]) - set(a["candidates"])),
            }
        anomalies[family] = {
            metric: [shape_outliers(members, metric) for members in populations]
            for metric in SHAPE_OUTLIERS
        }

    by_slot_a, by_slot_b = [{r["position"]: r for r in rows} for rows in (first_rows, second_rows)]
    groups, union = [], set()
    for label, family, metrics, reference in GROUPS:
        a, b = [set().union(*(rankings[family][m][run]["candidates"] for m in metrics))
                for run in ("first", "second")]
        if a != set(reference):
            raise ValueError(f"First-production shortlist does not match the reference for {label}")
        union.update(a | b)
        disjoint_values = [
            {"position": p, "metric": m}
            for p in sorted(a & b) for m in metrics
            if not value_change(by_slot_a[p], by_slot_b[p], m)["screening_intervals_overlap"]
        ]
        groups.append({
            "group": label, "family": family, "metrics": metrics, "first": sorted(a), "second": sorted(b),
            "only_first": sorted(a - b), "only_second": sorted(b - a),
            "cross_run_values_with_disjoint_intervals": disjoint_values,
            "confirmed": a == b and not disjoint_values,
        })

    changes = {
        p: {
            "serial": by_slot_a[p]["serial"], "family": by_slot_a[p]["family"],
            "metrics": {m: value_change(by_slot_a[p], by_slot_b[p], m) for m in METRICS},
        }
        for p in sorted(union)
    }
    return rankings, groups, changes, anomalies


def slots(items):
    return ", ".join(items) or "—"


def candidate_slots(items, n):
    return f"tutte ({n})" if len(items) == n else slots(items)


def markdown(first, second, rankings, groups, changes, anomalies):
    accepted = all(run["source_convergence_screen_pass"] and run["precision"]["nonzero_coverage_pass"]
                   for run in (first, second))
    closed = accepted and all(group["confirmed"] for group in groups)
    lines = [
        "# Replica high-stat dello screening TRIGA Mark II 2013", "",
        "**Screening position-based chiuso.** I tre gruppi sono stati replicati entro l’incertezza."
        if closed else
        "**Screening position-based non dichiarato chiuso.** La replica non soddisfa tutte "
        "le condizioni di conferma dei tre gruppi.", "",
        "Questo è uno screening delle condizioni istantanee associate alle posizioni del core 2013, "
        "non un ranking dell'ageing storico dei fuel elements reali.", "",
        "Il confronto usa soltanto i due statepoint di produzione indipendenti. Ciascun run ha "
        "10.000 particelle per batch, 400 batch, 50 inattivi e otto thread. L’XML differisce "
        "solo per il seed. La geometria, i tally, la normalizzazione a 250 kW e i cutoff "
        "0–0,625 eV e 1–20 MeV coincidono.", "",
        "| Run | Seed | k-eff ± 1σ | Copertura integrati | Copertura locale | Spread entropia [bit] | Fuori griglia |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name, run in (("Prima produzione", first), ("Replica", second)):
        p = run["precision"]
        entropy = p["entropy_window_means_bits"]
        integrated = ", ".join(f"{v['nonzero']}/{v['expected']}" for k, v in p["metrics"].items()
                               if k != "local_q")
        local = p["metrics"]["local_q"]
        lines.append(f"| {name} | {run['seed']} | {run['keff'][0]:.6f} ± {run['keff'][1]:.6f} | "
                     f"{integrated} | {local['nonzero']}/{local['expected']} | "
                     f"{max(entropy)-min(entropy):.5f} | {run['entropy_outside_warnings']} |")
    lines.extend([
        "", "## Verifica dei tre gruppi", "",
        "Un gruppo è l’unione dei candidati dei suoi criteri. La conferma richiede gli stessi "
        "membri nei due run e intervalli sovrapposti tra run per i valori di quei membri sui "
        "criteri del gruppo. I run restano separati e le stime non vengono aggregate.", "",
        "| Gruppo | Prima produzione | Replica | Usciti | Entrati | Esito |",
        "|---|---|---|---|---|---|",
    ])
    disjoint_lines = []
    for group in groups:
        lines.append(f"| {group['group']} | {slots(group['first'])} | {slots(group['second'])} | "
                     f"{slots(group['only_first'])} | {slots(group['only_second'])} | "
                     f"{'confermato' if group['confirmed'] else 'non confermato'} |")
        for issue in group["cross_run_values_with_disjoint_intervals"]:
            disjoint_lines.append(f"- Intervalli disgiunti tra run per {issue['position']}, "
                                  f"{METRICS[issue['metric']][0]}.")
    lines.extend([
        "", *disjoint_lines, "", "## Stabilità dei ranking e dei candidati", "",
        "I candidati includono il leader puntuale e tutte le posizioni con intervalli sovrapposti "
        "a quello del leader. Si applicano gli stessi intervalli della prima produzione. "
        "La correlazione di Spearman riguarda l’intero ordinamento puntuale per famiglia.", "",
        "| Famiglia | Criterio | Leader 1 → 2 | Spearman ρ | Top 5 comuni | Candidati run 1 | Candidati run 2 | Solo run 1 | Solo run 2 |",
        "|---|---|---|---:|---:|---|---|---|---|",
    ])
    for family, metrics in rankings.items():
        for metric, item in metrics.items():
            a, b = item["first"], item["second"]
            lines.append(
                f"| {family} | {METRICS[metric][0]} | {a['point_leader']} → {b['point_leader']} | "
                f"{item['spearman_rho']:.4f} | {len(item['top5_shared'])}/5 | "
                f"{candidate_slots(a['candidates'], len(a['order']))} | "
                f"{candidate_slots(b['candidates'], len(b['order']))} | "
                f"{slots(item['candidates_only_first'])} | {slots(item['candidates_only_second'])} |"
            )
    lines.extend([
        "", "I casi separati di peaking o asimmetria supportati dagli intervalli, "
        "con la regola già adottata, sono riportati qui.", "",
        "| Famiglia | Metrica | Prima produzione | Replica |",
        "|---|---|---|---|",
    ])
    for family, metrics in anomalies.items():
        for metric, (a, b) in metrics.items():
            lines.append(f"| {family} | {metric} | {slots(a['boundary_candidates'])} | "
                         f"{slots(b['boundary_candidates'])} |")
    lines.extend([
        "", "## Variazione dei valori dei boundary candidates", "",
        "Variazione percentuale rispetto alla prima produzione. La tabella include l’unione "
        "dei membri dei tre gruppi nei due run. † indica intervalli disgiunti tra run. "
        "Il JSON riporta anche valori assoluti, RSE o limiti e intervalli.", "",
        "| Posizione | Famiglia | Seriale | Potenza | q''' medio | q''' max | Fissioni | "
        "Flusso termico | Flusso veloce | Peaking assiale | Peaking radiale |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for p, record in changes.items():
        values = [
            f"{v['percent_change_relative_to_first']:+.3f}%"
            + ("" if v["screening_intervals_overlap"] else " †")
            for v in record["metrics"].values()
        ]
        lines.append(f"| {p} | {record['family']} | {record['serial']} | " + " | ".join(values) + " |")
    return closed, "\n".join(lines) + "\n"


def main():
    (a, first), (b, second) = production_pair()
    rankings, groups, changes, anomalies = build_comparison(a, b)
    closed, text = markdown(first, second, rankings, groups, changes, anomalies)
    (ROOT / "PRODUCTION_REPLICATION_REPORT.md").write_text(text)
    result = dict(first_run=first, replica_run=second, rankings=rankings, groups=groups,
                  boundary_value_changes=changes, shape_outliers=anomalies,
                  screening_closed=closed)
    (ROOT / "production_replication_results.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
