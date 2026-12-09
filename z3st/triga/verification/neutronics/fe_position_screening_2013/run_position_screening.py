"""Prepare static OpenMC inputs or extract an existing screening statepoint."""
import argparse
from contextlib import redirect_stdout
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import openmc

ROOT = Path(__file__).resolve().parent
POWER_W = 250_000.0
EV_J = 1.602176634e-19
ENERGY_EV = [0.0, 0.625, 1.0e6, 20.0e6]
N_AXIAL, N_RADIAL = 10, 3
CRITERIA = {
    "FE101": ("mean_q_W_m3", "thermal_flux_n_m2_s", "fission_s"),
    "FE103": ("mean_q_W_m3", "fast_flux_n_m2_s", "fission_s"),
}
FIELDS = (
    "position", "serial", "family", "pin_cell_id", "active_volume_cm3",
    "deposited_power_W", "mean_q_W_m3", "max_bin_q_W_m3", "fission_s",
    "thermal_flux_n_m2_s", "fast_flux_n_m2_s", "axial_peak", "radial_peak",
    "axial_imbalance", "heating_rse", "fission_rse", "thermal_flux_rse",
    "fast_flux_rse", "worst_local_heating_rse",
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_geometry(notebook, xs):
    # Use only the geometry/material/settings cells of the trusted thesis notebook.
    cells = json.loads(notebook.read_text())["cells"]
    excerpts = {4: "# Nomenclature", 6: "# Control rod", 7: "# Planes",
                9: "# Inline plot", 10: "# Fuel element 101", 11: "# Fuel element 103",
                12: "# Central Channel", 13: "# TRANS rod", 14: "# REG rod",
                15: "# SHIM rod", 16: "# Dummy channel", 17: "# Rabbit",
                18: "# Reflector", 19: "# Core universe", 20: "# Geometry definitions",
                24: "# OpenMC simulation parameters"}
    openmc.config["cross_sections"] = str(xs)
    namespace = {"np": np, "openmc": openmc}
    with redirect_stdout(io.StringIO()):
        for index, heading in excerpts.items():
            cell = cells[index]
            source = "".join(cell["source"])
            if cell["cell_type"] != "code" or not source.startswith(heading):
                raise ValueError(f"Unexpected full-core notebook cell {index}")
            if index == 9:
                source = source.replace("inline_plot = True", "inline_plot = False")
            exec(compile(source, f"{notebook}:cell{index}", "exec"), namespace)
    return namespace


def inventory(ns, serial_map):
    with serial_map.open(newline="", encoding="utf-8-sig") as stream:
        source = list(csv.DictReader(stream))
    if len(source) != 80 or len({r["core_position"] for r in source}) != 80:
        raise ValueError("Expected 80 unique mapped positions")
    if len({r["FE_number"] for r in source}) != 80 or any(not r["FE_number"] for r in source):
        raise ValueError("Expected 80 unique, nonempty serial numbers")
    mapped = {r["core_position"]: r for r in source}
    rows = []
    for pin in ns["core_universe"].cells.values():
        if pin.fill not in (ns["fuel_101_universe"], ns["fuel_103_universe"]):
            continue
        family = "101" if pin.fill is ns["fuel_101_universe"] else "103"
        ring, j = divmod(pin.id, 100)
        i = ring - 3
        position = f"{'ABCDEF'[i]}{(i - j) % ns['num_pins'][i] + 1}"
        entry = mapped.pop(position)
        if entry["fuel_type"] != f"Fuel {family}":
            raise ValueError(f"Family disagrees with serial map at {position}")
        rows.append({"position": position, "serial": entry["FE_number"],
                     "family": f"FE{family}", "pin_cell_id": pin.id,
                     "active_volume_cm3": float(ns[f"V_FE{family}"])})
    if mapped or sum(r["family"] == "FE101" for r in rows) != 50:
        raise ValueError("Core model and mapped inventory disagree")
    return sorted(rows, key=lambda r: (r["position"][0], int(r["position"][1:])))


def subdivide(ns, row):
    pin = ns["core_universe"].cells[row["pin_cell_id"]]
    family = row["family"][2:]
    original = ns[f"fuel_{family}_cell"]
    bottom, top = (ns[f"{end}_active_{family}"] for end in ("bot", "top"))
    outer = ns["r_fuel_101" if family == "101" else "r_fuel_outer_103"]
    inner = ns["r_fuel_inner_103"] if family == "103" else None
    z = np.linspace(bottom.z0, top.z0, N_AXIAL + 1)
    r2 = np.linspace(inner.r**2 if inner else 0.0, outer.r**2, N_RADIAL + 1)
    z_planes = [bottom, *(openmc.ZPlane(z0=v) for v in z[1:-1]), top]
    cylinders = [inner, *(openmc.ZCylinder(r=math.sqrt(v)) for v in r2[1:-1]), outer]
    material = original.fill.clone()
    material.name = f"{row['family']} at {row['position']}"
    material.volume = row["active_volume_cm3"]
    material.depletable = False
    children = [c.clone(clone_materials=False, clone_regions=False)
                for c in pin.fill.cells.values() if c is not original]
    local_cells = []
    for iz in range(N_AXIAL):
        for ir in range(N_RADIAL):
            region = +z_planes[iz] & -z_planes[iz + 1] & -cylinders[ir + 1]
            if cylinders[ir] is not None:
                region &= +cylinders[ir]
            cell = openmc.Cell(fill=material, region=region)
            local_cells.append(cell)
    pin.fill = openmc.Universe(cells=[*children, *local_cells])
    for iz in range(N_AXIAL):
        for ir in range(N_RADIAL):
            x0, y0, z0 = pin.translation
            point = (x0 + math.sqrt((r2[ir] + r2[ir + 1]) / 2),
                     y0, z0 + (z[iz] + z[iz + 1]) / 2)
            if ns["geometry"].find(point)[-1] is not local_cells[iz * N_RADIAL + ir]:
                raise ValueError(f"Discretization point check failed at {row['position']}")
    row.update({"material_id": material.id, "local_cell_ids": [c.id for c in local_cells],
                "z_edges_cm": z.tolist(), "r_squared_edges_cm2": r2.tolist()})


def make_tally(name, scores, *filters):
    tally = openmc.Tally(name=name)
    tally.scores = scores
    tally.filters = list(filters)
    tally.estimator = "tracklength"
    return tally


def prepare(args):
    notebook, serial_map, xs = (p.resolve() for p in (args.notebook, args.serial_map, args.xs))
    if not xs.is_file():
        raise FileNotFoundError(xs)
    ns = load_geometry(notebook, xs)
    rows = inventory(ns, serial_map)
    provenance = {"notebook_sha256": digest(notebook), "serial_map_sha256": digest(serial_map),
                  "xs_xml_sha256": digest(xs)}
    if args.inventory_only:
        write_results(args.output, rows, dict(provenance, status="pending_transport",
                                             power_W=POWER_W, energy_edges_eV=ENERGY_EV))
        return
    ns["geometry"].determine_paths()
    for row in rows:
        original = ns[f"fuel_{row['family'][2:]}_cell"]
        matches = [(i, path) for i, path in enumerate(original.paths)
                   if f"->c{row['pin_cell_id']}->" in path]
        if len(matches) != 1:
            raise ValueError(f"Expected one original fuel instance at {row['position']}")
        row["original_instance"], row["original_path"] = matches[0]
    # Keep the original nonfuel regions and compositions in each replacement universe.
    for row in rows:
        subdivide(ns, row)
    materials = openmc.Materials(ns["geometry"].get_all_materials().values())
    materials.cross_sections = str(xs)
    fuel_filter = openmc.MaterialFilter([r["material_id"] for r in rows])
    local_filter = openmc.CellFilter([c for r in rows for c in r["local_cell_ids"]])
    tallies = openmc.Tallies([
        make_tally("system heating", ["heating-local"]),
        make_tally("fuel integrated", ["heating-local", "fission"], fuel_filter),
        make_tally("fuel group flux", ["flux"], fuel_filter, openmc.EnergyFilter(ENERGY_EV)),
        make_tally("fuel local heating", ["heating-local"], local_filter),
    ])
    settings = ns["settings_file"]
    settings.run_mode = "eigenvalue"
    settings.particles = args.particles
    settings.batches = args.batches
    settings.inactive = args.inactive
    settings.seed = args.seed
    settings.output = {"tallies": False}
    entropy = openmc.RegularMesh()
    entropy.lower_left = (-55, -55, -10)
    entropy.upper_right = (55, 55, 100)
    entropy.dimension = (20, 20, 22)
    settings.entropy_mesh = entropy
    args.output.mkdir(parents=True, exist_ok=False)
    openmc.Model(ns["geometry"], materials, settings, tallies).export_to_model_xml(
        args.output / "model.xml"
    )
    manifest = {
        "power_W": POWER_W, "energy_edges_eV": ENERGY_EV,
        "particles": args.particles, "batches": args.batches, "inactive": args.inactive,
        "seed": args.seed, **provenance,
        "model_xml_sha256": digest(args.output / "model.xml"),
        "positions": rows,
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def verify_filter(tally, axis, kind, bins):
    if not isinstance(tally.filters[axis], kind) or not np.array_equal(tally.filters[axis].bins, bins):
        raise ValueError(f"Unexpected filter bins for {tally.name}")


def audit(manifest_path):
    manifest = json.loads(manifest_path.read_text())
    xml = manifest_path.with_name("model.xml")
    if digest(xml) != manifest["model_xml_sha256"]:
        raise ValueError("Prepared model XML differs from the manifest")
    model = openmc.Model.from_model_xml(xml)
    model.geometry.determine_paths()
    cells = model.geometry.get_all_cells()
    positions = manifest["positions"]
    tally = {t.name: t for t in model.tallies}
    materials = [r["material_id"] for r in positions]
    local_ids = [c for r in positions for c in r["local_cell_ids"]]
    if len(set(materials)) != 80 or len(set(local_ids)) != 2400:
        raise ValueError("Expected 80 distinct material IDs and 2400 distinct local cell IDs")
    verify_filter(tally["fuel integrated"], 0, openmc.MaterialFilter, materials)
    verify_filter(tally["fuel group flux"], 0, openmc.MaterialFilter, materials)
    verify_filter(tally["fuel local heating"], 0, openmc.CellFilter, local_ids)
    edges = manifest["energy_edges_eV"]
    verify_filter(tally["fuel group flux"], 1, openmc.EnergyFilter, list(zip(edges[:-1], edges[1:])))
    if tally["system heating"].filters or model.settings.photon_transport:
        raise ValueError("Expected unfiltered neutron-only system heating")
    fuel_leaves = set()
    for cell in cells.values():
        if isinstance(cell.fill, openmc.Material) and cell.fill.id in materials:
            fuel_leaves.add(cell.id)
    if fuel_leaves != set(local_ids):
        raise ValueError("Fuel tally materials occur outside the designated fuel leaves")
    if len({cells[r["pin_cell_id"]].fill.id for r in positions}) != 80:
        raise ValueError("Expected 80 distinct single-position fuel universes")
    print("| Integrated bin | Local bins | Original CSG path | Original instance | "
          "New material ID | New leaf IDs | Slot | Family | Serial |")
    print("|---:|---:|---|---:|---:|---:|---|---|---|")
    for i, row in enumerate(positions):
        pin = cells[row["pin_cell_id"]]
        x, y, dz = pin.translation
        z, r2 = map(np.asarray, (row["z_edges_cm"], row["r_squared_edges_cm2"]))
        volumes = math.pi * np.diff(z)[:, None] * np.diff(r2)
        volume = row["active_volume_cm3"]
        if not np.allclose(volumes, volume / (N_RADIAL * N_AXIAL), rtol=1e-12, atol=0):
            raise ValueError(f"Volume mismatch at {row['position']}")
        for k, leaf in enumerate(row["local_cell_ids"]):
            iz, ir = divmod(k, N_RADIAL)
            c = cells[leaf]
            point = (x + math.sqrt((r2[ir] + r2[ir+1]) / 2), y,
                     dz + (z[iz] + z[iz+1]) / 2)
            if (c.num_instances != 1 or f"->c{pin.id}->" not in c.paths[0]
                    or model.geometry.find(point)[-1] is not c or c.fill.id != row["material_id"]):
                raise ValueError(f"Leaf mapping mismatch at {row['position']} local bin {k}")
            surfaces = c.region.get_surfaces().values()
            z_actual = sorted(float(v.z0) for v in surfaces if isinstance(v, openmc.ZPlane))
            r_actual = sorted(float(v.r)**2 for v in surfaces if isinstance(v, openmc.ZCylinder))
            r_expected = [v for v in r2[ir:ir+2] if v > 0]
            if not np.allclose(z_actual, z[iz:iz+2]) or not np.allclose(r_actual, r_expected):
                raise ValueError(f"CSG surfaces do not match volume edges at leaf {leaf}")
        if row["position"] in {"B1", "B2", "C1", "D3", "E1", "F7"}:
            first, last = row["local_cell_ids"][0], row["local_cell_ids"][-1]
            print(f"| {i} | {30*i}–{30*i+29} | `{row['original_path']}` | "
                  f"{row['original_instance']} | {row['material_id']} | {first}–{last} | "
                  f"{row['position']} | {row['family']} | {row['serial']} |")


def read_results(statepoint, manifest_path):
    manifest = json.loads(manifest_path.read_text())
    if digest(manifest_path.with_name("model.xml")) != manifest["model_xml_sha256"]:
        raise ValueError("Prepared model XML differs from the manifest")
    positions = manifest.pop("positions")
    with openmc.StatePoint(statepoint, autolink=False) as sp:
        for key, observed in (("particles", sp.n_particles), ("batches", sp.current_batch),
                              ("inactive", sp.n_inactive), ("seed", sp.seed)):
            if observed != manifest[key]:
                raise ValueError(f"Statepoint {key} differs from manifest")
        norm = sp.get_tally(name="system heating", scores=["heating-local"])
        heating = float(norm.mean.item())
        if not np.isfinite(heating) or heating <= 0:
            raise ValueError("Invalid system heating normalization")
        scale = manifest["power_W"] / (heating * EV_J)
        whole = sp.get_tally(name="fuel integrated", scores=["heating-local", "fission"])
        flux = sp.get_tally(name="fuel group flux", scores=["flux"])
        local = sp.get_tally(name="fuel local heating", scores=["heating-local"])
        materials = [r["material_id"] for r in positions]
        verify_filter(whole, 0, openmc.MaterialFilter, materials)
        verify_filter(flux, 0, openmc.MaterialFilter, materials)
        edges = manifest["energy_edges_eV"]
        verify_filter(flux, 1, openmc.EnergyFilter, list(zip(edges[:-1], edges[1:])))
        verify_filter(local, 0, openmc.CellFilter, [c for r in positions for c in r["local_cell_ids"]])
        n = len(positions)
        integrated = whole.mean.reshape(n, 2)
        integrated_sd = whole.std_dev.reshape(n, 2)
        grouped = flux.mean.reshape(n, 3)[:, [0, 2]]
        grouped_sd = flux.std_dev.reshape(n, 3)[:, [0, 2]]
        bins = local.mean.reshape(n, N_AXIAL, N_RADIAL)
        bins_sd = local.std_dev.reshape(bins.shape)
        if any(not np.all(np.isfinite(a)) for a in
               (integrated, integrated_sd, grouped, grouped_sd, bins, bins_sd)):
            raise ValueError("Non-finite tally result")
        if np.any(integrated < 0) or np.any(grouped < 0) or np.any(bins < 0):
            raise ValueError("Unexpected negative whole-fuel or local score")
        if not np.allclose(bins.sum(axis=(1, 2)), integrated[:, 0], rtol=1e-6, atol=0):
            raise ValueError("Local heating does not close against whole-fuel heating")
        rows = []
        local_q, local_q_sd = [], []
        for i, position in enumerate(positions):
            row = {k: position[k] for k in FIELDS if k in position}
            volume = row["active_volume_cm3"]
            power = integrated[i, 0] * scale * EV_J
            mean_q = power / (volume * 1e-6)
            q = bins[i] * scale * EV_J / (volume * 1e-6 / (N_AXIAL * N_RADIAL))
            local_q.append(q)
            local_q_sd.append(bins_sd[i] * scale * EV_J / (volume * 1e-6 / (N_AXIAL * N_RADIAL)))
            rse = bins_sd[i] / bins[i] if np.all(bins[i] > 0) else None
            resolved = mean_q > 0 and rse is not None and float(rse.max()) <= 0.05
            axial = q.mean(axis=1)
            thermal, fast = grouped[i] * scale * 1e4 / volume
            row.update(
                deposited_power_W=power, mean_q_W_m3=mean_q,
                max_bin_q_W_m3=float(q.max()) if resolved else None,
                fission_s=integrated[i, 1] * scale, thermal_flux_n_m2_s=thermal,
                fast_flux_n_m2_s=fast, axial_peak=float(axial.max() / mean_q) if resolved else None,
                radial_peak=float(q.mean(axis=0).max() / mean_q) if resolved else None,
                axial_imbalance=float((axial[N_AXIAL // 2:].sum() -
                                       axial[:N_AXIAL // 2].sum()) / axial.sum()) if resolved else None,
                heating_rse=relative_error(integrated_sd[i, 0], integrated[i, 0]),
                fission_rse=relative_error(integrated_sd[i, 1], integrated[i, 1]),
                thermal_flux_rse=relative_error(grouped_sd[i, 0], grouped[i, 0]),
                fast_flux_rse=relative_error(grouped_sd[i, 1], grouped[i, 1]),
                worst_local_heating_rse=float(rse.max()) if rse is not None else None,
            )
            rows.append(row)
        info = dict(manifest, status="transport_extracted", statepoint_sha256=digest(statepoint),
                    keff=[float(sp.keff.nominal_value), float(sp.keff.std_dev)],
                    source_particles_s=scale, system_heating_rse=float(norm.std_dev.item() / heating))
        closure = np.divide(np.abs(bins.sum(axis=(1, 2)) - integrated[:, 0]),
                            integrated[:, 0], out=np.zeros(n), where=integrated[:, 0] > 0)
        info["maximum_relative_heating_closure_error"] = float(closure.max())
        info["active_fuel_power_W"] = sum(r["deposited_power_W"] for r in rows)
        info["precision"] = precision_summary(
            integrated, integrated_sd, grouped, grouped_sd, bins, bins_sd,
            sp.entropy, manifest["inactive"], manifest["particles"], manifest["batches"]
        )
        info["runtime_s"] = {k: float(v) for k, v in sp.runtime.items()}
        info["entropy_bits_by_batch"] = sp.entropy.tolist()
        info["k_generation"] = sp.k_generation.tolist()
    return rows, info, np.asarray(local_q), np.asarray(local_q_sd)


def extract(args):
    rows, info, _, _ = read_results(args.statepoint, args.manifest)
    write_results(args.output, rows, info)


def relative_error(sd, mean):
    return float(sd / mean) if mean > 0 else None


def summarize_rse(mean, sd, target):
    positive = mean > 0
    rse = sd[positive] / mean[positive]
    percentiles = np.quantile(rse, [0, 0.25, 0.50, 0.75, 0.90, 0.95, 1]) if rse.size else []
    return {"nonzero": int(positive.sum()), "expected": mean.size,
            "rse_quantiles": dict(zip(("min", "p25", "p50", "p75", "p90", "p95", "max"),
                                      map(float, percentiles))),
            "target_rse": target, "above_target": int((rse > target).sum())}


def precision_summary(integrated, integrated_sd, grouped, grouped_sd, bins, bins_sd,
                      entropy, inactive, particles, batches):
    stats = {
        "heating_per_FE": summarize_rse(integrated[:, 0], integrated_sd[:, 0], 0.02),
        "fission_per_FE": summarize_rse(integrated[:, 1], integrated_sd[:, 1], 0.02),
        "thermal_flux_per_FE": summarize_rse(grouped[:, 0], grouped_sd[:, 0], 0.02),
        "fast_flux_per_FE": summarize_rse(grouped[:, 1], grouped_sd[:, 1], 0.02),
        "local_q": summarize_rse(bins, bins_sd, 0.05),
    }
    # Compare the last inactive window with the first and last active windows.
    width = min(10, inactive // 2, (batches - inactive) // 2)
    windows = None
    if width and entropy is not None and len(entropy) == batches and np.all(np.isfinite(entropy)):
        windows = [float(np.mean(a)) for a in (entropy[inactive-width:inactive],
                    entropy[inactive:inactive+width], entropy[-width:])]
    flat = windows is not None and max(windows) - min(windows) <= 0.05
    complete = all(x["nonzero"] == x["expected"] for x in stats.values())
    projection = None
    if complete and flat:
        factor = max(1.0, max((x["rse_quantiles"]["max"] / x["target_rse"])**2
                              for x in stats.values()))
        projection = math.ceil(factor * particles * (batches - inactive))
    return {"metrics": stats, "entropy_window_batches": width,
            "entropy_window_means_bits": windows, "entropy_screen_pass": flat,
            "nonzero_coverage_pass": complete,
            "projected_active_histories_for_rse_targets": projection}


def write_results(output, rows, info):
    output.mkdir(parents=True, exist_ok=True)
    rankings, anomalies, boundary_positions = {}, {}, {}
    relative_errors = {"mean_q_W_m3": "heating_rse", "fission_s": "fission_rse",
                       "thermal_flux_n_m2_s": "thermal_flux_rse", "fast_flux_n_m2_s": "fast_flux_rse"}
    sections = []
    for family, criteria in CRITERIA.items():
        members = [r for r in rows if r["family"] == family]
        rankings[family] = {}
        boundary_positions[family] = {}
        sections.append(f"## {family}\n")
        overlap = {}
        for key in criteria:
            ranked = sorted((r for r in members if r.get(key) is not None and r[key] > 0),
                            key=lambda r: -r[key])
            rankings[family][key] = [r["position"] for r in ranked]
            if len(ranked) != len(members):
                sections.append(f"- {key} ranking pending transport.")
                continue
            leader = ranked[0]
            rse = relative_errors[key]
            close = [r["position"] for r in ranked[1:]
                     if leader[key] - r[key] <= 2 * (leader[key] * leader[rse] + r[key] * r[rse])]
            candidates = [leader["position"], *close]
            boundary_positions[family][key] = {
                "positions": candidates, "status": "tied/uncertain" if close else "distinguishable"
            }
            for position in candidates:
                overlap.setdefault(position, []).append(key)
            if close:
                result = f"Tied/uncertain boundary candidates: {', '.join(candidates)}."
            else:
                result = f"Distinguishable point-estimate leader **{leader['position']}**."
            sections.append(f"### {key}\n\n{result}\n")
            sections.append("| Order by estimate | Position | Serial | Value | Tally RSE |\n"
                            "|---:|---|---|---:|---:|")
            sections.extend(f"| {i} | {r['position']} | {r['serial']} | {r[key]:.6g} | {r[rse]:.2%} |"
                            for i, r in enumerate(ranked, 1))
            sections.append("")
        for position, keys in overlap.items():
            if len(keys) > 1:
                sections.append(f"- **{position}** is a boundary candidate for multiple criteria ({', '.join(keys)}).")
        if overlap and all(len(keys) == 1 for keys in overlap.values()):
            sections.append("- The boundary candidate sets are disjoint.")
        anomalies[family] = {}
        for key in ("axial_peak", "radial_peak", "axial_imbalance"):
            measured = [(r["position"], abs(r[key])) for r in members if r.get(key) is not None]
            if len(measured) < 4:
                sections.append(f"\n{key} assessment pending resolved local tallies.")
                continue
            q1, q3 = np.quantile([v for _, v in measured], [0.25, 0.75])
            limit = q3 + 1.5 * (q3 - q1)
            flagged = {p: v for p, v in measured if v > limit}
            anomalies[family][key] = {"upper_fence": float(limit), "positions": flagged}
            sections.append(f"\n{key} candidates (upper fence {limit:.4g}): "
                            + (", ".join(f"{p} ({v:.4g})" for p, v in flagged.items()) or "none")
                            + ".")
        sections.append("")
    with (output / "position_screening_results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    payload = dict(info, rankings=rankings, boundary_positions=boundary_positions,
                   peaking_candidates=anomalies, positions=rows)
    (output / "position_screening_results.json").write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    if "precision" in info:
        precision = info["precision"]
        summary = ["## Transport diagnostics", "",
                   f"k-effective {info['keff'][0]:.6f} ± {info['keff'][1]:.6f} (1σ).", "",
                   f"Entropy window means [bits] {precision['entropy_window_means_bits']}.",
                   f"Entropy screen passed {precision['entropy_screen_pass']}.",
                   f"Nonzero coverage passed {precision['nonzero_coverage_pass']}.",
                   f"Maximum relative heating closure error "
                   f"{info['maximum_relative_heating_closure_error']:.3g}.",
                   f"Total active-fuel power {info['active_fuel_power_W']:.2f} W.",
                   f"Pins with resolved local q and peaking "
                   f"{sum(r['axial_peak'] is not None for r in rows)} / {len(rows)}.",
                   f"Projected active histories for RSE targets "
                   f"{precision['projected_active_histories_for_rse_targets']}.", "",
                   "| Score | Nonzero / expected | Min | P25 | P50 | P75 | P90 | P95 | Max | Above target |",
                   "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for name, metric in precision["metrics"].items():
            quantiles = metric["rse_quantiles"]
            values = [f"{quantiles[key]:.2%}" if key in quantiles else "—"
                      for key in ("min", "p25", "p50", "p75", "p90", "p95", "max")]
            summary.append(f"| {name} | {metric['nonzero']} / {metric['expected']} | "
                           + " | ".join(values) + f" | {metric['above_target']} |")
        histories = precision["projected_active_histories_for_rse_targets"]
        if histories is not None and info["particles"] == 5000 and info["batches"] == 40:
            active = math.ceil(histories / 10_000)
            summary.extend(["", "### Production starting budget", "",
                            f"At 10,000 particles per batch, use {active} active batches "
                            f"and 50 inactive batches ({active + 50} total). "
                            "Check final precision and retain any unresolved candidate ties. "
                            "This is a recommendation from pilot statistics."])
        sections = summary + [""] + sections
    report = (ROOT / "REPORT_METHOD.md").read_text()
    (output / "POSITION_SCREENING_REPORT.md").write_text(report + f"\n**Data status** {info['status'].replace('_', ' ')}.\n\n" + "\n".join(sections) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("prepare", help="Export inputs without running transport")
    for name in ("notebook", "serial-map", "xs", "output"):
        build.add_argument(f"--{name}", type=Path, required=True)
    build.add_argument("--inventory-only", action="store_true")
    build.add_argument("--particles", type=int, default=10_000)
    build.add_argument("--batches", type=int, default=300)
    build.add_argument("--inactive", type=int, default=50)
    build.add_argument("--seed", type=int, default=2013)
    check = commands.add_parser("audit", help="Verify exported paths, filters and fuel volumes")
    check.add_argument("--manifest", type=Path, required=True)
    read = commands.add_parser("extract", help="Postprocess an existing transport run")
    for name in ("statepoint", "manifest", "output"):
        read.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        if not 0 < args.inactive < args.batches - 1 or args.particles <= 0 or args.seed <= 0:
            parser.error("Supply positive particles and seed, inactive batches, and at least two active batches")
        prepare(args)
    elif args.command == "audit":
        audit(args.manifest)
    else:
        extract(args)


if __name__ == "__main__":
    main()
