"""Stationary Z3ST response on the fixed Phase 1 meshes, with independent FIMA."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import sys

import dolfinx
import numpy as np
import yaml

STUDY = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("OPENMC_STUDY_WORK", STUDY)).resolve()
PHASE1_CODE = STUDY.parent / "mesh_convergence_study"
PHASE1 = Path(os.environ.get("TRIGA_MESH_STUDY_WORK", PHASE1_CODE)).resolve()
sys.path.insert(0, str(PHASE1_CODE))
from run_study import (BASES, TRIGA, Spine, bounds, cylindrical_volumes, gap_metrics, load_runners,
                       read_json, read_yaml, stress_regions, write_json)
sys.path.pop(0)

MESHES = {"fe101": "fe101_intermediate", "fe103": "fe103_coarse"}


def check_baseline(metrics, baseline):
    for key in ("Tmax_K", "Tmin_K", "Tmax_rz_m", "max_abs_ur_m", "h_gap_W_m2K"):
        np.testing.assert_allclose(metrics[key], baseline[key], atol=1e-8, rtol=0)
    for key in ("minimum_m", "mean_m", "minimum_z_m"):
        np.testing.assert_allclose(metrics["gap"][key], baseline["gap"][key], atol=1e-10, rtol=0)
    for key in ("fuel", "assembly"):
        np.testing.assert_allclose(metrics["delta_length_m"][key], baseline["delta_length_m"][key], atol=1e-11, rtol=0)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def source_arrays(case):
    r, z = (np.array(case[key]) / 100 for key in ("r_edges_cm", "z_edges_cm"))
    z -= z[0]
    bin_bounds = np.array([(lo, hi, a, b) for a, b in zip(z[:-1], z[1:])
                           for lo, hi in zip(r[:-1], r[1:])])
    watts = np.asarray(case["watts"]).ravel()
    return bin_bounds, watts


def solve(fe, case_data, label, provenance):
    _, static = load_runners()
    phase1 = PHASE1 / MESHES[fe]
    mesh = phase1 / "mesh.msh"
    baseline = BASES[fe]
    geom = read_yaml(baseline / "geometry.yaml")
    inputs = read_yaml(phase1 / "effective_input.yaml")
    if fe == "fe101":
        inputs["boundary_conditions_path"] = str(phase1 / inputs["boundary_conditions_path"])
        fuel_archive = TRIGA / "verification/coupling/fe101_native_power/runs/full_native/fuel.yaml"
        verified = read_yaml(fuel_archive)
        materials = {label: read_yaml(baseline / file) for label, file in inputs["materials"].items()}
        materials["fuel"].update(k="z3st." + verified["k"], eigenstrain="z3st." + verified["eigenstrain"],
                                 fima_source=verified["fima_source"])
        inputs["coupling"].pop("native_power")
        history = Path(inputs["coupling"]["native_fima"]["history_path"])
        if not history.is_file():
            start = next(i for i in range(len(history.parts) - 1)
                         if history.parts[i] == "z3st" and history.parts[i + 1] in ("cases", "triga"))
            history = TRIGA.joinpath(*history.parts[start + 2:])
        inputs["coupling"]["native_fima"]["history_path"] = str(history.resolve(strict=True))
    else:
        materials = read_yaml(baseline / "materials.yaml")
        for card in materials.values():
            card.update(T_ref=inputs["reference_temperature_K"], T_initial=inputs["wall_temperature_K"])
        assert "coupling" not in inputs and not any("eigenstrain" in card for card in materials.values())

    folder = ROOT / "results" / f"z3st_{fe}_{label}"
    folder.mkdir(exist_ok=False)
    (folder / "effective_input.yaml").write_text(yaml.safe_dump(inputs, sort_keys=False))
    p = Spine(inputs, str(mesh), geom)
    p.load_materials(**materials)
    p.n_steps = 1
    p.current_step = 0
    bin_bounds, watts = source_arrays(case_data)
    power = float(watts.sum())
    lhr = inputs["lhr_W_m"] if fe == "fe101" else power / geom["Lz"]
    p.parameters(lhr=lhr)
    p.initialize_fields()
    p.set_boundary_conditions()
    fima = None
    if fe == "fe101":
        p.set_coupling_time(inputs["time"][0])
        fima = p.fima_native.x.array.copy()

    cells = p.cell_tags.find(p.label_map["fuel"])
    xyz = p.mesh.geometry.x[p.mesh.geometry.dofmap[cells], :2]
    destination = bounds(xyz)
    values, coverage = static["project_power"](bin_bounds, watts, destination)
    source = dolfinx.fem.Function(p.Q, name="PrescribedHeatSource")
    dofs = [p.Q.dofmap.cell_dofs(int(c))[0] for c in cells]
    source.x.array[dofs] = values
    source.x.scatter_forward()
    p.q_third = source
    mapped = float(values @ cylindrical_volumes(destination))
    np.testing.assert_allclose(mapped, power, atol=1e-11, rtol=1e-11)
    assert coverage < 1e-10
    fima_sha = hashlib.sha256(fima.tobytes()).hexdigest() if fima is not None else None
    preflight = {"mesh_path": str(mesh), "mesh_sha256": sha(mesh), "cell_count": p.mesh.topology.index_map(2).size_local,
                 "power_source_W": power, "power_mapped_W": mapped, "power_delta_W": mapped - power,
                 "max_coverage_error": coverage, "FIMA_DG0_sha256": fima_sha, "source": provenance,
                 "bin_count": len(watts)}
    write_json(folder / "preflight.json", preflight)
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"No steady convergence for {fe} {label}")
    if fima is not None:
        np.testing.assert_array_equal(p.fima_native.x.array, fima)
    np.testing.assert_array_equal(source.x.array[dofs], values)
    p.get_results()
    diagnose = runpy.run_path(str(baseline / "diagnostics.py"))["diagnose"]
    if fe == "fe101":
        metrics = diagnose(p, geom, False, power/geom["Lz"])
        metrics["gap"] = gap_metrics(p.V_m.tabulate_dof_coordinates()[:, :2], p.u.x.array.reshape(-1, 2)[:, 0], geom)
        metrics["delta_length_m"] = {name: item["delta_length_m"] for name, item in metrics["sections"].items()}
        metrics["contact_pressure_Pa"] = float(p.contact_pressure.value)
    else:
        metrics = diagnose(p, geom, power)
        metrics["contact_pressure_Pa"] = None
    peak = int(p.T.x.array.argmax())
    metrics["Tmax_rz_m"] = p.V_t.tabulate_dof_coordinates()[peak, :2].tolist()
    metrics["Tmin_K"] = float(p.T.x.array.min())
    metrics["h_gap_W_m2K"] = float(p._h_gap_const.value)
    fields = static["map_fields"](p)
    band = read_json(phase1 / "metrics.json")["stress_band_width_m"]
    labels = {name: p.label_map[name] for name in p.materials}
    metrics["stress_fixed_bands_Pa"] = stress_regions(
        fields["points_m"][fields["quads"]], fields["material"], fields["von_mises_Pa"], labels, geom["Lz"], band)
    metrics["preflight"] = preflight
    if label == "reference":
        check_baseline(metrics, read_json(phase1 / "metrics.json"))
    else:
        ref = read_json(ROOT / "results" / f"z3st_{fe}_reference/preflight.json")
        assert ref["mesh_sha256"] == preflight["mesh_sha256"]
        assert ref["FIMA_DG0_sha256"] == fima_sha
    write_json(folder / "metrics.json", metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=MESHES)
    parser.add_argument("option", choices=("A", "B"))
    args = parser.parse_args()
    file = ROOT / "results" / f"{args.case}_{args.option}.json"
    data = read_json(file)
    for label, key in (("reference", "reference"), (f"{args.option}_paired", "paired_coarse"),
                       (f"{args.option}_fine", "fine")):
        folder = ROOT / "results" / f"z3st_{args.case}_{label}"
        if label == "reference" and (folder / "metrics.json").is_file():
            continue
        solve(args.case, data[key], label, {"data_path": str(file), "data_sha256": sha(file), "key": key})
