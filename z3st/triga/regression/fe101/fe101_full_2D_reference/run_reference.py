"""Reproduce the canonical full-FE101 and its matched active-only control."""

import argparse
from copy import deepcopy
import json
from pathlib import Path
import runpy
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpi4py import MPI
import numpy as np
import yaml

from z3st.core.spine import Spine
from z3st.utils.writer import OutputWriter


CASE = Path(__file__).resolve().parent
PROTO = CASE.parent / "fe101_full_2D"
VERIFICATION = CASE.parents[2] / "verification"
NATIVE = VERIFICATION / "fuel_element/fe101_full_2D_native"
CONTROLS = VERIFICATION / "fuel_element/fe101_full_2D_thermal_controls"
ARCHIVE = VERIFICATION / "coupling/fe101_native_power/runs/full_native"
TIME_S = 12600000


def load(path):
    return yaml.safe_load(path.read_text())


def axial_displacement(problem, geometry, section_mean, segment):
    points = problem.V_m.tabulate_dof_coordinates()
    u = problem.u.x.array.reshape(-1, 2)
    radii = [("cladding_active", geometry["inner_radius_2"], geometry["outer_radius_2"])]
    if segment:
        radii.append(("fuel", 0.0, geometry["outer_radius_1"]))
    result = {}
    for name, lo, hi in radii:
        means = []
        for plane in (0, geometry["Lz"]):
            r, z = points[:, :2].T
            ids = np.flatnonzero((r >= lo - 1e-10) & (r <= hi + 1e-10)
                                 & np.isclose(z, plane, atol=1e-10, rtol=0))
            ids = ids[np.argsort(r[ids])]
            np.testing.assert_allclose(r[ids[[0, -1]]], [lo, hi], atol=1e-10, rtol=0)
            means.append(section_mean(points, u[:, 1], np.column_stack((ids[:-1], ids[1:]))))
        result[name] = {"delta_length_m": means[1] - means[0]}
    return result, float(np.abs(u[:, 0]).max())


def solve(out, geometry, segment, refinement, tools):
    generate, full_diagnostics, thermal_diagnostics, native, section_mean = tools
    inputs = load(PROTO / "input.yaml")
    archive = load(ARCHIVE / "input.yaml")
    materials = {label: load(PROTO / card) for label, card in inputs["materials"].items()
                 if not segment or label in ("fuel", "aluminum")}
    verified = load(ARCHIVE / "fuel.yaml")
    materials["fuel"].update(k="z3st." + verified["k"], eigenstrain="z3st." + verified["eigenstrain"],
                             fima_source=verified["fima_source"])
    models = inputs["models"]
    for key in ("gap_conductance", "contact"):
        models[key] = deepcopy(archive["models"][key])
        models[key].update(surface_a="fuel_gap", surface_b="clad_gap")
    inputs["coupling"] = archive["coupling"]
    for entry in inputs["coupling"].values():
        entry["history_path"] = str((ARCHIVE / entry["history_path"]).resolve(strict=True))
    inputs["time"] = [TIME_S]
    boundaries = load(PROTO / inputs["boundary_conditions_path"])
    if segment:
        boundaries["thermal"]["aluminum"].pop()
        boundaries["mechanical"]["aluminum"][1]["region"] = "clad_support"
        boundaries["mechanical"]["fuel"] = [{"type": "Clamp_y", "region": "fuel_bottom"}]
    path_bc = out / "boundary_conditions.yaml"
    path_bc.write_text(yaml.safe_dump(boundaries, sort_keys=False))
    inputs["boundary_conditions_path"] = str(path_bc)
    mesh = out / "mesh.msh"
    mesh_stats = generate(mesh, geometry, segment, refinement)
    p = Spine(inputs, str(mesh), geometry)
    p.load_materials(**materials)
    p.n_steps = 1
    p.current_step = 0
    p.parameters(lhr=inputs["lhr_W_m"])
    p.initialize_fields()
    p.set_boundary_conditions()
    p.set_coupling_time(TIME_S)
    checks, power = native["transfer_checks"](p)
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"No stationary convergence in {out.name}")
    p.get_results()
    thermal = thermal_diagnostics(p, geometry, ("axis", "fuel_gap", "clad_gap", "wet"), "live")
    sections, max_ur = axial_displacement(p, geometry, section_mean, segment)
    if segment:
        diagnostics = {"sections": sections, "Tmax_K": thermal["Tmax_K"], "max_abs_ur_m": max_ur}
    else:
        diagnostics = full_diagnostics(p, geometry, False, power / geometry["Lz"])
        diagnostics["sections"].update(sections)
    diagnostics.update(thermal=thermal, coupling=checks, **mesh_stats)
    if not segment:
        bounds, q = native["source_cells"](p)
        np.savez(out / "source_cells.npz", bounds_m=bounds, q_W_m3=q)
        with OutputWriter(p, output_format="xdmf", output_dir=str(out), n_steps=1) as writer:
            writer.write(t=TIME_S)
    expanded = deepcopy(inputs)
    expanded["boundary_conditions_path"] = path_bc.name
    (out / "effective_input.yaml").write_text(yaml.safe_dump(expanded, sort_keys=False))
    (out / "solver_metrics.json").write_text(json.dumps(diagnostics, indent=2, allow_nan=False) + "\n")
    return diagnostics, tuple(field.copy() for field in (
        p._power_coupling.transfer.destination_bounds_m,
        p.qdot_native.x.array[p._power_coupling.dofs],
        p.fima_native.x.array[p._fima_coupling.dofs],
    ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--check-archived", action="store_true", help="Compare against the published thermal controls.")
    args = parser.parse_args()
    if MPI.COMM_WORLD.size != 1:
        parser.error("this case runs with one MPI rank")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    geometry = load(PROTO / "geometry.yaml")
    post_tools = runpy.run_path(str(PROTO / "postprocessing/postprocess.py"))
    tools = (
        runpy.run_path(str(PROTO / "mesh.py"))["generate"],
        runpy.run_path(str(PROTO / "diagnostics.py"))["diagnose"],
        runpy.run_path(str(CONTROLS / "run_controls.py"))["diagnostics"],
        runpy.run_path(str(NATIVE / "run_verification.py")),
        post_tools["section_mean"],
    )
    sys.path.insert(0, str(NATIVE))
    try:
        old_post = runpy.run_path(str(NATIVE / "postprocess.py"))
    finally:
        sys.path.pop(0)
    metrics, profiles, active_coefficients = {}, {}, {}
    for key, segment, refinement in (("full", False, 1), ("matched_active", True, 1),
                                     ("refined_full", False, 2)):
        folder = out / key
        folder.mkdir()
        result, active_coefficients[key] = solve(folder, geometry, segment, refinement, tools)
        metrics[key] = result
        if not segment:
            result2, profile = old_post["case_profiles"](folder, geometry, post_tools)
            result.update(postprocessing=result2)
            profiles[key] = profile
    for full, segment in zip(active_coefficients["full"], active_coefficients["matched_active"]):
        np.testing.assert_array_equal(full, segment)
    historic = old_post["saved_active_reference"](geometry, post_tools)
    historic_summary = json.loads((NATIVE / "postprocessing/comparison.json").read_text())
    np.testing.assert_allclose(historic["power_W"], metrics["full"]["thermal"]["power_W"], rtol=1e-11)
    baseline = json.loads((CONTROLS / "thermal_comparison.json").read_text())
    if args.check_archived:
        for case, before in (("full", "full_matched"), ("matched_active", "matched_segment")):
            np.testing.assert_allclose(metrics[case]["Tmax_K"], baseline["controls"][before]["Tmax_K"],
                                       rtol=0, atol=1e-7)

    full, segment = metrics["full"], metrics["matched_active"]
    terminal = {
        "Tmax_K": full["Tmax_K"] - segment["Tmax_K"],
        "gap_min_m": full["thermal"]["gap_min_m"] - segment["thermal"]["gap_min_m"],
        "gap_mean_m": full["thermal"]["gap_mean_m"] - segment["thermal"]["gap_mean_m"],
        "fuel_delta_length_m": full["sections"]["fuel"]["delta_length_m"] -
                               segment["sections"]["fuel"]["delta_length_m"],
        "cladding_active_delta_length_m": full["sections"]["cladding_active"]["delta_length_m"] -
                                          segment["sections"]["cladding_active"]["delta_length_m"],
        "max_abs_ur_m": full["max_abs_ur_m"] - segment["max_abs_ur_m"],
        "gap_h_W_m2K": full["thermal"]["gap_h_W_m2K"] - segment["thermal"]["gap_h_W_m2K"],
    }
    summary = {
        "archive_time_h": 3500, "archive_source_sha256": baseline["source_sha256"],
        "same_active_DG0_power_and_FIMA": True,
        "reference": metrics, "archived_active": historic,
        "net_terminal_effect_full_minus_matched_active": terminal,
        "old_frozen_full_Tmax_K": historic_summary["cases"]["C"]["Tmax_K"],
    }
    (out / "reference_results.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    (out / "reference_profiles.json").write_text(
        json.dumps(profiles, default=lambda a: a.tolist(), indent=2, allow_nan=False) + "\n"
    )
    fig, ax = plt.subplots(figsize=(8.5, 4.5), layout="constrained")
    profile = profiles["full"]
    z = profile["active_z_m"] * 1e3
    for key, label in (("fuel_axis", "Asse fuel · full"), ("fuel_surface", "Superficie fuel · full"),
                       ("clad_inner", "Tubo interno · full"), ("clad_outer", "Tubo esterno · full")):
        ax.plot(z, profile["temperatures_K"][key], label=label)
    ax.plot(np.asarray(historic["fuel_axis_z_m"]) * 1e3, historic["fuel_axis_K"],
            ls="--", color="#3f4852", label="Asse fuel · active-only archiviato")
    ax.set(title="FE101 di riferimento a 3.500 h", xlabel="z dal fondo del fuel attivo (mm)",
           ylabel="Temperatura (K)")
    ax.legend(loc="center", ncol=2, frameon=False, fontsize=8)
    ax.grid(alpha=0.25)
    for fmt in ("png", "pdf"):
        fig.savefig(out / f"axial_temperature.{fmt}", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    main()
