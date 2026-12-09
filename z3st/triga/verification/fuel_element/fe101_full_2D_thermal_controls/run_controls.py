"""Stationary thermal controls at the archived FE101 3500 h source state."""

import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import runpy

import dolfinx
from mpi4py import MPI
import numpy as np
import ufl
import yaml

from z3st.core.spine import Spine
from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes
from z3st.utils.writer import OutputWriter


CASE = Path(__file__).resolve().parent
PROTO = CASE.parents[2] / "regression/fe101"
NATIVE = CASE.parent / "fe101_full_2D_native"
ARCHIVE = CASE.parents[1] / "coupling/fe101_native_power/runs/full_native"
TIME_S = 3500 * 3600


def load(path):
    return yaml.safe_load(path.read_text())


def compare_power(old_bounds, old_q, new_bounds, new_q):
    """Integrate differences exactly on intersections of the two DG0 meshes."""
    ri = np.maximum(old_bounds[:, None, 0], new_bounds[None, :, 0])
    ro = np.minimum(old_bounds[:, None, 1], new_bounds[None, :, 1])
    zl = np.maximum(old_bounds[:, None, 2], new_bounds[None, :, 2])
    zh = np.minimum(old_bounds[:, None, 3], new_bounds[None, :, 3])
    overlap = np.pi * np.maximum(ro**2 - ri**2, 0) * np.maximum(zh - zl, 0)
    np.testing.assert_allclose(overlap.sum(axis=1), cylindrical_volumes(old_bounds), rtol=1e-10)
    np.testing.assert_allclose(overlap.sum(axis=0), cylindrical_volumes(new_bounds), rtol=1e-10)
    diff = new_q[None, :] - old_q[:, None]
    old_power = float(old_q @ cylindrical_volumes(old_bounds))
    new_power = float(new_q @ cylindrical_volumes(new_bounds))
    np.testing.assert_allclose(new_power, old_power, rtol=1e-11)
    nonzero = overlap > 1e-10 * np.minimum(cylindrical_volumes(old_bounds)[:, None],
                                         cylindrical_volumes(new_bounds)[None, :])
    return {
        "archived_integral_W": old_power, "full_integral_W": new_power,
        "signed_difference_W": float((diff * overlap).sum()),
        "absolute_difference_integral_W": float((abs(diff) * overlap).sum()),
        "relative_L1": float((abs(diff) * overlap).sum() / old_power),
        "max_abs_difference_W_m3": float(np.max(np.abs(diff[nonzero]))),
        "old_q_range_W_m3": [float(old_q.min()), float(old_q.max())],
        "full_q_range_W_m3": [float(new_q.min()), float(new_q.max())],
    }


def diagnostics(problem, geometry, surfaces, gap_type):
    p = problem
    axis, fuel_face, clad_face, outer_face = surfaces
    coords = p.V_t.tabulate_dof_coordinates()
    displacement_coords = p.V_m.tabulate_dof_coordinates()
    np.testing.assert_allclose(coords, displacement_coords, atol=1e-12, rtol=0)
    u = p.u.x.array.reshape(-1, 2)
    temp = p.T.x.array
    peak = int(temp.argmax())
    length = geometry["Lz"]

    def trace(label, active=True):
        dofs = p.mgr.locate_facets_dofs(p.label_map[label], p.V_t)
        if active:
            dofs = dofs[(coords[dofs, 1] >= -1e-10) & (coords[dofs, 1] <= length + 1e-10)]
        return dofs[np.argsort(coords[dofs, 1])]

    axis_ids, fuel_ids, clad_ids = [trace(name) for name in (axis, fuel_face, clad_face)]
    z = coords[fuel_ids, 1]
    np.testing.assert_allclose(z, coords[clad_ids, 1], atol=1e-10, rtol=0)
    rf, ri = (geometry[key] for key in ("outer_radius_1", "inner_radius_2"))
    gap = ri - rf + u[clad_ids, 0] - u[fuel_ids, 0]
    assert gap.min() > 0 and getattr(p, "_last_pressure", 0.0) == 0
    h = float(p._h_gap_const.value)
    power = p.material_mean(p.q_third, "fuel", integral=True)
    target = float(p._power_coupling.history.power_at(p._power_coupling.time_s).sum())
    np.testing.assert_allclose(power, target, rtol=1e-11)
    passive_power = {name: p.material_mean(p.q_third, name, integral=True)
                     for name in p.materials if name != "fuel"}
    np.testing.assert_array_equal(list(passive_power.values()), 0)
    # Discrete heat reaction on the 300 K sink. The test trace is zero at the gap.
    sink = dolfinx.fem.Function(p.V_t)
    exposed = [outer_face]
    if "pin_top" in p.label_map and len(trace("pin_top", False)):
        exposed.append("pin_top")
    for name in exposed:
        sink.x.array[trace(name, False)] = 1
    np.testing.assert_array_equal(sink.x.array[np.r_[fuel_ids, clad_ids]], 0)
    reaction = sum(p.weight * (p.q_third * sink - card["k"] * ufl.dot(ufl.grad(p.T), ufl.grad(sink)))
                   * p.dx_tags[p.label_map[name]] for name, card in p.materials.items())
    sink_watts = float(dolfinx.fem.assemble_scalar(dolfinx.fem.form(reaction)))
    np.testing.assert_allclose(sink_watts, power, rtol=1e-6)
    gap_watts = 2 * np.pi * rf * h * np.trapezoid(temp[fuel_ids] - temp[clad_ids], z)
    zp = float(coords[peak, 1])
    peak_section = [float(np.interp(zp, z, temp[ids])) for ids in (fuel_ids, clad_ids)]
    return {
        "Tmax_K": float(temp[peak]), "Tmax_rz_m": coords[peak, :2].tolist(),
        "fuel_surface_at_Tmax_z_K": peak_section[0], "clad_inner_at_Tmax_z_K": peak_section[1],
        "drop_fuel_K": float(temp[peak]) - peak_section[0],
        "drop_gap_K": peak_section[0] - peak_section[1], "drop_clad_K": peak_section[1] - 300,
        "max_clad_inner_K": float(temp[clad_ids].max()),
        "gap_h_W_m2K": h, "gap_temp_K": float(0.5 * (temp[fuel_ids].mean() + temp[clad_ids].mean())),
        "gap_min_m": float(gap.min()), "gap_mean_m": float(np.trapezoid(gap, z) / length),
        "gap_denominator_m": float(p._last_gap) if gap_type == "live" else ri - rf if gap_type == "cold" else None,
        "gap_denominator": gap_type,
        "power_W": power, "passive_power_W": passive_power,
        "sink_W": sink_watts, "gap_W": float(gap_watts),
        "active_end_flow_by_balance_W": float(power - gap_watts),
        "axis_z_m": coords[axis_ids, 1].tolist(), "axis_T_K": temp[axis_ids].tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for control meshes and results")
    parser.add_argument("--full-source", type=Path, help="optional source_cells.npz from the previous full C run")
    args = parser.parse_args()
    if MPI.COMM_WORLD.size != 1:
        parser.error("this verification requires one MPI rank")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    generate = runpy.run_path(str(PROTO / "mesh.py"))["generate"]
    base = load(PROTO / "archive/uniform/input.yaml")
    old = load(ARCHIVE / "input.yaml")
    geo = load(PROTO / "geometry.yaml")
    old_geo = load(ARCHIVE / "geometry.yaml")
    full_mesh, segment_mesh = out / "full.msh", out / "matched_segment.msh"
    generate(full_mesh, geo, False, 1)
    generate(segment_mesh, geo, True, 1)
    full_bc = load(PROTO / base["boundary_conditions_path"])
    segment_bc = deepcopy(full_bc)
    segment_bc["thermal"]["aluminum"] = segment_bc["thermal"]["aluminum"][:2]
    segment_bc["mechanical"]["aluminum"][1]["region"] = "clad_support"
    segment_bc["mechanical"]["fuel"] = [{"type": "Clamp_y", "region": "fuel_bottom"}]
    segment_bc_path = out / "matched_segment_boundaries.yaml"
    segment_bc_path.write_text(yaml.safe_dump(segment_bc))
    for entry in old["coupling"].values():
        entry["history_path"] = str((ARCHIVE / entry["history_path"]).resolve(strict=True))
    old_fuel = load(ARCHIVE / "fuel.yaml")
    source = Path(old["coupling"]["native_power"]["history_path"])
    results = {}
    power_fields = {}
    fima_fields = {}

    def solve(name, domain, variable_k, gap, fixed_h=None):
        archive = domain == "archived_segment"
        full = domain == "full"
        config = deepcopy(base)
        config.update(coupling=deepcopy(old["coupling"]), time=[TIME_S])
        if archive:
            geometry, mesh = old_geo, ARCHIVE / "mesh.msh"
            materials = {label: load(ARCHIVE / card) for label, card in old["materials"].items()}
            config["boundary_conditions_path"] = str(ARCHIVE / old["boundary_conditions_path"])
            surfaces = ("axis_1", "lateral_1", "inner_2", "outer_2")
        else:
            geometry, mesh = geo, full_mesh if full else segment_mesh
            materials = {label: load(PROTO / card) for label, card in base["materials"].items()
                         if full or label in ("fuel", "aluminum")}
            materials["fuel"]["k"] = base["fuel_conductivity"]
            config["boundary_conditions_path"] = str(PROTO / base["boundary_conditions_path"] if full
                                                     else segment_bc_path)
            surfaces = ("axis", "fuel_gap", "clad_gap", "wet")
        fuel = materials["fuel"]
        fuel.update(eigenstrain="z3st." + old_fuel["eigenstrain"], fima_source=old_fuel["fima_source"])
        if variable_k:
            fuel["k"] = "z3st." + old_fuel["k"]
        if archive:
            # cp(T) is unused in the steady weak form. The linear branch
            # still multiplies rho*cp before skipping the transient term.
            fuel["cp"] = load(PROTO / "fuel.yaml")["cp"]
        model = config["models"]
        if gap == "fixed":
            if fixed_h is not None:
                model["gap_conductance"]["value"] = fixed_h
        else:
            model["gap_conductance"] = deepcopy(old["models"]["gap_conductance"])
            model["gap_conductance"].update(surface_a=surfaces[1], surface_b=surfaces[2])
            if gap == "live":
                model["contact"] = deepcopy(old["models"]["contact"])
                model["contact"].update(surface_a=surfaces[1], surface_b=surfaces[2])
        p = Spine(config, str(mesh), geometry)
        p.load_materials(**materials)
        p.n_steps = 1
        p.current_step = 0
        p.parameters(lhr=base["lhr_W_m"])
        p.initialize_fields()
        p.set_boundary_conditions()
        p.set_coupling_time(TIME_S)
        if not p.solve(max_iters=config["solver_settings"]["max_iters"], dt=0):
            raise RuntimeError(f"Unconverged control {name}")
        power, fima = p._power_coupling, p._fima_coupling
        bounds, q = power.transfer.destination_bounds_m.copy(), p.qdot_native.x.array[power.dofs].copy()
        fima_values = p.fima_native.x.array[fima.dofs].copy()
        if domain in power_fields:
            np.testing.assert_array_equal(bounds, power_fields[domain][0])
            np.testing.assert_array_equal(q, power_fields[domain][1])
            np.testing.assert_array_equal(fima_values, fima_fields[domain])
        power_fields[domain] = (bounds, q)
        fima_fields[domain] = fima_values
        results[name] = diagnostics(p, geometry, surfaces, gap)
        if name == "full_matched":
            p.get_results()
            with OutputWriter(p, output_format="xdmf", output_dir=str(out), n_steps=1) as writer:
                writer.write(t=TIME_S)
        return results[name]

    solve("archived_mesh_replay", "archived_segment", True, "live")
    segment = solve("matched_segment", "segment", True, "live")
    solve("full_held_segment_h", "full", True, "fixed", segment["gap_h_W_m2K"])
    solve("full_matched", "full", True, "live")
    solve("full_variable_k_gas_cold", "full", True, "cold")
    solve("full_variable_k_fixed_h", "full", True, "fixed")
    solve("full_frozen_k_gas_live", "full", False, "live")
    solve("full_frozen_k_fixed_h", "full", False, "fixed")
    old_bounds, old_q = power_fields["archived_segment"]
    new_bounds, new_q = power_fields["full"]
    np.testing.assert_array_equal(new_bounds, power_fields["segment"][0])
    np.testing.assert_array_equal(new_q, power_fields["segment"][1])
    np.testing.assert_array_equal(fima_fields["full"], fima_fields["segment"])
    with np.load(ARCHIVE / "output/thermal_fields.npz") as saved:
        # The archived plot arrays retain the original adapter's cell order.
        np.testing.assert_allclose(old_bounds, saved["bounds_m"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(old_q, saved["qdot_values"], rtol=1e-11)
    with np.load(ARCHIVE / "output/final_fields.npz") as saved:
        np.testing.assert_allclose(fima_fields["archived_segment"], saved["native_values"], rtol=1e-11)
    previous = json.loads((NATIVE / "postprocessing/comparison.json").read_text())
    archive_t = previous["archived_active_reference"]["Tmax_K"]
    full_t = previous["cases"]["C"]["Tmax_K"]
    np.testing.assert_allclose(results["archived_mesh_replay"]["Tmax_K"], archive_t, atol=0.02, rtol=0)
    np.testing.assert_allclose(results["full_frozen_k_fixed_h"]["Tmax_K"], full_t, atol=1e-7, rtol=0)
    path = [
        ("saved_active", archive_t),
        *[(name, results[name]["Tmax_K"]) for name in (
            "archived_mesh_replay", "matched_segment", "full_held_segment_h", "full_matched",
            "full_variable_k_gas_cold", "full_variable_k_fixed_h", "full_frozen_k_fixed_h",
        )],
    ]
    summary = {
        "archive_time_h": 3500, "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "source_comparison": compare_power(old_bounds, old_q, new_bounds, new_q),
        "controls": results, "saved_active_Tmax_K": archive_t, "saved_full_Tmax_K": full_t,
        "difference_chain_K": {f"{a[0]} -> {b[0]}": b[1] - a[1] for a, b in zip(path, path[1:])},
    }
    if args.full_source is not None:
        with np.load(args.full_source) as saved:
            np.testing.assert_allclose(new_bounds, saved["bounds_m"], atol=1e-12, rtol=0)
            np.testing.assert_allclose(new_q, saved["q_W_m3"], rtol=1e-11)
        summary["previous_full_source_replay_passed"] = True
    (out / "thermal_comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
