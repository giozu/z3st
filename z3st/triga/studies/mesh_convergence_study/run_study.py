"""Stationary Z3ST mesh comparisons for the FE101 and FE103 base cases."""
import argparse
import json
from pathlib import Path
import runpy
import sys

import gmsh
import numpy as np
from mpi4py import MPI
import yaml

from z3st.core.spine import Spine
from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes

import mesh_fe101
import mesh_fe103

ROOT = Path(__file__).resolve().parent
TRIGA = ROOT.parents[1]
CONTROLS = TRIGA / "verification/fuel_element"
BASES = {fe: TRIGA / "regression" / fe for fe in ("fe101", "fe103")}
FE103_STATIC = BASES["fe103"] / "archive/static"
GRIDS = {"fe101": {"coarse": (12, 15), "intermediate": (18, 24), "nominal": (24, 30), "refined": (48, 60)},
         "fe103": {"coarse": (12, 18), "intermediate": (18, 28), "nominal": (24, 36), "refined": (48, 72)}}


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False, default=lambda a: a.tolist()) + "\n")


def read_yaml(path):
    return yaml.safe_load(path.read_text())


def mesh_tags(path):
    """Read physical groups and cell centres from the archived Gmsh mesh."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(path))
        ntags, coords, _ = gmsh.model.mesh.getNodes()
        coords = np.asarray(coords).reshape(-1, 3)[:, :2]
        order = np.argsort(ntags)
        ntags, coords = ntags[order], coords[order]
        groups, centres, materials = {}, [], []
        for dim, tag in gmsh.model.getPhysicalGroups():
            name = gmsh.model.getPhysicalName(dim, tag)
            nodes = []
            for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
                types, _, connectivity = gmsh.model.mesh.getElements(dim, entity)
                assert list(types) == ([1] if dim == 1 else [3])
                xyz = coords[np.searchsorted(ntags, connectivity[0])].reshape(-1, 2 if dim == 1 else 4, 2)
                nodes.append(xyz)
            xyz = np.concatenate(nodes)
            if dim == 2:
                centres.extend(xyz.mean(axis=1))
                materials.extend([tag] * len(xyz))
            else:
                groups[name] = {
                    "tag": int(tag), "facets": len(xyz),
                    "bounds_m": [xyz.min(axis=(0, 1)).tolist(), xyz.max(axis=(0, 1)).tolist()],
                    "length_m": float(np.linalg.norm(xyz[:, 1] - xyz[:, 0], axis=1).sum()),
                }
        return groups, np.array(centres), np.array(materials)
    finally:
        gmsh.finalize()


def bounds(xyz):
    lo, hi = xyz.min(axis=1), xyz.max(axis=1)
    np.testing.assert_allclose(hi[:, 0] > lo[:, 0], True)
    np.testing.assert_allclose(hi[:, 1] > lo[:, 1], True)
    corners = np.stack((lo, np.column_stack((lo[:, 0], hi[:, 1])),
                        np.column_stack((hi[:, 0], lo[:, 1])), hi), axis=1)
    np.testing.assert_array_equal(
        np.isclose(xyz[:, :, None], corners[:, None, :], atol=1e-12, rtol=0).all(axis=-1).sum(axis=1), 1)
    return np.column_stack((lo[:, 0], hi[:, 0], lo[:, 1], hi[:, 1]))


def inspect_mesh(fe, level, p, source_bounds, source_watts, transfer_checks, groups, nominal_groups):
    assert set(groups) == set(nominal_groups)
    for name, group in groups.items():
        expected = nominal_groups[name]
        assert group["tag"] == expected["tag"] and len(p.facet_tags.find(group["tag"])) == group["facets"]
        np.testing.assert_allclose(group["bounds_m"], expected["bounds_m"], rtol=0, atol=1e-10)
        np.testing.assert_allclose(group["length_m"], expected["length_m"], rtol=1e-10, atol=1e-12)

    n = p.mesh.topology.index_map(2).size_local
    assert MPI.COMM_WORLD.size == 1 and p.regime == "axisymmetric"
    assert p.mesh.topology.cell_name() == "quadrilateral" and p.mesh.geometry.cmap.degree == 1
    assert (p.V_t.element.basix_element.degree, p.V_m.element.basix_element.degree,
            p.Q.element.basix_element.degree) == (1, 1, 0)
    all_bounds = bounds(p.mesh.geometry.x[p.mesh.geometry.dofmap[:n], :2])
    cells = {name: p.cell_tags.find(p.label_map[name]) for name in p.materials}
    np.testing.assert_array_equal(np.sort(np.concatenate(list(cells.values()))), np.arange(n))
    rf = all_bounds[cells["fuel"]]
    nr, nz = GRIDS[fe][level]
    assert len(rf) == nr * nz
    assert len(np.unique(rf[:, :2].round(10), axis=0)) == nr
    assert len(np.unique(rf[:, 2:].round(10), axis=0)) == nz
    metal = "aluminum" if fe == "fe101" else "ss304"
    clad = all_bounds[cells[metal]]
    active = clad[(clad[:, 2] >= -1e-10) & (clad[:, 3] <= p.geometry["Lz"] + 1e-10)]
    assert len(active) == 6 * nz
    volumes = cylindrical_volumes(rf)
    q = p.q_third.x.array[[p.Q.dofmap.cell_dofs(int(c))[0] for c in cells["fuel"]]]
    actual = float(q @ volumes)
    if fe == "fe101":
        coupling, target = transfer_checks(p)
        coverage = coupling["power_source_coverage_error"]
    else:
        target = float(source_watts.sum())
        rlo = np.maximum(rf[:, None, 0], source_bounds[None, :, 0])
        rhi = np.minimum(rf[:, None, 1], source_bounds[None, :, 1])
        zlo = np.maximum(rf[:, None, 2], source_bounds[None, :, 2])
        zhi = np.minimum(rf[:, None, 3], source_bounds[None, :, 3])
        overlap = np.pi * np.maximum(rhi**2 - rlo**2, 0) * np.maximum(zhi - zlo, 0)
        bin_volumes = cylindrical_volumes(source_bounds)
        coverage = float(np.max(np.abs(overlap.sum(axis=0) / bin_volumes - 1)))
        np.testing.assert_allclose(overlap.sum(axis=1), volumes, rtol=1e-10)
        np.testing.assert_allclose(q, (overlap / bin_volumes) @ source_watts / volumes, rtol=1e-11)
        assert not p.on.get("contact") and "eigenstrain" not in p.materials["fuel"]
        coupling = None
    assert coverage < 1e-10
    passive = np.setdiff1d(np.arange(n), cells["fuel"])
    np.testing.assert_array_equal(p.q_third.x.array[[p.Q.dofmap.cell_dofs(int(c))[0] for c in passive]], 0)
    np.testing.assert_allclose(actual, target, rtol=1e-11)
    return {
        "cell": "rectangular quadrilateral", "geometry_degree": 1, "T_degree": 1, "u_degree": 1,
        "source_degree": 0, "cells_total": n, "cells_by_material": {k: len(v) for k, v in cells.items()},
        "cells_active_clad": len(active), "fuel_subdivisions": [nr, nz],
        "fuel_dr_mm": np.unique((1000 * (rf[:, 1] - rf[:, 0])).round(8)).tolist(),
        "fuel_dz_mm": np.unique((1000 * (rf[:, 3] - rf[:, 2])).round(8)).tolist(),
        "facet_tags": groups, "source_power_W": target, "mapped_power_W": actual,
        "power_difference_W": actual - target, "source_coverage_error": coverage, "native_FIMA": coupling,
    }


def stress_regions(xyz, material, vm, labels, length, band):
    """Use the same physical axial bands for every mesh, located by cell centre."""
    z = xyz[:, :, 1].mean(axis=1)
    regions = {"interior": (z >= band) & (z <= length-band),
               "lower": z < band, "upper": z > length-band}
    output = {}
    for name, tag in labels.items():
        if tag not in material or name in output:
            continue
        selected = material == tag
        output[name] = {key: float(vm[selected & mask].max()) if (selected & mask).any() else None
                        for key, mask in regions.items()}
    return output


def gap_metrics(points, ur, geom):
    length = geom["Lz"]
    radii = [geom["outer_radius_1"], geom["inner_radius_2"]]
    traces = []
    for r in radii:
        i = np.flatnonzero(np.isclose(points[:, 0], r, atol=1e-10, rtol=0)
                           & (points[:, 1] >= -1e-10) & (points[:, 1] <= length + 1e-10))
        order = i[np.argsort(points[i, 1])]
        traces.append((points[order, 1], ur[order]))
    z, fuel = traces[0]
    np.testing.assert_allclose(z, traces[1][0], atol=1e-10, rtol=0)
    gap = radii[1] - radii[0] + traces[1][1] - fuel
    return {"minimum_m": float(gap.min()), "minimum_z_m": float(z[gap.argmin()]),
            "mean_m": float(np.trapezoid(gap, z) / length)}


def load_static_runner():
    sys.path.insert(0, str(FE103_STATIC))
    try:
        return runpy.run_path(str(FE103_STATIC / "run_verification.py"))
    finally:
        sys.path.pop(0)


def solve_base(fe, problem_type, baseline, geometry, mesh, folder, diagnose):
    inputs = read_yaml(baseline / "input.yaml")
    time_s, = inputs["time"]
    lhr, = inputs["lhr"]
    inputs["boundary_conditions_path"] = str(baseline / inputs["boundary_conditions_path"])
    for entry in inputs["coupling"].values():
        entry["history_path"] = str((baseline / entry["history_path"]).resolve(strict=True))
    materials = {label: read_yaml(baseline / card) for label, card in inputs["materials"].items()}
    p = problem_type(inputs, str(mesh), geometry)
    p.n_steps = 1
    p.current_step = 0
    p.load_materials(**materials)
    p.parameters(lhr=lhr)
    p.initialize_fields()
    p.set_boundary_conditions()
    p.set_coupling_time(time_s)
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"No stationary convergence in {folder.name}")
    p.get_results()

    radius, axial = p.V_t.tabulate_dof_coordinates()[:, :2].T
    peak = int(p.T.x.array.argmax())
    power = p.material_mean(p.q_third, "fuel", integral=True)
    if fe == "fe101":
        result = diagnose(p, geometry, False, power / geometry["Lz"])
        coords = p.V_m.tabulate_dof_coordinates()[:, :2]
        result["gap"] = gap_metrics(coords, p.u.x.array.reshape(-1, 2)[:, 0], geometry)
        result["delta_length_m"] = {name: data["delta_length_m"] for name, data in result["sections"].items()}
    else:
        result = diagnose(p, geometry, power)
        z, gap_profile = result["profiles"]["gap"]
        result["gap"]["maximum_z_m"] = float(z[gap_profile.argmax()])
        result.update(
            power_integrated_W=power,
            nominal_gap_m=geometry["inner_radius_2"] - geometry["outer_radius_1"],
            source_coverage_error=p._power_coupling.transfer.validate_complete_coverage(p.mesh.comm),
            converged=True,
        )
    result.update(
        Tmax_rz_m=[float(radius[peak]), float(axial[peak])],
        Tmin_K=float(p.T.x.array.min()),
        h_gap_W_m2K=float(p._h_gap_const.value),
    )
    inputs["mesh_path"] = str(mesh.resolve())
    (folder / "effective_input.yaml").write_text(yaml.safe_dump(inputs, sort_keys=False))
    return result, p


def solve_case(fe, level, output):
    folder = output / f"{fe}_{level}"
    folder.mkdir(parents=True, exist_ok=False)
    static = load_static_runner()
    baseline = BASES[fe]
    geom = read_yaml(baseline / "geometry.yaml")
    material_labels = {k: v for k, v in geom["labels"].items() if v < 10}
    mesh = folder / "mesh.msh"
    nr, nz = GRIDS[fe][level]
    if fe == "fe101":
        gen = mesh_fe101.generate(mesh, geom, False, 1, nr, nz)
        source_bounds = source_watts = None
    else:
        gen = mesh_fe103.generate(mesh, geom, 1, nr, nz)
        source_path = read_yaml(baseline / "input.yaml")["coupling"]["native_power"]["history_path"]
        snapshot = read_json(baseline / source_path)["source"]
        source_bounds = np.asarray(snapshot["bounds_m"])
        source_watts = np.asarray(snapshot["deposited_power_W"])
    groups, _, _ = mesh_tags(mesh)
    nominal_groups, _, _ = mesh_tags(baseline / "mesh.msh")
    native = runpy.run_path(str(CONTROLS / "fe101_full_2D_native/run_verification.py"))
    class StudySpine(Spine):
        def solve(self, *args, **kwargs):
            preflight = inspect_mesh(fe, level, self, source_bounds, source_watts,
                                     native["transfer_checks"], groups, nominal_groups)
            assert preflight["cells_total"] == gen["cell_count"]
            preflight["min_jacobian_m2"] = gen["min_jacobian_m2"]
            write_json(folder / "preflight.json", preflight)
            print("Preflight passed", fe, level, preflight["cells_total"], preflight["mapped_power_W"], flush=True)
            return super().solve(*args, **kwargs)

    diagnostics = runpy.run_path(str(baseline / "diagnostics.py"))["diagnose"]
    result, problem = solve_base(fe, StudySpine, baseline, geom, mesh, folder, diagnostics)
    field = static["map_fields"](problem)
    pressure = getattr(problem, "_last_pressure", None)
    result["contact_pressure_Pa"] = pressure
    result["gap_state"] = "contact" if pressure else "open"
    result["stress_fixed_bands_Pa"] = stress_regions(
        field["points_m"][field["quads"]], field["material"], field["von_mises_Pa"],
        material_labels, geom["Lz"], 1.5 * geom["Lz"] / GRIDS[fe]["nominal"][1])
    result["stress_band_width_m"] = 1.5 * geom["Lz"] / GRIDS[fe]["nominal"][1]
    result["cell_count"] = gen["cell_count"]
    write_json(folder / "metrics.json", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=(*GRIDS, "archive"))
    parser.add_argument("level", choices=("coarse", "intermediate"), nargs="?")
    parser.add_argument("--output", type=Path, default=ROOT / "runs/current")
    args = parser.parse_args()
    if args.case == "archive":
        results = args.output / "results"
        results.mkdir(parents=True, exist_ok=False)
        for fe in GRIDS:
            for level in ("nominal", "refined"):
                name = f"{fe}_{level}.json"
                metrics = read_json(ROOT / "results" / name)
                write_json(results / name, metrics)
    else:
        if args.level is None:
            parser.error("Choose coarse or intermediate.")
        solve_case(args.case, args.level, args.output)


if __name__ == "__main__":
    main()
