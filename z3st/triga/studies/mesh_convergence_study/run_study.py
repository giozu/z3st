"""Stationary Z3ST mesh comparisons using the frozen meeting inputs and sources."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import sys

import dolfinx
import gmsh
import h5py
import numpy as np
from mpi4py import MPI
from scipy.spatial import cKDTree
import yaml

from z3st.core.spine import Spine
from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes

import mesh_fe101
import mesh_fe103

ROOT = Path(__file__).resolve().parent
TRIGA = ROOT.parents[1]
CONTROLS = TRIGA / "verification/fuel_element"
BASES = {fe: TRIGA / "regression" / fe / f"{fe}_full_2D" for fe in ("fe101", "fe103")}
FE101 = BASES["fe101"].parent / "fe101_full_2D_reference"
FE103 = BASES["fe103"].parent / "fe103_full_2D_static"
ARCHIVES = {
    "fe101": FE101.parent / "run",
    "fe103": FE103.parent / "run",
}
GRIDS = {"fe101": {"coarse": (12, 15), "intermediate": (18, 24), "nominal": (24, 30), "refined": (48, 60)},
         "fe103": {"coarse": (12, 18), "intermediate": (18, 28), "nominal": (24, 36), "refined": (48, 72)}}


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False, default=lambda a: a.tolist()) + "\n")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_yaml(path):
    return yaml.safe_load(path.read_text())


def archive_folder(fe, level):
    if fe == "fe101":
        return ARCHIVES[fe] / {"nominal": "full", "refined": "refined_full"}[level]
    return ARCHIVES[fe] / level


def archive_result(fe, level):
    if fe == "fe101":
        return read_json(ARCHIVES[fe] / "reference_results.json")["reference"][
            {"nominal": "full", "refined": "refined_full"}[level]]
    return read_json(ARCHIVES[fe] / "results.json")["runs"][level]["B"]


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
    np.testing.assert_allclose(target, archive_result(fe, "nominal").get(
        "power_integrated_W", 5265.8144639253405), rtol=1e-11)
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


class SkipWriter:
    """The isolated study keeps scalar diagnostics, without reference field exports."""
    def __init__(self, *args, **kwargs):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def write(self, *args, **kwargs):
        pass


def load_runners():
    sys.path.insert(0, str(FE103))
    try:
        static = runpy.run_path(str(FE103 / "run_verification.py"))
    finally:
        sys.path.pop(0)
    ref = runpy.run_path(str(FE101 / "run_reference.py"))
    return ref, static


def solve_fe103(problem_type, static, geometry, mesh, folder, source_bounds, watts, diagnose):
    """Match static case B setup, with common study diagnostics after solving."""
    inputs = static["load"]("input.yaml")
    materials = static["load"]("materials.yaml")
    inputs["boundary_conditions_path"] = str(BASES["fe103"] / "boundary_conditions.yaml")
    for card in materials.values():
        card.update(T_ref=inputs["reference_temperature_K"], T_initial=inputs["wall_temperature_K"])
    gap = geometry["inner_radius_2"] - geometry["outer_radius_1"]
    h_gap = 15.8e-4 * inputs["gas_temperature_K"]**0.79 / gap
    inputs["models"]["gap_conductance"] = {
        "type": "Fixed", "value": h_gap, "surface_a": "stack_gap", "surface_b": "clad_gap",
    }
    assert "coupling" not in inputs
    assert all("eigenstrain" not in card and "swelling" not in card for card in materials.values())
    (folder / "effective_input.yaml").write_text(yaml.safe_dump(inputs, sort_keys=False))
    power = float(watts.sum())
    p = problem_type(inputs, str(mesh), geometry)
    p.load_materials(**materials)
    p.n_steps = 1
    p.current_step = 0
    p.parameters(lhr=power / geometry["Lz"])
    p.initialize_fields()
    p.set_boundary_conditions()
    cells = p.cell_tags.find(p.label_map["fuel"])
    xyz = p.mesh.geometry.x[p.mesh.geometry.dofmap[cells], :2]
    values, coverage = static["project_power"](source_bounds, watts, bounds(xyz))
    source = dolfinx.fem.Function(p.Q, name="PrescribedHeatSource")
    source.x.array[[p.Q.dofmap.cell_dofs(int(c))[0] for c in cells]] = values
    source.x.scatter_forward()
    p.q_third = source
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"No stationary convergence in {folder.name}")
    p.get_results()
    result = diagnose(p, geometry, power)
    z, gap_profile = result["profiles"]["gap"]
    result["gap"]["maximum_z_m"] = float(z[gap_profile.argmax()])
    result.update(Tmin_K=float(p.T.x.array.min()), h_gap_W_m2K=h_gap, nominal_gap_m=gap,
                  power_integrated_W=result["materials"]["fuel"]["power_W"],
                  source_coverage_error=coverage, converged=True)
    return result, static["map_fields"](p)


def solve_case(fe, level, output):
    folder = output / f"{fe}_{level}"
    folder.mkdir(parents=True, exist_ok=False)
    ref, static = load_runners()
    run = ref["solve"]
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
        source_bounds, source_watts, provenance = static["read_source"]()
        assert provenance == read_json(ARCHIVES[fe] / "results.json")["source"]
    groups, _, _ = mesh_tags(mesh)
    nominal_groups, _, _ = mesh_tags(archive_folder(fe, "nominal") / "mesh.msh")
    native = runpy.run_path(str(CONTROLS / "fe101_full_2D_native/run_verification.py"))
    observed = {}

    class StudySpine(Spine):
        def __init__(self, inputs, mesh_path, geometry):
            if fe == "fe101":
                expected = read_yaml(archive_folder(fe, "nominal") / "effective_input.yaml")
                assert {k: v for k, v in inputs.items() if k != "boundary_conditions_path"} == {
                    k: v for k, v in expected.items() if k != "boundary_conditions_path"}
                assert read_yaml(Path(inputs["boundary_conditions_path"])) == read_yaml(
                    archive_folder(fe, "nominal") / expected["boundary_conditions_path"])
                history = Path(inputs["coupling"]["native_power"]["history_path"])
                assert digest(history) == read_json(ARCHIVES[fe] / "reference_results.json")["archive_source_sha256"]
            super().__init__(inputs, mesh_path, geometry)
            observed["problem"] = self

        def solve(self, *args, **kwargs):
            preflight = inspect_mesh(fe, level, self, source_bounds, source_watts,
                                     native["transfer_checks"], groups, nominal_groups)
            assert preflight["cells_total"] == gen["cell_count"]
            preflight["min_jacobian_m2"] = gen["min_jacobian_m2"]
            write_json(folder / "preflight.json", preflight)
            print("Preflight passed", fe, level, preflight["cells_total"], preflight["mapped_power_W"], flush=True)
            return super().solve(*args, **kwargs)

    diagnostics = runpy.run_path(str(baseline / "diagnostics.py"))["diagnose"]
    if fe == "fe101":
        run.__globals__["Spine"] = StudySpine
        run.__globals__["OutputWriter"] = SkipWriter
        controls = runpy.run_path(str(CONTROLS / "fe101_full_2D_thermal_controls/run_controls.py"))
        post = runpy.run_path(str(baseline / "postprocessing/postprocess.py"))
        def use_prepared_mesh(path, geometry, segment, refinement):
            assert path == mesh and not segment and refinement == 1
            return gen
        result, _ = run(folder, geom, False, 1, (
            use_prepared_mesh, diagnostics, controls["diagnostics"], native, post["section_mean"]))
        gap_z = gap_metrics(observed["problem"].V_m.tabulate_dof_coordinates()[:, :2],
                            observed["problem"].u.x.array.reshape(-1, 2)[:, 0], geom)
        assert abs(gap_z["minimum_m"] - result["minimum_deformed_gap_m"]) < 1e-12
        result["gap"] = gap_z
        result["Tmax_rz_m"] = result["thermal"]["Tmax_rz_m"]
        result["h_gap_W_m2K"] = result["thermal"]["gap_h_W_m2K"]
        result["delta_length_m"] = {name: item["delta_length_m"] for name, item in result["sections"].items()}
        pressure = float(observed["problem"].contact_pressure.value)
        (folder / "source_cells.npz").unlink()
        field = static["map_fields"](observed["problem"])
    else:
        result, field = solve_fe103(StudySpine, static, geom, mesh, folder, source_bounds, source_watts, diagnostics)
        pressure = None
    result["contact_pressure_Pa"] = pressure
    result["gap_state"] = "contact" if pressure else "open"
    result["stress_fixed_bands_Pa"] = stress_regions(
        field["points_m"][field["quads"]], field["material"], field["von_mises_Pa"],
        material_labels, geom["Lz"], 1.5 * geom["Lz"] / GRIDS[fe]["nominal"][1])
    result["stress_band_width_m"] = 1.5 * geom["Lz"] / GRIDS[fe]["nominal"][1]
    result["cell_count"] = gen["cell_count"]
    write_json(folder / "metrics.json", result)


def archived_metrics(fe, level):
    folder = archive_folder(fe, level)
    geom = read_yaml(BASES[fe] / "geometry.yaml")
    labels = {k: v for k, v in geom["labels"].items() if v < 10}
    result = archive_result(fe, level)
    _, centres, material = mesh_tags(folder / "mesh.msh")
    band = 1.5 * geom["Lz"] / GRIDS[fe]["nominal"][1]
    if fe == "fe101":
        with h5py.File(folder / "fields.h5", "r") as f:
            points = f["Mesh/mesh/geometry"][:, :2]
            xyz = points[f["Mesh/mesh/topology"][:]]
            t = f["Function/Temperature/12600000"][:, 0]
            u = f["Function/Displacement/12600000"][:, :2]
            stress = f["Function/Stress/12600000"][:].reshape(-1, 3, 3)
            pressure = float(f["Function/ContactPressure/12600000"][:].max())
        error, index = cKDTree(centres).query(xyz.mean(axis=1))
        assert error.max() < 1e-10 and len(np.unique(index)) == len(centres)
        material = material[index]
        dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        vm = np.sqrt(1.5 * (dev**2).sum(axis=(1, 2)))
        result.update(gap=gap_metrics(points, u[:, 0], geom), Tmax_rz_m=result["thermal"]["Tmax_rz_m"],
                      delta_length_m=result["postprocessing"]["delta_length_m"],
                      h_gap_W_m2K=result["thermal"]["gap_h_W_m2K"])
    else:
        with np.load(folder / "B/maps.npz") as f:
            xyz = f["points_m"][f["quads"]]
            material, vm, t = f["material"], f["von_mises_Pa"], f["T_K"]
        pressure = None
    assert len(xyz) == result["cell_count"]
    np.testing.assert_allclose(t.max(), result["Tmax_K"], rtol=0, atol=1e-8)
    np.testing.assert_allclose(result["gap"]["minimum_m"], archive_result(fe, level).get(
        "minimum_deformed_gap_m", result["gap"]["minimum_m"]), atol=1e-12)
    for name, tag in labels.items():
        if name in result["materials"]:
            np.testing.assert_allclose(vm[material == tag].max(),
                                       result["materials"][name]["von_mises_cell_max_Pa"], rtol=1e-9)
    result.update(Tmin_K=float(t.min()), contact_pressure_Pa=pressure, gap_state="contact" if pressure else "open",
                  stress_band_width_m=band,
                  stress_fixed_bands_Pa=stress_regions(xyz, material, vm, labels, geom["Lz"], band))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=(*GRIDS, "archive"))
    parser.add_argument("level", choices=("coarse", "intermediate"), nargs="?")
    parser.add_argument("--output", type=Path, default=ROOT / "runs/current")
    args = parser.parse_args()
    elements = GRIDS if args.case == "archive" else (args.case,)
    for fe in elements:
        summary = "reference_results.json" if fe == "fe101" else "results.json"
        if not (ARCHIVES[fe] / summary).is_file():
            parser.error(f"Generate the {fe} reference first in {ARCHIVES[fe]}; see {TRIGA / 'regression/README.md'}")
    if args.case == "archive":
        results = args.output / "results"
        results.mkdir(parents=True, exist_ok=False)
        for fe in GRIDS:
            for level in ("nominal", "refined"):
                write_json(results / f"{fe}_{level}.json", archived_metrics(fe, level))
    else:
        if args.level is None:
            parser.error("Choose coarse or intermediate.")
        solve_case(args.case, args.level, args.output)


if __name__ == "__main__":
    main()
