"""Compare uniform and native static FE103 power on two meshes."""

import argparse
import json
from pathlib import Path
import runpy

import dolfinx
from mpi4py import MPI
import numpy as np
from scipy.spatial import cKDTree
import yaml

from z3st.core.spine import Spine
from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes
from z3st.utils.writer import OutputWriter

from static_source import project_power, read_source


CASE = Path(__file__).resolve().parent
BASELINE = CASE.parent / "fe103_full_2D"


def load(name):
    return yaml.safe_load((BASELINE / name).read_text())


def map_fields(p):
    """Read nodal fields and evaluate cell von Mises without averaging interfaces."""
    n = p.mesh.topology.index_map(p.tdim).size_local
    points = p.mesh.geometry.x[:, :2]
    quads = p.mesh.geometry.dofmap[:n]
    material = np.empty(n, dtype=int)
    vm = np.empty(n)
    space = dolfinx.fem.functionspace(p.mesh, ("DG", 0, (3, 3)))
    stress = dolfinx.fem.Function(space)
    for name in p.materials:
        tag = p.label_map[name]
        cells = p.cell_tags.find(tag)
        material[cells] = tag
        stress.interpolate(dolfinx.fem.Expression(p.stress[name], space.element.interpolation_points),
                           cells0=cells)
        ids = [space.dofmap.cell_dofs(int(c))[0] for c in cells]
        tensors = stress.x.array.reshape(-1, 3, 3)[ids]
        dev = tensors - np.trace(tensors, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        vm[cells] = np.sqrt(1.5 * (dev**2).sum(axis=(1, 2)))

    def aligned(fn):
        distances, indices = cKDTree(fn.function_space.tabulate_dof_coordinates()[:, :2]).query(points)
        if len(np.unique(indices)) != len(points) or distances.max() > 1e-10:
            raise ValueError("Nodal ordering cannot be matched to the mesh")
        return fn.x.array.reshape(len(points), -1)[indices]

    return {"points_m": points, "quads": quads, "material": material, "von_mises_Pa": vm,
            "T_K": aligned(p.T)[:, 0], "uz_m": aligned(p.u)[:, 1]}


def solve(variant, mesh, out, geometry, source_bounds, watts, diagnose):
    inputs, materials = load("input.yaml"), load("materials.yaml")
    inputs["boundary_conditions_path"] = str(BASELINE / "boundary_conditions.yaml")
    for card in materials.values():
        card.update(T_ref=inputs["reference_temperature_K"], T_initial=inputs["wall_temperature_K"])
    gap = geometry["inner_radius_2"] - geometry["outer_radius_1"]
    h = 15.8e-4 * inputs["gas_temperature_K"]**0.79 / gap
    inputs["models"]["gap_conductance"] = {
        "type": "Fixed", "value": h, "surface_a": "stack_gap", "surface_b": "clad_gap",
    }
    if "coupling" in inputs or any("eigenstrain" in card or "swelling" in card for card in materials.values()):
        raise ValueError("This verification requires thermal-only data transfer and swelling OFF")
    power = float(watts.sum())
    p = Spine(inputs, str(mesh), geometry)
    p.load_materials(**materials)
    p.n_steps = 1
    p.current_step = 0
    p.parameters(lhr=power / geometry["Lz"])
    p.initialize_fields()
    p.set_boundary_conditions()
    cells = p.cell_tags.find(p.label_map["fuel"])
    xyz = p.mesh.geometry.x[p.mesh.geometry.dofmap[cells], :2]
    low, high = xyz.min(axis=1), xyz.max(axis=1)
    corners = np.stack((low, np.column_stack((low[:, 0], high[:, 1])),
                        np.column_stack((high[:, 0], low[:, 1])), high), axis=1)
    if xyz.shape[1] != 4 or not np.isclose(
        xyz[:, :, None, :], corners[:, None, :, :], rtol=0, atol=1e-12
    ).all(axis=-1).any(axis=1).all():
        raise ValueError("Expected rectangular first-order fuel cells")
    bounds = np.column_stack((low[:, 0], high[:, 0], low[:, 1], high[:, 1]))
    volume = cylindrical_volumes(bounds)
    if variant == "A":
        values = np.full(len(cells), power / volume.sum())
        coverage = None
    else:
        values, coverage = project_power(source_bounds, watts, bounds)
    q = dolfinx.fem.Function(p.Q, name="PrescribedHeatSource")
    dofs = [p.Q.dofmap.cell_dofs(int(c))[0] for c in cells]
    q.x.array[dofs] = values
    q.x.scatter_forward()
    p.q_third = q
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"No convergence for {variant}")
    p.get_results()
    result = diagnose(p, geometry, power)
    z, gap_profile = result["profiles"]["gap"]
    result["gap"]["maximum_z_m"] = float(z[gap_profile.argmax()])
    stress_band = geometry["Lz"] / 36
    split = {}
    for material, (layers, v) in result["profiles"]["stress_cell_layer_max"].items():
        center = layers.mean(axis=1)
        lower = center < stress_band
        upper = center > geometry["Lz"] - stress_band
        split[material] = {
            "active_interior_Pa": float(v[~(upper | lower)].max()),
            "lower_end_Pa": float(v[lower].max()), "upper_end_Pa": float(v[upper].max()),
        }
    result.update(
        converged=True, power_integrated_W=result["materials"]["fuel"]["power_W"],
        source_coverage_error=coverage, nominal_gap_m=gap, h_gap_W_m2K=h,
        q_fuel_W_m3={"min": float(values.min()), "mean": float(values @ volume / volume.sum()),
                     "max": float(values.max())},
        stress_split=split, terminal_band_width_m=stress_band,
    )
    fields = map_fields(p)
    fields["q_W_m3"] = q.x.array[[p.Q.dofmap.cell_dofs(c)[0] for c in range(len(fields["quads"]))]]
    np.testing.assert_array_equal(fields["q_W_m3"][fields["material"] != p.label_map["fuel"]], 0)
    for material, entry in result["materials"].items():
        np.testing.assert_allclose(fields["von_mises_Pa"][fields["material"] == p.label_map[material]].max(),
                                   entry["von_mises_cell_max_Pa"], rtol=1e-10)
    np.savez(out / "maps.npz", **fields)
    with OutputWriter(p, output_format="xdmf", output_dir=str(out), n_steps=1) as writer:
        writer.write()
    return result


def subtract(a, b):
    if isinstance(a, dict):
        return {key: subtract(value, b[key]) for key, value in a.items()}
    return a - b


def differences(a, b):
    keys = ("power_integrated_W", "q_fuel_W_m3", "Tmax_K", "gap", "delta_length_m",
            "max_abs_ur_m", "stress_split")
    delta = {key: subtract(b[key], a[key]) for key in keys}
    delta["Tmax_rz_m"] = [second - first for first, second in zip(a["Tmax_rz_m"], b["Tmax_rz_m"])]
    return delta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if MPI.COMM_WORLD.size != 1:
        parser.error("this runner uses one MPI rank")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    generate = runpy.run_path(str(BASELINE / "mesh.py"))["generate"]
    diagnose = runpy.run_path(str(BASELINE / "diagnostics.py"))["diagnose"]
    geometry = load("geometry.yaml")
    source, watts, provenance = read_source()
    cases, deltas = {}, {}
    for label, refinement in (("nominal", 1), ("refined", 2)):
        folder = out / label
        folder.mkdir()
        mesh = folder / "mesh.msh"
        mesh_stats = generate(mesh, geometry, refinement)
        cases[label] = {}
        for variant in "AB":
            case_output = folder / variant
            case_output.mkdir()
            result = solve(variant, mesh, case_output, geometry, source, watts, diagnose)
            cases[label][variant] = {**result, **mesh_stats}
        np.testing.assert_allclose(cases[label]["A"]["power_integrated_W"],
                                   cases[label]["B"]["power_integrated_W"], rtol=1e-11)
        deltas[label] = differences(cases[label]["A"], cases[label]["B"])
    summary = {"source": provenance, "runs": cases, "B_minus_A": deltas}
    (out / "results.json").write_text(json.dumps(summary, default=lambda a: a.tolist(),
                                                indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
