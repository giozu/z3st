"""Verify an explicit FE103 swelling input without changing the thermal source."""

import argparse
import json
from pathlib import Path
import runpy
from types import SimpleNamespace

import dolfinx
import gmsh
from mpi4py import MPI
import numpy as np
import yaml

from z3st.core.spine import Spine
from swelling_input import SwellingInput, eigenstrain, fuel_cells


CASE = Path(__file__).resolve().parent
BASELINE = CASE.parents[2] / "regression/fe103/fe103_full_2D"
STATIC = BASELINE.parent / "fe103_full_2D_static"
LEVELS = (0, 5e-5, 1e-4, 1.5e-4, 2e-4, 3e-4)
CU = 1.5e-4


def load(name):
    return yaml.safe_load((BASELINE / name).read_text())


def evaluate_tensor(problem, expression):
    space = dolfinx.fem.functionspace(problem.mesh, ("DG", 0, (3, 3)))
    fn = dolfinx.fem.Function(space)
    fn.interpolate(dolfinx.fem.Expression(expression, space.element.interpolation_points))
    n = problem.mesh.topology.index_map(problem.tdim).size_local
    indices = [space.dofmap.cell_dofs(c)[0] for c in range(n)]
    return fn.x.array.reshape(-1, 3, 3)[indices]


def bind_check(p, owner, fuel):
    """Evaluate the coefficient on all cells and check its independence."""
    n = p.mesh.topology.index_map(p.tdim).size_local
    q_before = p.q_third.x.array.copy()
    bu_before = p.burnup.x.array.copy()
    try:
        # Distinguish the prescribed field from any accidental BU fallback.
        p.burnup.x.array[:] = 1000
        tensor = evaluate_tensor(p, p.eigenstrain(None, p.materials["fuel"]))
    finally:
        p.burnup.x.array[:] = bu_before
        p.burnup.x.scatter_forward()
    fima = np.zeros(n)
    fima[fuel] = owner.field.x.array[owner.dofs]
    expected = fima[:, None, None] * np.eye(3)
    np.testing.assert_allclose(tensor, expected, rtol=1e-14, atol=0)
    np.testing.assert_allclose(np.trace(tensor, axis1=1, axis2=2), 3 * fima, rtol=1e-14, atol=0)
    np.testing.assert_array_equal(p.q_third.x.array, q_before)
    return fima, tensor


def free_expansion(out):
    """Independent annular traction-free patch with the production material hook."""
    geom = load("geometry.yaml")
    ri, ro, length = (geom[k] for k in ("inner_radius_1", "outer_radius_1", "Lz"))
    mesh = out / "free_expansion.msh"
    gmsh.initialize()
    try:
        gmsh.model.add("FE103 annular free expansion")
        face = gmsh.model.occ.addRectangle(ri, 0, 0, ro - ri, length)
        gmsh.model.occ.synchronize()
        for _, tag in gmsh.model.getBoundary([(2, face)], oriented=False):
            x0, y0, _, x1, y1, _ = gmsh.model.getBoundingBox(1, tag)
            gmsh.model.mesh.setTransfiniteCurve(tag, 9)
            if abs(y0) < 1e-6 and abs(y1) < 1e-6:
                gmsh.model.addPhysicalGroup(1, [tag], 12, "support")
        gmsh.model.addPhysicalGroup(2, [face], 1, "fuel")
        gmsh.model.mesh.setTransfiniteSurface(face)
        gmsh.model.mesh.setRecombine(2, face)
        gmsh.model.mesh.generate(2)
        gmsh.write(str(mesh))
    finally:
        gmsh.finalize()
    inputs = load("input.yaml")
    inputs["models"] = {"mechanical": True}
    inputs["solver_settings"]["relax_u"] = 1.0
    boundary = out / "free_boundary.yaml"
    boundary.write_text("mechanical:\n  fuel:\n    - {type: Clamp_y, region: support}\n")
    inputs["boundary_conditions_path"] = str(boundary)
    p = Spine(inputs, str(mesh), geom)
    fuel = load("materials.yaml")["fuel"]
    fuel.update(eigenstrain="swelling_input.eigenstrain", T_ref=293.15, T_initial=293.15)
    p.load_materials(fuel=fuel)
    p.n_steps = 1
    p.current_step = 0
    p.parameters(lhr=0)
    p.initialize_fields()
    p.set_boundary_conditions()
    _, bounds, dofs = fuel_cells(p)
    owner = SwellingInput(p, bounds, dofs)
    owner.assign(CU)
    if not p.solve(max_iters=100, dt=0):
        raise RuntimeError("Free expansion solve did not converge")
    p.get_results()
    coordinates = p.V_m.tabulate_dof_coordinates()[:, :2]
    u = p.u.x.array.reshape(-1, 2)
    exact = CU * coordinates
    np.testing.assert_allclose(u, exact, rtol=0, atol=1e-9)
    np.testing.assert_allclose(evaluate_tensor(p, p.strain),
                               np.broadcast_to(CU * np.eye(3), (len(dofs), 3, 3)), atol=1e-10, rtol=0)
    strain = evaluate_tensor(p, eigenstrain(None, fuel, model=p))
    np.testing.assert_allclose(strain, np.broadcast_to(CU * np.eye(3), strain.shape),
                               atol=0, rtol=1e-14)
    material = p.materials["fuel"]
    # The mechanical-only output writer omits eigenstress. Evaluate the
    # physical constitutive stress directly using the terms of the solve.
    physical_stress = p.sigma_mech(p.u, material) + p.sigma_th(None, material)
    max_stress = float(np.abs(evaluate_tensor(p, physical_stress)).max())
    np.testing.assert_allclose(max_stress, 0, atol=1e-2, rtol=0)
    return {
        "FIMA_prescribed": CU, "epsilon_diagonal": [CU] * 3, "volumetric_strain": 3 * CU,
        "max_displacement_error_m": float(np.abs(u - exact).max()),
        "expected_delta_length_m": CU * length, "computed_delta_length_m": float(u[:, 1].max()),
        "expected_outer_radial_displacement_m": CU * ro,
        "computed_outer_radial_displacement_m": float(u[:, 0].max()),
        "max_abs_stress_tensor_Pa": max_stress,
    }


def manufactured_check(owner, bounds):
    """Exercise 3×10 geometric/time mapping with an in-memory numerical fixture."""
    from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes

    cm = bounds * 100
    cm[:, 2:] += 8.81
    volume = cylindrical_volumes(cm)
    # Unit atom density for a synthetic verification, never used in a solve.
    fixture = SimpleNamespace(bounds_cm=cm, volumes_cm3=volume, initial_atoms=volume,
                              fissions_at=lambda time: volume * np.linspace(1e-5, 3e-5, 30) * time)
    coverage = owner.set_history(fixture, 0.5)
    assert np.ptp(owner.field.x.array[owner.dofs]) > 0
    return coverage


def solve(out, mesh, geom, power_bounds, watts, project, diagnose, mode, native=None):
    inputs, materials = load("input.yaml"), load("materials.yaml")
    inputs["boundary_conditions_path"] = str(BASELINE / "boundary_conditions.yaml")
    for card in materials.values():
        card.update(T_ref=inputs["reference_temperature_K"], T_initial=inputs["wall_temperature_K"])
    materials["fuel"]["eigenstrain"] = "swelling_input.eigenstrain"
    gap = geom["inner_radius_2"] - geom["outer_radius_1"]
    inputs["models"]["gap_conductance"] = {
        "type": "Fixed", "value": 15.8e-4 * inputs["gas_temperature_K"]**0.79 / gap,
        "surface_a": "stack_gap", "surface_b": "clad_gap",
    }
    power = float(watts.sum())
    p = Spine(inputs, str(mesh), geom)
    p.load_materials(**materials)
    p.n_steps = 1
    p.current_step = 0
    p.parameters(lhr=power / geom["Lz"])
    p.initialize_fields()
    p.set_boundary_conditions()
    cells, bounds, dofs = fuel_cells(p)
    q = dolfinx.fem.Function(p.Q, name="PrescribedHeatSource")
    values, coverage = project(power_bounds, watts, bounds)
    q.x.array[dofs] = values
    q.x.scatter_forward()
    p.q_third = q
    owner = SwellingInput(p, bounds, dofs)
    info = {"kind": "uniform_exploratory", "FIMA_prescribed": mode}
    if native is None:
        if mode == 0:
            info["manufactured_3x10_coverage_error"] = manufactured_check(owner, power_bounds.copy())
        owner.assign(mode)
    else:
        info = {"kind": "external_depletion_history", **owner.load_archive(*native, power_bounds)}
    fima, tensor = bind_check(p, owner, cells)
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"No convergence for {out.name}")
    p.get_results()
    result = diagnose(p, geom, power)
    stress = {}
    for material, (layers, maxima) in result["profiles"]["stress_cell_layer_max"].items():
        z = layers.mean(axis=1)
        inside = (z >= geom["Lz"]/36) & (z <= geom["Lz"]*(35/36))
        stress[material] = float(maxima[inside].max())
    result.update(input=info, power_coverage_error=coverage, converged=True, interior_VM_Pa=stress,
                  contact_active=False, contact_model_enabled=False, tensor_binding_check_passed=True)
    points = p.mesh.geometry.x[:, :2]
    quads = p.mesh.geometry.dofmap[:len(fima)]
    np.savez(out / "maps.npz", points_m=points, quads=quads, fima=fima,
             swelling_tensor_rr_theta_zz=tensor, fuel_cells=cells)
    return result, p.T.x.array.copy(), p.u.x.array.copy(), q.x.array.copy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--history", type=Path, help="future verified 3×10 depletion CSV")
    parser.add_argument("--time-s", type=float)
    parser.add_argument("--reference-fields", type=Path, help="optional fields.h5 from the archived B solve")
    args = parser.parse_args()
    if (args.history is None) != (args.time_s is None):
        parser.error("--history and --time-s must be supplied together")
    if MPI.COMM_WORLD.size != 1:
        parser.error("this runner uses one MPI rank")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    loaders = runpy.run_path(str(STATIC / "static_source.py"))
    source, watts, provenance = loaders["read_source"]()
    project = loaders["project_power"]
    geom = load("geometry.yaml")
    mesh = out / "mesh.msh"
    mesh_stats = runpy.run_path(str(BASELINE / "mesh.py"))["generate"](mesh, geom, 1)
    diagnose = runpy.run_path(str(BASELINE / "diagnostics.py"))["diagnose"]
    summary = {"power_source": provenance, "mesh": mesh_stats, "free_expansion": free_expansion(out),
               "uniform": []}
    target_B = json.loads((STATIC / "results.json").read_text())["runs"]["nominal"]["B"]
    for i, level in enumerate(LEVELS):
        folder = out / f"uniform_{i}"
        folder.mkdir()
        result, T, u, q = solve(folder, mesh, geom, source, watts, project, diagnose, level)
        if i == 0:
            reference_T, reference_q = T, q
            summary["C0_against_B"] = check_c0(result, target_B, args.reference_fields, T, u)
        np.testing.assert_array_equal(q, reference_q)
        np.testing.assert_allclose(T, reference_T, rtol=0, atol=1e-6)
        result["max_abs_delta_T_from_C0_K"] = float(np.abs(T-reference_T).max())
        summary["uniform"].append(result)
    if args.history:
        folder = out / "external"
        folder.mkdir()
        summary["external"], *_ = solve(folder, mesh, geom, source, watts, project, diagnose, None,
                                        native=(args.history, args.time_s))
    (out / "results.json").write_text(json.dumps(summary, default=lambda a: a.tolist(),
                                                indent=2, allow_nan=False) + "\n")


def check_c0(result, reference, fields, T, u):
    verification = {"scalar_checks_passed": True, "full_field_comparison": fields is not None}
    for key, atol in (("Tmax_K", 1e-6), ("max_abs_ur_m", 1e-9)):
        np.testing.assert_allclose(result[key], reference[key], atol=atol, rtol=0)
    for name in ("fuel", "cladding", "assembly"):
        np.testing.assert_allclose(result["delta_length_m"][name], reference["delta_length_m"][name],
                                   atol=1e-9, rtol=0)
    for key in ("minimum_m", "mean_m", "maximum_m"):
        np.testing.assert_allclose(result["gap"][key], reference["gap"][key], atol=1e-9, rtol=0)
    for material in ("fuel", "ss304"):
        np.testing.assert_allclose(result["interior_VM_Pa"][material],
                                   reference["stress_split"][material]["active_interior_Pa"], atol=1e-2, rtol=0)
    if fields is not None:
        import h5py
        with h5py.File(fields, "r") as stream:
            old_T = stream["Function/Temperature/0"][:].ravel()
            np.testing.assert_allclose(T, old_T, rtol=0, atol=1e-6)
            old_u = stream["Function/Displacement/0"][:, :2]
            np.testing.assert_allclose(u.reshape(-1, 2), old_u, rtol=0, atol=1e-9)
            verification["max_abs_delta_T_K"] = float(np.abs(T - old_T).max())
            verification["max_abs_delta_u_m"] = float(np.abs(u.reshape(-1, 2) - old_u).max())
    return verification


if __name__ == "__main__":
    main()
