"""Run three isolated stationary Z3ST states using the archived 3500 h source."""

import argparse
import hashlib
import json
from pathlib import Path
import runpy

import dolfinx
from mpi4py import MPI
import numpy as np
import yaml

from z3st.core.spine import Spine
from z3st.coupling.openmc.conservative_transfer import ConservativeTransfer
from z3st.utils.writer import OutputWriter


CASE = Path(__file__).resolve().parent
PROTOTYPE = CASE.parents[2] / "regression/fe101"
ARCHIVED = CASE.parents[1] / "coupling/fe101_native_power/runs/full_native"
TIME_S = 3500 * 3600


def load(path):
    return yaml.safe_load(path.read_text())


def transfer_checks(problem):
    power, fima = problem._power_coupling, problem._fima_coupling
    fuels = problem.cell_tags.find(problem.label_map["fuel"])
    fuel_dofs = [problem.Q.dofmap.cell_dofs(int(c))[0] for c in fuels]
    passive = np.ones(len(problem.q_third.x.array), dtype=bool)
    passive[fuel_dofs] = False
    q = problem.q_third.x.array
    np.testing.assert_array_equal(q[passive], 0)
    if np.any(q < 0):
        raise ValueError("Negative deposited heating")
    target = float(power.history.power_at(power.time_s).sum()) if power else None
    checks = {"passive_max_abs_q_W_m3": float(np.abs(q[passive]).max())}
    if power:
        checks.update(
            power_target_W=target,
            power_overlap_W=float(q[power.dofs] @ power.transfer.volumes_m3),
            power_source_coverage_error=power.transfer.validate_complete_coverage(problem.mesh.comm),
        )
        np.testing.assert_allclose(checks["power_overlap_W"], target, rtol=1e-11)
    if fima:
        fields = (
            problem.fima_native, problem.swelling_eigenstrain_native,
            problem.initial_U_Zr_atom_density_native, problem.cumulative_fission_density_native,
        )
        for field in fields:
            np.testing.assert_array_equal(field.x.array[passive], 0)
        volume = fima.transfer.volumes_m3
        atoms = float(fields[2].x.array[fima.dofs] @ volume)
        fissions = float(fields[3].x.array[fima.dofs] @ volume)
        target_atoms = float(fima.history.initial_atoms.sum())
        target_fissions = float(fima.history.fissions_at(fima.time_s).sum())
        np.testing.assert_allclose([atoms, fissions], [target_atoms, target_fissions], rtol=1e-11)
        values = problem.fima_native.x.array[fima.dofs]
        np.testing.assert_allclose(values @ fima.transfer.initial_atoms, fissions, rtol=1e-11)
        checks.update(
            FIMA_passive_max_abs=float(np.abs(problem.fima_native.x.array[passive]).max()),
            FIMA_source_coverage_error=fima.coverage_error,
            FIMA_atom_weighted_mean=fissions / atoms,
            FIMA_max=float(values.max()),
            mapped_initial_atoms=atoms, target_initial_atoms=target_atoms,
            mapped_fissions=fissions, target_fissions=target_fissions,
        )
    else:
        if getattr(problem, "fima_native", None) is not None:
            raise RuntimeError("Unexpected FIMA field in an uncoupled variant")
        checks["FIMA_passive_max_abs"] = 0.0
    return checks, target


def source_cells(problem):
    """Export the actual thermal coefficient with its geometric cell bounds."""
    cells = problem.cell_tags.find(problem.label_map["fuel"])
    coords = problem.mesh.geometry.x[problem.mesh.geometry.dofmap[cells], :2]
    low, high = coords.min(axis=1), coords.max(axis=1)
    bounds = np.column_stack((low[:, 0], high[:, 0], low[:, 1], high[:, 1]))
    dofs = [problem.Q.dofmap.cell_dofs(int(cell))[0] for cell in cells]
    return bounds, problem.q_third.x.array[dofs]


def archived_replay(problem):
    """Check that the immutable adapters also reproduce the archived active-only map."""
    thermal = ARCHIVED / "output/thermal_fields.npz"
    with np.load(thermal) as old:
        heater = problem._power_coupling
        replay = ConservativeTransfer(heater.history, old["bounds_m"], 10.2)
        replay.validate_complete_coverage()
        q = replay.qdot_at(TIME_S)
        np.testing.assert_allclose(q, old["qdot_values"], rtol=1e-11)
    with np.load(ARCHIVED / "output/final_fields.npz") as old:
        fima = problem._fima_coupling
        replay = ConservativeTransfer(fima.history, old["native_bounds_m"], 10.2)
        replay.validate_complete_coverage()
        field = replay.fima_at(TIME_S)
        np.testing.assert_allclose(field, old["native_values"], rtol=1e-11)
    return True


def solve(variant, output, mesh_path, geometry, native, diagnose):
    inputs = load(PROTOTYPE / "archive/uniform/input.yaml")
    materials = {name: load(PROTOTYPE / path) for name, path in inputs["materials"].items()}
    materials["fuel"].pop("fima_source", None)
    materials["fuel"].pop("eigenstrain", None)
    materials["fuel"]["k"] = inputs["fuel_conductivity"]
    inputs["boundary_conditions_path"] = str(PROTOTYPE / inputs["boundary_conditions_path"])
    baseline_lhr = inputs["lhr_W_m"]
    if variant != "A":
        inputs["coupling"] = {"native_power": native["native_power"]}
        inputs["time"] = [TIME_S]
    if variant == "C":
        inputs["coupling"]["native_fima"] = native["native_fima"]
        cards = load(ARCHIVED / "fuel.yaml")
        materials["fuel"].update(
            eigenstrain="z3st." + cards["eigenstrain"],
            fima_source=cards["fima_source"],
        )
    p = Spine(input_file=inputs, mesh_file=str(mesh_path), geometry=geometry)
    p.load_materials(**materials)
    p.n_steps = 1
    p.current_step = 0
    p.parameters(lhr=baseline_lhr)
    p.initialize_fields()
    p.set_boundary_conditions()
    p.set_coupling_time(TIME_S)
    if variant == "A":
        p.q_third = dolfinx.fem.Function(p.Q, name="PrescribedHeatSource")
        cells = p.cell_tags.find(p.label_map["fuel"])
        dofs = [p.Q.dofmap.cell_dofs(int(cell))[0] for cell in cells]
        p.q_third.x.array[dofs] = baseline_lhr / p.area
        p.q_third.x.scatter_forward()
    checks, target = transfer_checks(p)
    if variant == "C":
        checks["archived_cellwise_power_and_FIMA_replay_passed"] = archived_replay(p)
    if not p.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0.0):
        raise RuntimeError(f"Z3ST did not converge for {variant}")
    p.get_results()
    lhr = target / geometry["Lz"] if target is not None else baseline_lhr
    result = diagnose(p, geometry, False, lhr)
    if target is not None:
        np.testing.assert_allclose(result["power_by_material_W"]["fuel"], target, rtol=1e-11)
    result.update(coupling=checks, case=variant, converged=True, archive_time_h=3500 if target else None)
    bounds, q = source_cells(p)
    np.savez(output / "source_cells.npz", bounds_m=bounds, q_W_m3=q)
    with OutputWriter(p, output_format="xdmf", output_dir=str(output), n_steps=1) as writer:
        writer.write(t=TIME_S if target is not None else 0)
    (output / "solver_metrics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for mesh and three stationary states")
    args = parser.parse_args()
    if MPI.COMM_WORLD.size != 1:
        parser.error("this verification requires one MPI rank")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    geometry = load(PROTOTYPE / "geometry.yaml")
    native = load(ARCHIVED / "input.yaml")["coupling"]
    for entry in native.values():
        entry["history_path"] = str((ARCHIVED / entry["history_path"]).resolve(strict=True))
    history = Path(native["native_power"]["history_path"])
    assert history == Path(native["native_fima"]["history_path"])
    generate = runpy.run_path(str(PROTOTYPE / "mesh.py"))["generate"]
    diagnose = runpy.run_path(str(PROTOTYPE / "diagnostics.py"))["diagnose"]
    mesh_path = output / "mesh.msh"
    mesh_stats = generate(mesh_path, geometry, segment=False, refinement=1)
    provenance = {
        "source": str(history.relative_to(CASE.parents[1])),
        "sha256": hashlib.sha256(history.read_bytes()).hexdigest(),
        "archive_time_s": TIME_S,
        **mesh_stats,
    }
    (output / "source.json").write_text(json.dumps(provenance, indent=2) + "\n")
    for variant in "ABC":
        folder = output / variant
        folder.mkdir()
        (folder / "mesh.msh").symlink_to("../mesh.msh")
        solve(variant, folder, mesh_path, geometry, native, diagnose)


if __name__ == "__main__":
    main()
