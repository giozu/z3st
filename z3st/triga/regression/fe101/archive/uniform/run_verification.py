"""Run stationary Z3ST solves for the isolated FE101 feasibility case."""

import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

import dolfinx
from mpi4py import MPI
import numpy as np
import yaml

from z3st.core.spine import Spine
from z3st.utils.writer import OutputWriter

CASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CASE))
from diagnostics import diagnose
from mesh import generate
sys.path.pop(0)


def load(name):
    return yaml.safe_load((CASE / name).read_text())


def run(variant, output):
    segment = variant == "segment"
    cold = variant == "cold"
    input_file = yaml.safe_load(Path(__file__).with_name("input.yaml").read_text())
    geometry = load(input_file["geometry_path"])
    materials = {name: load(path) for name, path in input_file["materials"].items()}
    materials["fuel"].pop("fima_source", None)
    materials["fuel"].pop("eigenstrain", None)
    materials["fuel"]["k"] = input_file["fuel_conductivity"]
    power_per_length = 0.0 if cold else input_file["lhr_W_m"]
    bc_source = input_file["boundary_conditions_path"]
    input_file["boundary_conditions_path"] = str(CASE / bc_source)
    if segment:
        for name in ("graphite", "sm_disk"):
            del materials[name]
        input_file["materials"] = {name: input_file["materials"][name] for name in materials}
        bcs = load(bc_source)
        bcs["thermal"]["aluminum"].pop()
        bcs["mechanical"]["aluminum"][1]["region"] = "clad_support"
        bcs["mechanical"]["fuel"] = [{"type": "Clamp_y", "region": "fuel_bottom"}]
        path = output / "boundary_conditions.yaml"
        path.write_text(yaml.safe_dump(bcs))
        input_file["boundary_conditions_path"] = str(path)
    elif cold:
        bcs = load(bc_source)
        for condition in bcs["thermal"]["aluminum"]:
            if condition["type"] == "Dirichlet":
                condition["temperature"] = 293.15
        for card in materials.values():
            card["T_initial"] = 293.15
        path = output / "boundary_conditions.yaml"
        path.write_text(yaml.safe_dump(bcs))
        input_file["boundary_conditions_path"] = str(path)

    mesh_path = output / input_file["mesh_path"]
    mesh_stats = generate(mesh_path, geometry, segment, refinement=2 if variant == "refined" else 1)
    problem = Spine(input_file=input_file, mesh_file=str(mesh_path), geometry=geometry)
    problem.load_materials(**materials)
    problem.n_steps = 1
    problem.current_step = 0
    problem.parameters(lhr=power_per_length)
    problem.initialize_fields()
    problem.set_boundary_conditions()

    # The standard nodal source would share nonzero interface nodes with the
    # passive Sm disks. Use a case-local DG0 coefficient before assembly.
    space = dolfinx.fem.functionspace(problem.mesh, ("DG", 0))
    source = dolfinx.fem.Function(space, name="PrescribedHeatSource")
    cells = problem.cell_tags.find(geometry["labels"]["fuel"])
    dofs = [space.dofmap.cell_dofs(int(cell))[0] for cell in cells]
    source.x.array[dofs] = power_per_length / (np.pi * geometry["outer_radius_1"]**2)
    source.x.scatter_forward()
    problem.q_third = source

    started = perf_counter()
    if not problem.solve(max_iters=input_file["solver_settings"]["max_iters"], dt=0.0):
        raise RuntimeError(f"Z3ST did not converge for {variant}")
    elapsed = perf_counter() - started
    problem.get_results()
    result = diagnose(problem, geometry, segment, power_per_length)
    if cold:
        np.testing.assert_allclose([result["Tmin_K"], result["Tmax_K"]], 293.15, atol=1e-8, rtol=0)
        np.testing.assert_allclose([result["max_abs_ur_m"], result["max_abs_uz_m"]], 0, atol=1e-11)
    # XDMF stores stress for each cell, avoiding nodal evaluation of u_r/r
    # on the axis and nodal mixing across different materials.
    with OutputWriter(problem, output_format="xdmf", output_dir=str(output), n_steps=1) as writer:
        writer.write()
    result.update(mesh_stats, variant=variant, converged=True, solve_wall_s=elapsed)
    (output / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=("segment", "full", "refined", "cold"))
    parser.add_argument("output", type=Path, help="new directory for mesh, fields and results")
    args = parser.parse_args()
    if MPI.COMM_WORLD.size != 1:
        parser.error("this verification runner requires one MPI rank")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    run(args.variant, output)


if __name__ == "__main__":
    main()
