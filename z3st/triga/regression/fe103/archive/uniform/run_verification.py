"""Run stationary FE103 checks without importing any neutron fields."""

import argparse
import json
from pathlib import Path
import sys

import dolfinx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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


def plot(profiles, out):
    fig, panels = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    thermal, clearance, displacement, stress = panels.flat
    for ax, quantity, ylabel, scale in (
        (thermal, "temperature", "T (K)", 1), (displacement, "uz", "u_z (µm)", 1e6)
    ):
        labels = {"zr_axis": "Asse Zr", "fuel_inner": "Interfaccia Zr–fuel", "fuel_outer": "Fuel esterno",
                  "clad_inner": "Tubo interno", "clad_outer": "Tubo esterno",
                  "assembly_axis": "Asse assieme", "upper_axis": "Asse testata superiore"}
        for label, (z, values) in profiles[quantity].items():
            ax.plot(z * 1e3, values * scale, label=labels[label])
        ax.set_ylabel(ylabel)
        ax.legend(frameon=False, fontsize=8)
    z, gap = profiles["gap"]
    clearance.plot(z * 1e3, gap * 1e6, color="#a5462a")
    clearance.set_ylabel("Gap (µm)")
    for name, (layers, values) in profiles["stress_cell_layer_max"].items():
        stress.stairs(values * 1e-6, np.r_[layers[:, 0], layers[-1, 1]] * 1e3,
                      label="Fuel" if name == "fuel" else "SS304")
    stress.set_ylabel("Von Mises max per strato (MPa)")
    stress.legend(frameon=False)
    for ax in panels.flat:
        for plane in z[[0, -1]] * 1e3:
            ax.axvline(plane, color="#8f847b", ls=":", lw=0.8)
        ax.set_xlabel("z dal fondo del fuel attivo (mm)")
        ax.grid(alpha=0.2)
    for suffix in ("png", "pdf"):
        fig.savefig(out / f"axial_profiles.{suffix}", dpi=190)
    plt.close(fig)


def run(variant, out):
    inputs = load("input.yaml")
    geometry = load(inputs["geometry_path"])
    materials = {label: load(card) for label, card in inputs["materials"].items()}
    inputs.pop("coupling", None)
    cold = variant == "cold"
    length = geometry["Lz"]
    lhr = 0.0 if cold else 1000.0 / length
    if cold:
        for card in materials.values():
            card["T_initial"] = card["T_ref"]
    boundaries = load("boundary_conditions.yaml")
    if cold:
        for condition in boundaries["thermal"]["ss304"]:
            if condition["type"] == "Dirichlet":
                condition["temperature"] = materials["ss304"]["T_ref"]
    bcs = out / "boundary_conditions.yaml"
    bcs.write_text(yaml.safe_dump(boundaries))
    inputs["boundary_conditions_path"] = str(bcs)
    gap = geometry["inner_radius_2"] - geometry["outer_radius_1"]
    h = inputs["models"]["gap_conductance"]["value"]
    mesh = out / "mesh.msh"
    mesh_stats = generate(mesh, geometry, 2 if variant == "refined" else 1)
    problem = Spine(inputs, str(mesh), geometry)
    problem.load_materials(**materials)
    problem.n_steps = 1
    problem.current_step = 0
    problem.parameters(lhr=lhr)
    problem.initialize_fields()
    problem.set_boundary_conditions()
    source = dolfinx.fem.Function(problem.Q, name="PrescribedHeatSource")
    cells = problem.cell_tags.find(problem.label_map["fuel"])
    dofs = [problem.Q.dofmap.cell_dofs(int(cell))[0] for cell in cells]
    source.x.array[dofs] = lhr / problem.area
    source.x.scatter_forward()
    problem.q_third = source
    if not problem.solve(max_iters=inputs["solver_settings"]["max_iters"], dt=0):
        raise RuntimeError(f"Stationary solve did not converge for {variant}")
    problem.get_results()
    result = diagnose(problem, geometry, length * lhr)
    if cold:
        np.testing.assert_allclose(result["Tmax_K"], materials["fuel"]["T_ref"], rtol=0, atol=1e-8)
        np.testing.assert_allclose([result["max_abs_ur_m"], result["max_abs_uz_m"]], 0, atol=1e-11)
    result.update(mesh_stats, variant=variant, converged=True, initial_gap_m=gap,
                  gap_conductance_W_m2K=h, power_W=lhr * length)
    if variant == "nominal":
        plot(result["profiles"], out)
        with OutputWriter(problem, output_format="xdmf", output_dir=str(out), n_steps=1) as writer:
            writer.write()
    (out / "results.json").write_text(json.dumps(result, default=lambda a: a.tolist(),
                                               indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=("nominal", "refined", "cold"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if MPI.COMM_WORLD.size != 1:
        parser.error("this runner uses one MPI rank")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    run(args.variant, out)


if __name__ == "__main__":
    main()
