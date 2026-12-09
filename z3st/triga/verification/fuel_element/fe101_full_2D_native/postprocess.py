"""Compare the three stationary full-FE101 verification states."""

import argparse
import json
from pathlib import Path
import runpy

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
import yaml

from run_verification import ARCHIVED, CASE, PROTOTYPE
from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes


LABELS = {"A": "A · uniforme, swelling OFF", "B": "B · nativo, swelling OFF", "C": "C · nativo, swelling ON"}
COLORS = dict(zip("ABC", ("#4d5663", "#196883", "#b4412b")))
ATOL = 1e-10


def case_profiles(folder, geometry, tools):
    points, cells, mats, tags, temperature, u, vm = tools["load_snapshot"](folder, geometry["labels"])
    result = json.loads((folder / "solver_metrics.json").read_text())
    length = geometry["Lz"]
    rf, ri, ro = (geometry[key] for key in ("outer_radius_1", "inner_radius_2", "outer_radius_2"))

    def trace(field, edges):
        return tools["axial_trace"](points, field, edges)

    axis_active = tags["axis"][np.all((points[tags["axis"], 1] >= -ATOL)
                                     & (points[tags["axis"], 1] <= length + ATOL), axis=1)]
    # The wet tube exterior is also present in the cell mesh. Take the
    # vertical law from its ordered nodes on the full tube interval.
    planes = geometry["axial_planes_m"]
    r, z = points.T
    nodes = np.flatnonzero(np.isclose(r, ro, rtol=0, atol=ATOL)
                           & (z >= planes["stack_bottom"] - ATOL) & (z <= planes["stack_top"] + ATOL))
    nodes = nodes[np.argsort(z[nodes])]
    outer_tube = np.column_stack((nodes[:-1], nodes[1:]))
    outer_active = outer_tube[np.all((points[outer_tube, 1] >= -ATOL)
                                    & (points[outer_tube, 1] <= length + ATOL), axis=1)]
    tz, axis_t = trace(temperature, axis_active)
    temperatures = {"fuel_axis": axis_t}
    for key, edges in (("fuel_surface", tags["fuel_gap"]), ("clad_inner", tags["clad_gap"]),
                       ("clad_outer", outer_active)):
        section_z, values = trace(temperature, edges)
        np.testing.assert_allclose(section_z, tz, rtol=0, atol=ATOL)
        temperatures[key] = values
    z_f, ur_f = trace(u[:, 0], tags["fuel_gap"])
    z_c, ur_c = trace(u[:, 0], tags["clad_gap"])
    np.testing.assert_allclose(z_f, z_c, rtol=0, atol=ATOL)
    gap = ri - rf + ur_c - ur_f
    np.testing.assert_allclose(gap.min(), result["minimum_deformed_gap_m"], rtol=0, atol=1e-11)
    assert gap.min() > 0
    peak = int(temperature.argmax())
    np.testing.assert_allclose(temperature[peak], result["Tmax_K"], rtol=0, atol=1e-8)
    np.testing.assert_allclose([r.min(), r.max()], [0, ro], rtol=0, atol=ATOL)
    vmax = {}
    for material in ("fuel", "aluminum"):
        z_limits = points[cells, 1]
        lower, upper = tz[1], tz[-2]
        interior = (z_limits.min(axis=1) >= lower - ATOL) & (z_limits.max(axis=1) <= upper + ATOL)
        selected = mats == material
        peak_cell = np.flatnonzero(selected)[np.argmax(vm[selected])]
        np.testing.assert_allclose(vm[peak_cell], result["materials"][material]["von_mises_cell_max_Pa"], rtol=1e-9)
        vmax[material] = {
            "global_Pa": float(vm[peak_cell]),
            "global_rz_m": points[cells[peak_cell]].mean(axis=0).tolist(),
            "interior_active_Pa": float(vm[selected & interior].max()),
            "end_regions_Pa": float(vm[selected & ~interior].max()),
        }

    with np.load(folder / "source_cells.npz") as source:
        bounds, values = source["bounds_m"], source["q_W_m3"]
        volume = cylindrical_volumes(bounds)
        slabs, group = np.unique(bounds[:, 2:].round(10), axis=0, return_inverse=True)
        watts = np.bincount(group, weights=values * volume)
        q = watts / np.bincount(group, weights=volume)
        np.testing.assert_allclose(watts.sum(), result["power_by_material_W"]["fuel"], rtol=1e-11)
    assembly_z, assembly_u = trace(u[:, 1], tags["axis"])
    tube_z, tube_u = trace(u[:, 1], outer_tube)
    metrics = {
        "power_W": result["power_by_material_W"]["fuel"],
        "Tmax_K": float(temperature[peak]),
        "Tmax_rz_m": points[peak].tolist(),
        "Tmax_materials": sorted(set(mats[np.any(cells == peak, axis=1)])),
        "gap_min_m": float(gap.min()),
        "gap_min_z_m": float(z_f[gap.argmin()]),
        "gap_mean_m": float(np.trapezoid(gap, z_f) / length),
        "gap_max_m": float(gap.max()),
        "delta_length_m": {name: section["delta_length_m"] for name, section in result["sections"].items()},
        "max_abs_ur_m": result["max_abs_ur_m"],
        "von_mises": vmax,
        "energy_imbalance_W": result["energy_imbalance_W"],
        "coupling": result["coupling"],
    }
    profiles = {
        "active_z_m": tz, "temperatures_K": temperatures, "gap_m": gap,
        "assembly_z_m": assembly_z, "assembly_uz_m": assembly_u,
        "tube_z_m": tube_z, "tube_uz_m": tube_u,
        "fuel_axis_uz_m": trace(u[:, 1], axis_active)[1],
        "q_bounds_z_m": slabs, "q_cross_section_mean_W_m3": q,
    }
    return metrics, profiles


def saved_active_reference(geometry, tools):
    saved = pv.read(ARCHIVED / "output/fields_0020.vtu")
    rows = (ARCHIVED / "output/diagnostic_history.jsonl").read_text().splitlines()
    final, = [row for line in rows if (row := json.loads(line))["time_h"] == 3500]
    points = saved.points[:, :2]
    axis = np.flatnonzero(np.isclose(points[:, 0], 0, atol=ATOL))
    axis = axis[np.argsort(points[axis, 1])]
    temperature = saved.point_data["Temperature"]
    uz = saved.point_data["Displacement"][:, 1]
    peak = int(temperature.argmax())
    delta_length = {}
    for number, name in ((1, "fuel"), (2, "cladding")):
        lo = geometry[f"inner_radius_{number}"]
        hi = geometry[f"outer_radius_{number}"]
        r, z = points.T
        means = []
        for plane in (0, geometry["Lz"]):
            ids = np.flatnonzero((r >= lo - ATOL) & (r <= hi + ATOL)
                                 & np.isclose(z, plane, atol=ATOL, rtol=0))
            ids = ids[np.argsort(r[ids])]
            np.testing.assert_allclose(r[ids[[0, -1]]], [lo, hi], atol=ATOL, rtol=0)
            means.append(tools["section_mean"](points, uz, np.column_stack((ids[:-1], ids[1:]))))
        delta_length[name] = means[1] - means[0]
    return {
        "power_W": final["fuel_power_FE_W"],
        "Tmax_K": float(temperature[peak]), "Tmax_rz_m": points[peak].tolist(),
        "gap_min_m": final["gap_min_m"], "gap_mean_m": final["gap_mean_m"],
        "gap_max_m": final["gap_max_m"], "gap_min_z_m": final["gap_min_position_local_z_m"],
        "delta_length_m": delta_length,
        "fuel_axis_z_m": points[axis, 1].tolist(),
        "fuel_axis_K": temperature[axis].tolist(),
    }


def plot(output, profiles, old):
    fig, panels = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    source, thermal, gap, motion = panels.flat
    for case, p in profiles.items():
        color, label = COLORS[case], LABELS[case]
        z = p["active_z_m"] * 1e3
        bounds, q = p["q_bounds_z_m"], p["q_cross_section_mean_W_m3"]
        source.stairs(q * 1e-6, np.r_[bounds[:, 0], bounds[-1, 1]] * 1e3,
                      label=label, color=color, linestyle="--" if case == "C" else "-")
        t = p["temperatures_K"]
        thermal.plot(z, t["fuel_axis"], label=label, color=color, ls="--" if case == "C" else "-")
        thermal.plot(z, t["fuel_surface"], color=color, ls=":")
        gap.plot(z, p["gap_m"] * 1e6, color=color, label=label)
        motion.plot(p["assembly_z_m"] * 1e3, p["assembly_uz_m"] * 1e6, color=color, label=label)
        motion.plot(p["tube_z_m"] * 1e3, p["tube_uz_m"] * 1e6, color=color, ls=":")
    thermal.plot(np.array(old["fuel_axis_z_m"]) * 1e3, old["fuel_axis_K"], color="#777064",
                 ls="--", lw=1.2, label="Archivio, solo attivo · asse")
    for ax, title, ylabel in (
        (source, "Sorgente nel fuel · media di sezione", "q‴ (MW/m³)"),
        (thermal, "Temperatura · asse e superficie fuel (puntinata)", "T (K)"),
        (gap, "Gap radiale ricostruito", "g (µm)"),
        (motion, "Spostamento · asse assieme e tubo esterno (puntinato)", "u_z (µm)"),
    ):
        for edge in (0, 355.6):
            ax.axvline(edge, ls=":", lw=0.7, color="#858585")
        ax.set(title=title, ylabel=ylabel, xlabel="z dal fondo del fuel attivo (mm)")
        ax.grid(alpha=0.18)
        ax.legend(frameon=False, fontsize=8)
    for fmt in ("png", "pdf"):
        fig.savefig(output / f"axial_comparison.{fmt}", dpi=190)
    plt.close(fig)


def differences(a, b):
    keys = ("power_W", "Tmax_K", "gap_min_m", "gap_mean_m", "gap_max_m", "gap_min_z_m", "max_abs_ur_m")
    return {
        **{key: a[key] - b[key] for key in keys},
        "delta_length_m": {name: val - b["delta_length_m"][name] for name, val in a["delta_length_m"].items()},
        "von_mises_Pa": {
            name: {key: a["von_mises"][name][key] - b["von_mises"][name][key]
                   for key in ("global_Pa", "interior_active_Pa", "end_regions_Pa")}
            for name in a["von_mises"]
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("--output", type=Path, default=CASE / "postprocessing")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    geometry = yaml.safe_load((PROTOTYPE / "geometry.yaml").read_text())
    tools = runpy.run_path(str(PROTOTYPE / "postprocessing/postprocess.py"))
    metrics, profiles = {}, {}
    for name in "ABC":
        metrics[name], profiles[name] = case_profiles(args.runs / name, geometry, tools)
    a, b, c = (metrics[name] for name in "ABC")
    reference = json.loads((PROTOTYPE / "results.json").read_text())["full"]
    np.testing.assert_allclose(a["Tmax_K"], reference["Tmax_K"], atol=1e-8, rtol=0)
    np.testing.assert_allclose([a["delta_length_m"][key] for key in reference["sections"]],
                               [v["delta_length_m"] for v in reference["sections"].values()],
                               atol=1e-11, rtol=0)
    np.testing.assert_array_equal(profiles["B"]["q_cross_section_mean_W_m3"],
                                  profiles["C"]["q_cross_section_mean_W_m3"])
    with np.load(args.runs / "B/source_cells.npz") as source_b, np.load(args.runs / "C/source_cells.npz") as source_c:
        for field in ("bounds_m", "q_W_m3"):
            np.testing.assert_array_equal(source_b[field], source_c[field])
    with h5py.File(args.runs / "B/fields.h5") as field_b, h5py.File(args.runs / "C/fields.h5") as field_c:
        temperature_b = field_b["Function/Temperature"]
        temperature_c = field_c["Function/Temperature"]
        step_b, = temperature_b.keys()
        step_c, = temperature_c.keys()
        np.testing.assert_allclose(temperature_b[step_b][:], temperature_c[step_c][:], atol=1e-6, rtol=0)
    for line in profiles["B"]["temperatures_K"]:
        np.testing.assert_allclose(profiles["B"]["temperatures_K"][line], profiles["C"]["temperatures_K"][line],
                                   atol=1e-6, rtol=0)
    old = saved_active_reference(geometry, tools)
    np.testing.assert_allclose(c["power_W"], old["power_W"], rtol=1e-11)
    # The heat equation is linear with fixed k and h and a 300 K sink.
    # This reconstructs the equal-power uniform temperature without a fourth solve.
    factor = b["power_W"] / a["power_W"]
    uniform_equal_power_tmax = 300 + factor * (a["Tmax_K"] - 300)
    summary = {
        "source": json.loads((args.runs / "source.json").read_text()),
        "cases": metrics, "B_minus_A": differences(b, a), "C_minus_B": differences(c, b),
        "archived_active_reference": old,
        "thermal_distribution_at_equal_power": {
            "power_ratio": factor,
            "uniform_Tmax_K": uniform_equal_power_tmax,
            "native_minus_equal_power_uniform_Tmax_K": b["Tmax_K"] - uniform_equal_power_tmax,
        },
    }
    (args.output / "comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    (args.output / "profiles.json").write_text(
        json.dumps(profiles, default=lambda a: a.tolist(), indent=2, allow_nan=False) + "\n"
    )
    plot(args.output, profiles, old)


if __name__ == "__main__":
    main()
