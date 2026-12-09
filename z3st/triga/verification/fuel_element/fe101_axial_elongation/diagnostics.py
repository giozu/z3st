"""Read-only axial elongation verification for the saved FE101 full_native state."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pyvista as pv
import yaml


REFERENCE = Path(__file__).resolve().parents[2] / "coupling/fe101_native_power/runs/full_native"
STEP = 20
TIME_H = 3500
COORD_ATOL_M = 1e-10


def line_trace(points, values, fixed_axis, fixed_value, bounds):
    """Extract a straight P1 trace on a single material in reference coordinates."""
    on_line = np.isclose(points[:, fixed_axis], fixed_value, rtol=0, atol=COORD_ATOL_M)
    coord = points[on_line, 1 - fixed_axis]
    order = np.argsort(coord)
    coord = coord[order]
    if (len(coord) < 2 or np.any(np.diff(coord) <= COORD_ATOL_M)
            or not np.allclose(coord[[0, -1]], bounds, rtol=0, atol=COORD_ATOL_M)):
        raise ValueError(f"Incomplete or ambiguous trace at coordinate {fixed_value} m")
    return coord, values[on_line][order]


def section_mean(radius, uz):
    """Exact 2πr-weighted mean of a piecewise-linear displacement trace."""
    left, right = radius[:-1], radius[1:]
    width = right - left
    area = np.pi * width * (left + right)
    integral = np.pi / 3 * width * (
        (2 * left + right) * uz[:-1] + (left + 2 * right) * uz[1:]
    )
    return float(integral.sum() / area.sum())


def describe_section(points, uz, z, radial_bounds):
    radius, trace = line_trace(points, uz, 1, z, radial_bounds)
    return {
        "uz_mean_m": section_mean(radius, trace),
        "uz_min_m": float(trace.min()),
        "uz_max_m": float(trace.max()),
    }


def diagnose(reference):
    geometry_path = reference / "geometry.yaml"
    snapshot = reference / f"output/fields_{STEP:04d}.vtu"
    history = reference / "output/diagnostic_history.jsonl"
    geometry = yaml.safe_load(geometry_path.read_text())
    rows = [json.loads(line) for line in history.read_text().splitlines()]
    saved, = [row for row in rows if row["step"] == STEP and row["time_h"] == TIME_H]

    grid = pv.read(snapshot)
    # VTK_QUAD (9) and four-node VTK_LAGRANGE_QUADRILATERAL (70).
    if not np.all(np.isin(grid.celltypes, [9, 70])) or len(grid.cell_connectivity) != 4 * grid.n_cells:
        raise ValueError("This verification expects a four-node quadrilateral mesh")
    cells = grid.cell_connectivity.reshape(-1, 4)
    points = grid.points[:, :2]
    u = grid.point_data["Displacement"]
    temperature = grid.point_data["Temperature"]
    material_ids = grid.cell_data["MaterialID"]
    von_mises = grid.cell_data["VonMises (cells)"]
    pressure = grid.cell_data["ContactPressure"]
    if u.shape != points.shape or not all(
        np.isfinite(values).all() for values in (points, u, temperature, von_mises, pressure)
    ):
        raise ValueError("Invalid snapshot coordinates or fields")

    length = float(geometry["Lz"])
    if not np.isclose(length, 0.3556, rtol=0, atol=COORD_ATOL_M):
        raise ValueError("Expected the verified 355.6 mm active segment")
    axial_bounds = (0.0, length)
    result = {
        "step": STEP,
        "time_h": TIME_H,
        "active_length_m": length,
        "Tmax_K": float(temperature.max()),
        "materials": {},
        "source_sha256": {
            path.relative_to(reference).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (geometry_path, snapshot, history)
        },
    }
    surfaces = {}
    gap_faces = {}
    for number, material, gap_side in ((1, "fuel", 1), (2, "clad", 0)):
        in_material = material_ids == geometry["labels"][material]
        nodes = np.unique(cells[in_material])
        radial_bounds = (geometry[f"inner_radius_{number}"], geometry[f"outer_radius_{number}"])
        material_points = points[nodes]
        material_u = u[nodes]
        bottom, top = (
            describe_section(material_points, material_u[:, 1], z, radial_bounds)
            for z in axial_bounds
        )
        result["materials"][material] = {
            "bottom": bottom,
            "top": top,
            "delta_length_m": top["uz_mean_m"] - bottom["uz_mean_m"],
            "von_mises_cell_max_Pa": float(von_mises[in_material].max()),
            "radial_displacement_max_m": float(material_u[:, 0].max()),
        }
        gap_faces[material] = radial_bounds[gap_side]
        surfaces[material] = line_trace(
            material_points, material_u[:, 0], 0, gap_faces[material], axial_bounds
        )

    z_fuel, ur_fuel = surfaces["fuel"]
    z_clad, ur_clad = surfaces["clad"]
    # Both traces have verified bounds. Coalesce only numerical endpoint noise.
    z_fuel[[0, -1]] = axial_bounds
    z_clad[[0, -1]] = axial_bounds
    z = np.union1d(z_fuel, z_clad)
    initial_gap = gap_faces["clad"] - gap_faces["fuel"]
    gap = initial_gap + np.interp(z, z_clad, ur_clad) - np.interp(z, z_fuel, ur_fuel)
    result["gap"] = {
        "initial_m": initial_gap,
        "minimum_m": float(gap.min()),
        "mean_m": float(np.trapezoid(gap, z) / length),
        "maximum_m": float(gap.max()),
        "minimum_position_z_m": float(z[np.argmin(gap)]),
        "model_contact_pressure_Pa": float(saved["model_contact_pressure_Pa"]),
        "local_gap_closed": bool(np.any(gap <= 0)),
    }
    np.testing.assert_allclose(pressure, saved["model_contact_pressure_Pa"], rtol=1e-9, atol=1e-6)
    return result, saved


def verify(result, saved):
    """Check milestone values and independently replay existing field diagnostics."""
    fuel, clad = (result["materials"][name] for name in ("fuel", "clad"))
    gap = result["gap"]
    np.testing.assert_allclose(
        [fuel["delta_length_m"], clad["delta_length_m"], gap["minimum_m"]],
        np.array([377, 59, 110]) * 1e-6,
        rtol=0, atol=1e-6,
    )
    for metric, saved_key in (
        ("minimum_m", "gap_min_m"), ("mean_m", "gap_mean_m"), ("maximum_m", "gap_max_m"),
    ):
        np.testing.assert_allclose(gap[metric], saved[saved_key], rtol=0, atol=1e-9)
    np.testing.assert_allclose(result["Tmax_K"], saved["Tmax_K"], rtol=1e-9)
    np.testing.assert_allclose(
        fuel["radial_displacement_max_m"], saved["fuel_max_radial_displacement_m"], rtol=1e-9
    )
    for name in ("fuel", "clad"):
        np.testing.assert_allclose(
            result["materials"][name]["von_mises_cell_max_Pa"],
            saved[f"{name}_von_mises_max_Pa"], rtol=1e-9,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=REFERENCE, help="directory of full_native")
    args = parser.parse_args()
    result, saved = diagnose(args.reference)
    verify(result, saved)
    result["verification_passed"] = True
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
