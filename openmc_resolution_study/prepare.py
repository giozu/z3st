"""Prepare and launch only axial-tally pilots against archived OpenMC states."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import h5py
import numpy as np
import openmc
from openmc.deplete import Results

STUDY = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("OPENMC_STUDY_WORK", STUDY)).resolve()
NEUTRONICS = STUDY.parent / "z3st/cases/verification/neutronics"
DEPLETION = NEUTRONICS / "fe101_10x10_depletion/preparation/high_statistics_40000_40_15"
FE101 = DEPLETION / "run_3500h_ED"
FE103 = NEUTRONICS / "fe_position_screening_2013/production_run"
RUNS = {"fe101": "fe101_10x20", "fe103": "fe103_3x20"}
COARSE = {"fe101": "FE101 B1 domain energy deposition", "fe103": "fuel local heating"}
NORMALIZER = {"fe101": "factor-for-normalization", "fe103": "system heating"}


def read_json(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=lambda a: a.tolist()) + "\n")


def reference(case):
    if case == "fe101":
        audit = read_json(DEPLETION / "prepared_inputs/preparation_audit.json")
        id_by_ix = {(row["radial_index"] - 1, row["axial_index"] - 1): row["material_id"]
                    for row in audit["domains"]}
        ids = [id_by_ix[r, z] for z in range(10) for r in range(10)]
        return dict(r=audit["radial_edges_cm"], z=audit["axial_edges_cm"], xy=audit["B1_origin_cm"][:2],
                    ids=ids, xs=os.environ.get("OPENMC_CROSS_SECTIONS", audit["cross_sections"]), path=FE101 / "openmc_simulation_n20.h5",
                    threads=None, power_W=audit["power_W"], serial="FE101 B1 1965, 3500 h")
    manifest = read_json(FE103 / "manifest.json")
    row, = [item for item in manifest["positions"] if item["position"] == "B1"]
    assert row["family"] == "FE103" and str(row["serial"]) == "10901"
    xml = ET.parse(FE103 / "model.xml")
    xy = [float(x) for x in xml.find(f".//cell[@id='{row['pin_cell_id']}']").get("translation").split()]
    assert xy[2] == 0
    xs = os.environ.get("OPENMC_CROSS_SECTIONS", xml.find("materials/cross_sections").text)
    assert sha(Path(xs)) == manifest["xs_xml_sha256"]
    assert sha(FE103 / "model.xml") == manifest["model_xml_sha256"]
    return dict(r=np.sqrt(row["r_squared_edges_cm2"]).tolist(), z=row["z_edges_cm"], xy=xy[:2],
                ids=row["local_cell_ids"], xs=xs, path=FE103 / "statepoint.400.h5", threads=8,
                power_W=manifest["power_W"], serial="FE103 B1 2013, seriale 10901", material=row["material_id"])


def settings_from_statepoint(path):
    with h5py.File(path, "r") as f:
        return dict(particles=int(f["n_particles"][()]), active=int(f["n_batches"][()] - f["n_inactive"][()]),
                    inactive=int(f["n_inactive"][()]), archived_seconds=float(f["runtime/total"][()]))


def midpoint_edges(edges):
    result = np.empty(2 * len(edges) - 1)
    result[::2] = edges
    result[1::2] = (result[:-2:2] + result[2::2]) / 2
    return result


def frozen_fe101(path_xs):
    materials = openmc.Materials.from_xml(FE101 / "materials.xml")
    geometry = openmc.Geometry.from_xml(FE101 / "geometry.xml", materials=materials)
    settings = openmc.Settings.from_xml(FE101 / "settings.xml")
    tallies = openmc.Tallies.from_xml(FE101 / "tallies.xml")
    result = Results(next(FE101.glob("depletion_results_*.h5")))[-1]
    assert np.isclose(result.time[-1], 3500 * 3600, rtol=0, atol=1e-8)
    available = {nuc for row in openmc.data.DataLibrary.from_xml(path_xs).libraries
                 if row["type"] == "neutron" for nuc in row["materials"]}
    material_by_id = {str(m.id): m for m in materials}
    assert {str(m.id) for m in materials if m.depletable} == set(result.index_mat)
    restored = {}
    for mid, index in result.index_mat.items():
        m = material_by_id[mid]
        assert np.isclose(m.volume, result.volume[mid], rtol=1e-13)
        densities = [(nuc, 1e-24 * result.data[index, ni] / m.volume)
                     for nuc, ni in result.index_nuc.items()
                     if nuc in available and result.data[index, ni] > 0]
        for nuc in m.get_nuclides():
            m.remove_nuclide(nuc)
        for nuc, density in densities:
            m.add_nuclide(nuc, density)
        m.set_density("sum")
        actual = m.get_nuclide_atom_densities()
        np.testing.assert_allclose([actual[nuc] for nuc, _ in densities],
                                   [density for _, density in densities], rtol=1e-13)
        restored[mid] = len(densities)
    materials.cross_sections = path_xs
    return openmc.Model(geometry=geometry, materials=materials, settings=settings, tallies=tallies), restored


def prepare(case, option):
    ref = reference(case)
    setup = settings_from_statepoint(ref["path"])
    folder = ROOT / RUNS[case] / option
    folder.mkdir(parents=True, exist_ok=False)
    if case == "fe101":
        model, restored = frozen_fe101(ref["xs"])
        assert set(map(int, restored)) == set(ref["ids"])
    else:
        model = openmc.Model.from_model_xml(FE103 / "model.xml")
        model.materials.cross_sections = ref["xs"]
        restored = None
    r, z = np.asarray(ref["r"]), np.asarray(ref["z"])
    nr, nz = len(r) - 1, len(z) - 1
    assert (nr, nz) == ((10, 10) if case == "fe101" else (3, 10))
    fine_z = midpoint_edges(z)
    origin = (*ref["xy"], 0.0)
    mesh = openmc.CylindricalMesh(r_grid=r, z_grid=fine_z, origin=origin, name="B1 axial refinement")
    assert tuple(mesh.dimension) == (nr, 1, 2 * nz)
    fine = openmc.Tally(name="B1 fine heating-local")
    mats = ref["ids"] if case == "fe101" else [ref["material"]]
    fine.filters = [openmc.MeshFilter(mesh), openmc.MaterialFilter(mats)]
    fine.estimator = "tracklength"
    fine.scores = ["heating-local"]
    model.tallies.append(fine)
    active = setup["active"] * (2 if option == "B" else 1)
    assert model.settings.particles == setup["particles"] and model.settings.inactive == setup["inactive"]
    model.settings.batches = setup["inactive"] + active
    model.settings.statepoint = {"batches": [model.settings.batches]}
    model.export_to_model_xml(folder / "model.xml")
    expected = Path(ref["xs"])
    assert expected.is_file()
    write_json(folder / "setup.json", {
        **setup, "case": case, "option": option, "r_cm": r, "z_reference_cm": z, "z_fine_cm": fine_z,
        "origin_xy_cm": list(origin[:2]), "b1_selected_materials": mats, "coarse_filter_ids_zr": ref["ids"],
        "active_batches": active, "batches": model.settings.batches, "threads": 8,
        "histories_active": active * setup["particles"], "histories_total": model.settings.batches * setup["particles"],
        "normalization_W": ref["power_W"], "reference_statepoint": str(ref["path"]),
        "reference_statepoint_sha256": sha(ref["path"]), "xs_sha256": sha(expected),
        "reconstructed_final_material_nuclide_counts": restored, "seed": model.settings.seed,
        "model_sha256": sha(folder / "model.xml"),
    })
    return folder


def run(folder):
    config = read_json(folder / "setup.json")
    binary = Path(sys.executable).with_name("openmc")
    start = time.monotonic()
    with (folder / "transport.log").open("x") as log:
        proc = subprocess.run([str(binary), "-s", str(config["threads"])],
                              cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                              env={**os.environ, "UCX_TLS": "self"}, check=False)
    write_json(folder / "timing.json", {"wall_seconds": time.monotonic() - start, "returncode": proc.returncode})
    proc.check_returncode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=RUNS)
    parser.add_argument("option", choices=("A", "B"))
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    folder = prepare(args.case, args.option)
    if not args.prepare_only:
        run(folder)
