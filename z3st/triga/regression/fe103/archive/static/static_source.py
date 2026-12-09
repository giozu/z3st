"""Read the archived FE103 B1 screening snapshot and project deposited watts."""

import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from z3st.coupling.openmc.conservative_transfer import cylindrical_volumes


SCREENING = Path(__file__).resolve().parents[4] / "verification/neutronics/fe_position_screening_2013/production_run"
ORIGIN_CM = 8.81


def read_source():
    manifest = SCREENING / "manifest.json"
    statepoint = SCREENING / "statepoint.400.h5"
    data = json.loads(manifest.read_text())
    row, = [item for item in data["positions"] if item["position"] == "B1"]
    if str(row["serial"]) != "10901" or row["family"] != "FE103" or data["power_W"] != 250000:
        raise ValueError("Unexpected pin or normalization in source manifest")
    r = np.sqrt(row["r_squared_edges_cm2"])
    z = np.asarray(row["z_edges_cm"])
    if (len(r), len(z)) != (4, 11) or len(row["local_cell_ids"]) != 30:
        raise ValueError("Incomplete 3×10 partition")
    np.testing.assert_allclose(r[[0, -1]], [0.285, 1.82], rtol=0, atol=1e-12)
    np.testing.assert_allclose(z[[0, -1]], [ORIGIN_CM, 46.91], rtol=0, atol=1e-12)
    bounds = np.array([(lo, hi, a, b) for a, b in zip(z[:-1], z[1:])
                       for lo, hi in zip(r[:-1], r[1:])])
    bounds[:, 2:] -= ORIGIN_CM
    bounds /= 100
    with h5py.File(statepoint, "r") as stream:
        tallies = stream["tallies"]
        named = {t["name"][()].decode(): t for t in tallies.values()
                 if isinstance(t, h5py.Group) and "name" in t}
        local, system, whole = (named[k] for k in ("fuel local heating", "system heating", "fuel integrated"))
        if int(stream["current_batch"][()]) != data["batches"]:
            raise ValueError("Statepoint batch differs from manifest")
        for t in (local, system):
            np.testing.assert_array_equal(t["score_bins"][:], [b"heating-local"])
        if int(system["n_filters"][()]) != 0:
            raise ValueError("System normalizer is not unfiltered")

        def filter_rows(tally, expected_type, keys):
            filter_id, = tally["filters"][:]
            group = tallies["filters"][f"filter {filter_id}"]
            assert group["type"][()].decode() == expected_type
            ids = group["bins"][:]
            return [int(np.flatnonzero(ids == wanted).item()) for wanted in keys]

        ids = filter_rows(local, "cell", row["local_cell_ids"])
        pin, = filter_rows(whole, "material", [row["material_id"]])
        n = int(local["n_realizations"][()])
        samples = local["results"][:][ids, 0, :]
        mean = samples[:, 0] / n
        if n <= 1 or np.any(mean <= 0):
            raise ValueError("Invalid local heating statistics")
        rse = np.sqrt(np.maximum(samples[:, 1] / n - mean**2, 0) / (n - 1)) / mean
        norm = system["results"][0, 0, 0] / int(system["n_realizations"][()])
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("Invalid system heating normalizer")
        np.testing.assert_array_equal(whole["score_bins"][:], [b"heating-local", b"fission"])
        power = mean / norm * data["power_W"]
        pin_power = whole["results"][pin, 0, 0] / int(whole["n_realizations"][()]) / norm * data["power_W"]
    np.testing.assert_allclose(power.sum(), pin_power, rtol=1e-11)
    np.testing.assert_allclose(power.sum(), 4471.924345826773, rtol=1e-10)
    volume = cylindrical_volumes(bounds)
    np.testing.assert_allclose(volume.sum(), row["active_volume_cm3"] * 1e-6, rtol=1e-11)
    metadata = {
        "position": row["position"], "serial": row["serial"], "system_power_W": data["power_W"],
        "physical_source": "2013 static screening heating-local", "origin_cm": ORIGIN_CM,
        "shape_radial_axial": [3, 10], "bounds_m": bounds.tolist(),
        "cell_ids": row["local_cell_ids"], "deposited_power_W": power.tolist(),
        "relative_statistical_error": rse.tolist(),
        "statepoint_sha256": hashlib.sha256(statepoint.read_bytes()).hexdigest(),
        "manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest(),
    }
    return bounds, power, metadata


def project_power(source, power, destination):
    """Same cylindrical overlap measure as FE101, with only extensive watts."""
    ri = np.maximum(destination[:, None, 0], source[None, :, 0])
    ro = np.minimum(destination[:, None, 1], source[None, :, 1])
    zl = np.maximum(destination[:, None, 2], source[None, :, 2])
    zh = np.minimum(destination[:, None, 3], source[None, :, 3])
    overlap = np.pi * np.maximum(ro**2 - ri**2, 0) * np.maximum(zh - zl, 0)
    source_volume, dest_volume = cylindrical_volumes(source), cylindrical_volumes(destination)
    coverage = overlap.sum(axis=0) / source_volume
    np.testing.assert_allclose(coverage, 1, rtol=1e-10)
    np.testing.assert_allclose(overlap.sum(axis=1), dest_volume, rtol=1e-10)
    q = (overlap / source_volume) @ power / dest_volume
    np.testing.assert_allclose(q @ dest_volume, power.sum(), rtol=1e-11)
    return q, float(np.max(np.abs(coverage - 1)))
