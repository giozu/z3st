"""Analyze local means, standard errors and paired axial contrasts from statepoints."""
import argparse
import csv
from pathlib import Path
import xml.etree.ElementTree as ET

import h5py
import numpy as np

from prepare import COARSE, NORMALIZER, ROOT, RUNS, read_json, reference, settings_from_statepoint, write_json


def tally(h, name):
    return next(t for t in h["tallies"].values()
                if isinstance(t, h5py.Group) and "name" in t and t["name"][()].decode() == name)


def moments(t):
    assert t["estimator"][()] == b"tracklength"
    n = int(t["n_realizations"][()])
    x = t["results"][:, 0, :]
    mean = x[:, 0] / n
    se = np.sqrt(np.maximum(x[:, 1] / n - mean**2, 0) / (n - 1))
    return mean, se


def coarse_tally(h, case, ids):
    t = tally(h, COARSE[case])
    tag, = t["filters"][:]
    f = h["tallies/filters"][f"filter {tag}"]
    assert f["type"][()] == (b"material" if case == "fe101" else b"cell")
    mapping = {int(value): i for i, value in enumerate(f["bins"][:])}
    indexes = [mapping[i] for i in ids]
    return tuple(a[indexes] for a in moments(t))


def fine_tally(h, coarse_ids, nr, nz, materials, case):
    t = tally(h, "B1 fine heating-local")
    mesh_tag, mat_tag = t["filters"][:]
    filters = h["tallies/filters"]
    assert filters[f"filter {mesh_tag}"]["type"][()] == b"mesh"
    mat = filters[f"filter {mat_tag}"]
    np.testing.assert_array_equal(mat["bins"][:], materials)
    mean, se = (x.reshape(2*nz, nr, len(materials)) for x in moments(t))
    if case == "fe101":
        order = {mid: i for i, mid in enumerate(materials)}
        owners = np.array([order[i] for i in coarse_ids]).reshape(nz, nr).repeat(2, axis=0)
        owner_mask = owners[:, :, None] == np.arange(len(materials))[None, None, :]
        off_owner = mean[~owner_mask]
        leakage = float(np.abs(off_owner).sum() / np.abs(mean[owner_mask]).sum())
        # Mesh tracking and CSG surfaces at shared edges can differ at roundoff.
        assert leakage < 1e-10
        return (mean[owner_mask], se[owner_mask]), leakage
    return (mean.ravel(), se.ravel()), 0.0


def entry(raw, norma, r, z, power_W):
    mean, se = (x.reshape(len(z)-1, len(r)-1) for x in raw)
    assert np.all(mean > 0) and np.all(se > 0) and np.isfinite(se).all()
    volume = np.pi * np.diff(z)[:, None] * np.diff(r*r)[None, :] * 1e-6
    watts = mean * power_W / norma[0]
    q = watts / volume
    err = 100 * se / mean
    i, j = np.unravel_index(q.argmax(), q.shape)
    stats = lambda a: [float(a.min()), float(a.mean()), float(a.max())]
    return {
        "r_edges_cm": r, "z_edges_cm": z, "mean_eV_per_source": mean, "se_eV_per_source": se,
        "error_percent": err, "error_min_mean_max_percent": stats(err),
        "error_p50_p90_p95_percent": np.percentile(err, [50, 90, 95]),
        "normalizer_mean_eV": norma[0], "normalizer_RSE_percent": 100 * norma[1] / norma[0],
        "volume_m3": volume, "watts": watts, "power_W": float(watts.sum()),
        "q_W_m3": q, "q_min_volmean_max_W_m3": [q.min(), watts.sum() / volume.sum(), q.max()],
        "axial_W": watts.sum(axis=1), "radial_W": watts.sum(axis=0),
        "q_peak_bin_1based_zr": [i+1, j+1], "q_peak_z_interval_mm": 10 * (z[i:i+2] - z[0]),
        "q_peak_r_interval_mm": 10 * r[j:j+2],
        "worst_bins": [{"z": i+1, "r": j+1, "error_percent": float(err[i, j])}
                       for i, j in [np.unravel_index(k, err.shape)
                                    for k in np.argsort(err, axis=None)[::-1][:5]]],
    }


def extract(case, option):
    ref = reference(case)
    folder = ROOT / RUNS[case] / option
    cfg = read_json(folder / "setup.json")
    r, z, zz = map(np.array, (ref["r"], ref["z"], cfg["z_fine_cm"]))
    nr, nz = len(r) - 1, len(z) - 1
    norm = lambda h: [float(a[0]) for a in moments(tally(h, NORMALIZER[case]))]
    sp = folder / f'statepoint.{cfg["batches"]}.h5'
    with h5py.File(ref["path"], "r") as a, h5py.File(sp, "r") as b:
        np.testing.assert_array_equal(b["n_particles"][()], cfg["particles"])
        np.testing.assert_array_equal(b["n_realizations"][()], cfg["active_batches"])
        archived = entry(coarse_tally(a, case, ref["ids"]), norm(a), r, z, ref["power_W"])
        paired_raw = coarse_tally(b, case, ref["ids"])
        fine_raw, boundary_residue = fine_tally(b, ref["ids"], nr, nz, cfg["b1_selected_materials"], case)
        coarse = entry(paired_raw, norm(b), r, z, ref["power_W"])
        fine = entry(fine_raw, norm(b), r, zz, ref["power_W"])
        keff = {"archived": a["k_combined"][:], "pilot": b["k_combined"][:]}
        runtime = {k: float(v[()]) for k, v in b["runtime"].items()}

    # The per-batch coarse tally is the sum of its two fine children.
    # This identity gives the child covariance from the three archived variances.
    means, errors = (x.reshape(nz, 2, nr) for x in fine_raw)
    parent_mean, parent_se = (x.reshape(nz, nr) for x in paired_raw)
    np.testing.assert_allclose(means.sum(axis=1), parent_mean, rtol=1e-9, atol=1e-13)
    np.testing.assert_allclose(np.asarray(fine["watts"]).reshape(nz, 2, nr).sum(axis=1),
                               coarse["watts"], rtol=1e-9, atol=1e-11)
    diff_var = 2 * (errors**2).sum(axis=1) - parent_se**2
    assert (diff_var > 0).all()
    contrast = (means[:, 1] - means[:, 0]) / np.sqrt(diff_var)
    shape_relative = (means[:, 1] - means[:, 0]) / (means.mean(axis=1))
    compare = {
        "paired_versus_archive_power_percent": 100 * (coarse["power_W"] / archived["power_W"] - 1),
        "paired_versus_archive_axial_max_bin_percent":
            float(100 * np.max(np.abs(coarse["axial_W"] / archived["axial_W"] - 1))),
        "paired_versus_archive_radial_max_bin_percent":
            float(100 * np.max(np.abs(coarse["radial_W"] / archived["radial_W"] - 1))),
        "paired_versus_archive_spatial_L1_fraction": float(np.abs(
            coarse["watts"]/coarse["power_W"] - archived["watts"]/archived["power_W"]).sum()),
        "child_difference_over_SE": contrast,
        "child_difference_relative_to_parent_mean": shape_relative,
        "child_pairs_abs_over_2SE": int((np.abs(contrast) > 2).sum()),
        "child_pairs_abs_over_3SE": int((np.abs(contrast) > 3).sum()),
        "histories_target_min_mean_max": (cfg["histories_active"] * (
            np.array(fine["error_min_mean_max_percent"]) / archived["error_min_mean_max_percent"])**2).tolist(),
        "keff": keff, "runtime_s": runtime, "boundary_off_owner_fraction": boundary_residue,
        "measured_wall_s": (read_json(folder / "timing.json")["wall_seconds"]
                            if (folder / "timing.json").is_file() else runtime["total"]),
    }
    out = ROOT / "results"
    payload = {"case": case, "config": cfg, "reference": archived, "paired_coarse": coarse,
               "fine": fine, "comparison": compare}
    write_json(out / f"{case}_{option}.json", payload)
    with (out / f"{case}_{option}_bins.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(["source", "z_bin", "r_bin", "z_lower_mm", "z_upper_mm", "r_inner_mm",
                         "r_outer_mm", "W", "q_W_m3", "RSE_percent"])
        for name, result in (("archived", archived), ("paired_coarse", coarse), ("fine", fine)):
            zz = 10 * (result["z_edges_cm"] - z[0])
            for i, j in np.ndindex(result["watts"].shape):
                writer.writerow([name, i+1, j+1, zz[i], zz[i+1], 10*r[j], 10*r[j+1],
                                 result["watts"][i, j], result["q_W_m3"][i, j], result["error_percent"][i, j]])
    return payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=RUNS)
    parser.add_argument("option", choices=("A", "B"))
    args = parser.parse_args()
    payload = extract(args.case, args.option)
    for name in ("reference", "paired_coarse", "fine"):
        entry_data = payload[name]
        print(name, entry_data["power_W"], entry_data["error_min_mean_max_percent"])
    print({k: v for k, v in payload["comparison"].items() if np.ndim(v) == 0})
