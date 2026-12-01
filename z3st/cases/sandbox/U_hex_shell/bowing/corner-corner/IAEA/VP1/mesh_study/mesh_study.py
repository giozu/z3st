# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
IAEA VP1, Q1 mesh study: bow at the stations and largest von Mises at the kinks of T for each run,
and the URP bow extrapolated to zero element size, one direction at a time (Richardson):

    h_z: nz and 2 nz, order 2 assumed           w0 = w(2 nz) + (w(2 nz) - w(nz)) / 3
    n_f: three levels 8, 16, 32 at w0(h_z)       p = log2(d1 / d2), w_inf = w(32) - d2 / (2^p - 1)
    n_t: levels 1, 2, 3, order 2 assumed         w_inf = w(3) - 0.8 (w(2) - w(3))

with d1, d2 the differences between successive levels. The n_t correction w_inf - w(n_t = 1) is added
to the limit in h_z and n_f. Bow from hex_compute.analyse (mean u of the node plane along the bowing
direction, clamped base), the same as the stored summaries.

Usage: python3 mesh_study.py RUN_DIR [...]; each RUN_DIR holds geometry.yaml and
output/vp1_const_fields_3d.xdmf. Writes results/bowing_corner-corner_IAEA_VP1/mesh_study/summary.json.
"""
import json
import os
import sys

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
SHELL = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))   # U_hex_shell
sys.path.insert(0, os.path.join(SHELL, "post-utils"))
import hex_compute as hc  # noqa: E402

STATIONS = (2.5, 3.0, 4.0)   # core top, LRP, URP (m)
KINKS = (1.5, 2.5)           # core entry and exit (m)


def read_run(d):
    """nf, nt, nz, bow at the stations (mm) and largest von Mises within 20 mm of the kinks (MPa)."""
    with open(os.path.join(d, "geometry.yaml")) as fh:
        geo = yaml.safe_load(fh)
    data = hc.load_z3st(os.path.join(d, "output", "vp1_const_fields_3d.xdmf"))
    res = hc.analyse(data, support="clamped")
    w = np.interp(STATIONS, res["z_nodes"], res["w"]) * 1e3
    zc = data["X"][data["cells"]].mean(axis=1)[:, 2]
    vm = max(res["vm"][np.abs(zc - k) < 0.02].max() for k in KINKS) * 1e-6
    return {"nf": geo["nf"], "nt": geo["nt"], "nz": geo["nz"], "h_z_mm": 1e3 * geo["H"] / geo["nz"],
            "bow_mm": dict(zip(("core_top", "LRP", "URP"), map(float, w))), "vm_kinks_MPa": float(vm)}


def main(dirs):
    runs = [read_run(d) for d in dirs]
    urp = {(r["nf"], r["nt"], r["nz"]): r["bow_mm"]["URP"] for r in runs}
    hz = {nf: urp[(nf, 1, 800)] + (urp[(nf, 1, 800)] - urp[(nf, 1, 400)]) / 3.0 for nf in (8, 16, 32)}
    d1, d2 = hz[8] - hz[16], hz[16] - hz[32]
    p_f = float(np.log2(d1 / d2))
    w_hz_nf = hz[32] - d2 / (2.0**p_f - 1.0)
    w_nt = urp[(16, 3, 800)] - 0.8 * (urp[(16, 2, 800)] - urp[(16, 3, 800)])
    extra = {"URP_hz_to_0_mm": hz, "order_nf": p_f, "URP_hz_nf_limit_mm": w_hz_nf,
             "nt_correction_um": 1e3 * (w_nt - urp[(16, 1, 800)]),
             "URP_continuum_mm": w_hz_nf + (w_nt - urp[(16, 1, 800)])}
    out = os.path.join(SHELL, "results", "bowing_corner-corner_IAEA_VP1", "mesh_study")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "summary.json"), "w") as fh:
        json.dump({"runs": runs, "extrapolation": extra}, fh, indent=2)
    for r in runs:
        b = r["bow_mm"]
        print(f"nf {r['nf']:2d} nt {r['nt']} h_z {r['h_z_mm']:4.1f} mm: {b['core_top']:.6f} {b['LRP']:.6f} "
              f"{b['URP']:.6f} mm, von Mises at the kinks {r['vm_kinks_MPa']:.2f} MPa")
    print(f"order in n_f {p_f:.2f}; URP limit h_z, n_f {w_hz_nf:.6f} mm; n_t correction "
          f"{extra['nt_correction_um']:+.2f} um; continuum {extra['URP_continuum_mm']:.6f} mm")


if __name__ == "__main__":
    main(sys.argv[1:])
