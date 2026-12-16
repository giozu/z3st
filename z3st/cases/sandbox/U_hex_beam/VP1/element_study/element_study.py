#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# element_study: Timoshenko P2/P2 and P3/P2 against the Euler-Bernoulli limit, k_s and mesh sweep
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
IAEA VP1, constant card. The shear angle of the free thermal bow is zero, so the Timoshenko beam must
approach the Euler-Bernoulli one as GA = K_SHEAR G A grows. For each nz (elements on 4 m), element
(degree of w / degree of theta, u_z: P2/P2 = beam_ET, P3/P2 = beam_ET_P3) and K_SHEAR (-) the bows
w_y(2.5), w_y(3.0), w_y(4.0 m) (mm) are compared with beam_EB (cubic Hermite, same mesh) as the gap in um.
The closed form of VP1 (1.000, 3.250, 12.250 mm) is printed as a second reference.

Meshes: gmsh of ../mesh.geo with nz = 8 k so that every station is a node. Each nz runs in a temporary
copy of the case files; VP1/ is not modified. Writes output/element_study.json.
Run: python element_study.py   (python of the z3st env, gmsh on PATH)
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
VP1 = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(os.path.dirname(VP1), "beam"))   # beam_EB, beam_ET
sys.path.insert(0, HERE)
import beam_EB as EB                 # noqa: E402
import beam_ET as ET                 # noqa: E402
import beam_ET_P3 as P3              # noqa: E402

NZ = (8, 16, 32, 64, 80, 160)
KS = (0.5, 5.0, 50.0, 500.0, 5000.0)
ELEMENTS = {"P2/P2": (2, 2), "P3/P2": (3, 2)}
STATIONS = {"w2.5": 2.5, "w3.0": 3.0, "w4.0": 4.0}
CLOSED = {"w2.5": 1.0, "w3.0": 3.25, "w4.0": 12.25}   # mm, alpha dT / D = 6e-3 1/m


def case_dir(nz, tmp):
    """Copy of the VP1 case files with nz elements and the mesh made by gmsh (card path made absolute)."""
    d = os.path.join(tmp, "nz%d" % nz)
    os.makedirs(d)
    for f in ("geometry.yaml", "boundary_conditions.yaml", "input.yaml"):
        shutil.copy(os.path.join(VP1, f), d)
    g = yaml.safe_load(open(os.path.join(d, "geometry.yaml")))
    g["nz"] = nz
    yaml.safe_dump(g, open(os.path.join(d, "geometry.yaml"), "w"))
    i = yaml.safe_load(open(os.path.join(d, "input.yaml")))
    i["materials"]["steel"] = os.path.normpath(os.path.join(VP1, i["materials"]["steel"]))
    yaml.safe_dump(i, open(os.path.join(d, "input.yaml"), "w"))
    subprocess.run(["gmsh", "-setnumber", "H", str(g["H"]), "-setnumber", "nz", str(nz), os.path.join(VP1, "mesh.geo"),
                    "-1", "-o", os.path.join(d, "mesh.msh")], check=True, capture_output=True)
    return d


def bows(out):
    zs = out["z_s"]
    return {k: float(out["w_y_s"][int(np.argmin(np.abs(zs - z)))]) * 1e3 for k, z in STATIONS.items()}   # mm


res = {}
tmp = tempfile.mkdtemp(prefix="element_study_")
for nz in NZ:
    d = case_dir(nz, tmp)
    ref = bows(EB.solve(ET.load_case(d)))
    res[nz] = {"EB": ref}
    for name, (dw, dth) in ELEMENTS.items():
        P3.DEG_W, P3.DEG_TH = dw, dth
        for ks in KS:
            P3.K_SHEAR = ks
            res[nz][f"{name} ks={ks:g}"] = bows(P3.solve(P3.load_case(d)))
shutil.rmtree(tmp)

print("gap = (beam_ET element - beam_EB) in um at the same mesh; bows in mm, closed form 1.000, 3.250, 12.250")
for nz in NZ:
    r = res[nz]
    print("== nz = %d (h = %.4f m)   beam_EB: %s | EB - closed form (um): %s" % (
        nz, 4.0 / nz, " ".join("%.6f" % r["EB"][k] for k in STATIONS),
        " ".join("%.3f" % ((r["EB"][k] - CLOSED[k]) * 1e3) for k in STATIONS)))
    print("   %-14s %s" % ("element, k_s", " ".join("%12s" % ("gap " + k) for k in STATIONS)))
    for key, v in r.items():
        if key != "EB":
            print("   %-14s %s" % (key, " ".join("%12.4f" % ((v[k] - r["EB"][k]) * 1e3) for k in STATIONS)))
os.makedirs(os.path.join(HERE, "output"), exist_ok=True)
json.dump(res, open(os.path.join(HERE, "output", "element_study.json"), "w"), indent=1)
