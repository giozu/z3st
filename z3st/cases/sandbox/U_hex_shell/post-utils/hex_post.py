#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Common post-processing of the U_hex_shell subfolders (2d, 3d, IAEA_VP1,
T_asymmetries, ...), read only from a z3st XDMF/HDF5 output.

Usage::

    python hex_post.py <subfolder> [<subfolder> ...]

Each subfolder carries a ``post.yaml`` (paths relative to the subfolder)::

    fields: output/fields_3d.xdmf      # z3st output
    material: ../15_15Ti_local.yaml    # E, nu, alpha, T_ref (and k for 'radial'); 'vp1' also E(T) + eigenstrain hooks
    temperature: field                 # field | module.func, f(x) with x = (x, y, z)
    support: free                      # clamped (bottom fixed) | free
    closed_form: none                  # none | radial | vp1:<module> | vp2:<module> (<module> may be a path, ../vp1_temperature)
    boundary_conditions: ../boundary_conditions.yaml   # 'radial' only: q and T_o
    stations_z: [0.25, 0.5, 0.75, 1.0] # heights of the tables (m), optional
    along_s_z: {inlet core: 1.5, tip: 4.0}  # heights of the along-s figures (m), optional
    title: IAEA VP1 ...                # description shown in every figure (optional, default: the folder name)
    corners: true                      # IAEA VP1 / VP2: figure of the hot and cold corner (hex_corners.py), optional
    along_y: true                      # IAEA VP2: stress and strain against the global y (hex_along_y.py), optional
    curvature: rotation                # rotation | gauss: u'' of the axis, from the nodal u (optional;
                                       # read by run_case, other callers of analyse use the default)

Every figure goes to ``results/`` next to this file, named
``<subfolder>_<figure>.png`` and titled with the subfolder name. The first
two follow the IAEA VP1 page of the INL Virtual Test Bed (hex_duct_linear):

  vtb_temperature_bowing  3D view: temperature, and the deformed duct
                          (magnified) coloured by the displacement along the
                          bowing direction
  vtb_bowing              bowing displacement (x) against the axial position
                          (y): FEM as lines, closed form as circles, and a
                          table at the stations
  curvature               curvature against the axial position, same layout
  displacement_z          section-mean displacement along z
  stress_z                max von Mises and max |sigma_ss| of each section
  along_s_<tag>           von Mises, hoop sigma_ss, strains and u_n along the
                          perimeter, with the vertices marked and the closed
                          forms (equivalent cylinder, hexagon) where they exist,
                          at the max von Mises and at mid-height
  along_s_<group>         with ``along_s_z`` instead: stress (sigma_ss, von
                          Mises), strain_sz (eps_ss, eps_zz), normal (eps_nn,
                          u_n), one row per height and a recap row with the
                          heights overlaid
  max_stress              table: magnitude and position of the max stresses

Closed forms (``closed_form``), never fitted to the FEM:

  radial  through-wall gradient (inner flux q, outer T_o, linear k(T)).
          No bow by the D6 symmetry (kappa = w = 0, shown as a table).
          Along s: thick cylinder of the same perimeter and thickness
          (Timoshenko; plane strain in 2d, free ends in 3d, far from the
          ends), and the slab sigma_ss in the middle half of each flat.
  vp1     T linear across the section, T1 / T2 the cold / hot corner
          temperatures of <module>: kappa = alpha (T2 - T1) / D towards the
          cold corner, w from u = u' = 0 at the clamp, u_z from the section
          mean temperature. Where T is linear in (x, y, z) the free solution
          is stress-free with u = alpha [theta x - |x|^2 grad T / 2], valid
          away from the clamp, for the hexagon and the cylinder alike.
          With a T-dependent card (E(T) hook, eigenstrain hook in place of
          alpha): kappa and u_z from the plane-section fit of eps_th(T) on
          the mid-wall line, weighted by E(T) ds; FEM only along s.
  vp2     vp1 times the section factor C = 4/3 of the VP2 temperature
          (T1 on the cold half, T2 on the hot half); FEM only along s.
  none    FEM only, said so in the figure.

With several runs, each run is compared with its own closed form.

Curvature of the axis (``curvature``), both from the nodal displacements:

  rotation  plane fit of u_z on every plane of nodes (section rotation),
            u'' = -d(rotation)/dz between consecutive planes (default)
  gauss     eps_zz = du_z/dz at the 2x2x2 Gauss points, u'' = -I^-1 int
            eps_zz (dx, dy) dA with the same points for I

The DG0 strain of the output is not used: constant in a cell, it misses the
inertia of the cell itself and gives a curvature low by about I_cell / I.

Local frame of a flat: xi through the wall (0 at mid-wall, outward), s along
the flat. The perimeter coordinate p runs at mid-wall from the first vertex,
counter-clockwise, flat after flat.
"""

import os
import sys

import matplotlib
import yaml

import hex_along_y  # noqa: E402
import hex_corners  # noqa: E402
from hex_compute import CURVATURE, RESULTS, analyse, closed_form, frame, load_material, load_z3st  # noqa: E402
from hex_plot import save_all  # noqa: E402


def run_case(case_dir):
    case_dir = os.path.abspath(case_dir)
    with open(os.path.join(case_dir, "post.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    path = lambda p: os.path.normpath(os.path.join(case_dir, p))
    xdmf = path(cfg["fields"])
    case = os.path.basename(case_dir)
    if not os.path.isfile(os.path.splitext(xdmf)[0] + ".h5"):
        print(f"[SKIP] {case}: no {os.path.relpath(xdmf, case_dir)} (run the case first)")
        return None
    d = load_z3st(xdmf, temperature=cfg.get("temperature", "field"), case_dir=case_dir)
    if d["T"] is None:
        sys.exit(f"{case}: no Temperature in {xdmf}; set 'temperature: module.func' in post.yaml")
    mat = load_material(path(cfg["material"]))
    cf = closed_form(cfg, mat, case_dir, frame(d))
    res = analyse(d, cfg.get("support", "free"), cf, cfg.get("curvature", CURVATURE[0]))
    save_all([("z3st", res)], RESULTS, f"{case}_", cfg.get("title", case), cfg.get("stations_z"), levels=cfg.get("along_s_z"))
    if cfg.get("corners"):     # IAEA VP1 / VP2: hot and cold corner along z (hex_corners.py)
        hex_corners.run(case_dir)
    if cfg.get("along_y"):     # IAEA VP2: stress and strain against the global y (hex_along_y.py)
        hex_along_y.run(case_dir)
    return res


if __name__ == "__main__":
    matplotlib.use("Agg")   # headless when run as a script; imported, the caller keeps its backend
    if len(sys.argv) < 2:
        sys.exit("usage: python hex_post.py <subfolder> [<subfolder> ...]")
    for c in sys.argv[1:]:
        run_case(c)
