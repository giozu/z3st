# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Post-processing shared by the non-regression scripts of VP7A and its
subfolders (order2, V0_uniform, V1_linear_free, V1_linear_clamped).

bow():         section mean of u at every node level, projected on e (w) and normal to e (w_perp),
               and the bow of the section rotation, w_rot = int_0^z theta dz, theta = -d u_z/d eta
               (least-squares slope of u_z over the section)
check_bow():   w and w_rot against the beam reference (vp7a_reference.beam)
check_free():  uniform dose on a free duct, against the stress-free solution u = eps* x

Where kappa varies along z (the core), w = w_rot + int gamma dz carries the
eigenstrain shear term (thermal_shear_c in U_hex_beam/beam/beam_ET.py, c = 0.41 R^2, independent of G),
which the Euler beam reference leaves out: w - w_rot = -2.306e-3 m^2 kappa(z) in
VP7A and V1_linear_clamped, zero where kappa = 0. Inside the core w_rot is
compared with the beam; above it, w and w_rot coincide.
"""

import os

import matplotlib.pyplot as plt
import numpy as np

import vp7a_dose as vd
import vp7a_reference as vr
from z3st.utils.non_regression import error_metric, finish, load_yaml, metric, tracked
from z3st.utils.utils_extract_xdmf import extract_field_xdmf
from z3st.utils.writer import _von_mises


def load(case_dir):
    """Input, card and fields of a case: inp, mat, x (n, 3) (m), U (n, 3) (m), von Mises (n,) (Pa)."""
    inp = load_yaml(case_dir, "input.yaml")
    mat = load_yaml(case_dir, inp["materials"]["steel"])
    xdmf = os.path.join(case_dir, "output", f"{inp['output']['filename']}.xdmf")
    x, y, z, U = extract_field_xdmf(xdmf, field_name="Displacement", step_index=-1)
    _, _, _, S = extract_field_xdmf(xdmf, field_name="Stress", step_index=-1)
    return inp, mat, np.column_stack([x, y, z]), U, _von_mises(S.reshape(-1, 3, 3))


def bow(x, U):
    """Node levels z (m), section means w = u . e, w_perp, u_z (m), and w_rot (m)."""
    z_lev, inv = np.unique(np.round(x[:, 2], 9), return_inverse=True)
    n = np.bincount(inv)
    ux, uy, uz = (np.bincount(inv, weights=U[:, k]) / n for k in range(3))
    e = vd.E_DIR
    d_eta = x[:, 0] * e[0] + x[:, 1] * e[1]
    d_eta = d_eta - (np.bincount(inv, weights=d_eta) / n)[inv]
    theta = -np.bincount(inv, weights=d_eta * (U[:, 2] - uz[inv])) / np.bincount(inv, weights=d_eta**2)
    w_rot = np.concatenate([[0.0], np.cumsum(0.5 * (theta[1:] + theta[:-1]) * np.diff(z_lev))])
    return z_lev, ux * e[0] + uy * e[1], -ux * e[1] + uy * e[0], uz, w_rot


def check_bow(case_dir, stations, tolerance, title, free_base=False, rot_stations=None):
    """Bow along e against the beam reference: w at the stations {name: z (m)},
    w_rot at the rot_stations (inside the core).

    free_base: the base is not clamped (Clamp_z + rigid nullspace), so the
    translation of the base section is removed (w - w(0)); theta(0) = 0 by Clamp_z.
    """
    inp, mat, x, U, vm = load(case_dir)
    z_lev, w, w_perp, uz, w_rot = bow(x, U)
    if free_base:
        w, w_perp = w - w[0], w_perp - w_perp[0]
    ref = vr.beam(mat)
    errors = {}
    for key, zs in stations.items():
        num, r = np.interp(zs, z_lev, w), np.interp(zs, ref["z"], ref["w"])
        print(f"[INFO] w at {key:10s} (z = {zs:.2f} m): z3st = {num * 1e3:.5f} mm, beam = {r * 1e3:.5f} mm")
        errors[f"w_{key}"] = metric(num, r)
    for key, zs in (rot_stations or {}).items():
        num, r = np.interp(zs, z_lev, w_rot), np.interp(zs, ref["z"], ref["w"])
        print(f"[INFO] w_rot at {key:6s} (z = {zs:.2f} m): z3st = {num * 1e3:.5f} mm, beam = {r * 1e3:.5f} mm"
              f" (section mean w = {np.interp(zs, z_lev, w) * 1e3:.5f} mm)")
        errors[f"w_rot_{key}"] = metric(num, r)
    H = float(z_lev[-1])
    print(f"[INFO] w_perp at the top: {np.interp(H, z_lev, w_perp) * 1e3:.2e} mm (zero by symmetry)")
    print(f"[INFO] u_z at the top: z3st = {uz[-1] * 1e3:.5f} mm, beam = {ref['u_z'][-1] * 1e3:.5f} mm")
    print(f"[INFO] von Mises: max = {vm.max() * 1e-6:.3f} MPa, median = {np.median(vm) * 1e-6:.3f} MPa")
    errors["uz_top"] = metric(uz[-1], ref["u_z"][-1])
    errors["vonMises_max"] = tracked(vm.max())
    errors["vonMises_median"] = tracked(np.median(vm))

    plt.figure(figsize=(6, 7))
    plt.plot(w * 1e3, z_lev, "-", color="#0072B2", lw=2, label="z3st, section mean")
    plt.plot(w_rot * 1e3, z_lev, ":", color="#009E73", lw=2, label="z3st, integrated section rotation")
    plt.plot(ref["w"] * 1e3, ref["z"], "k--", lw=1, label="beam, section integral")
    plt.plot([np.interp(zs, ref["z"], ref["w"]) * 1e3 for zs in stations.values()], list(stations.values()),
             "o", color="#D55E00", label="stations")
    plt.axhspan(vd.Z_CORE_BOT, vd.Z_CORE_BOT + vd.L_CORE, color="0.9", label="core")
    plt.xlabel(r"w = u $\cdot$ e (mm)")
    plt.ylabel("z (m)")
    plt.title(title)
    plt.grid(True, ls="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(case_dir, "output", "bow.png"), dpi=150)
    plt.close()

    finish(errors, tolerance, os.path.join(case_dir, "output", "non-regression.json"), case_dir)


def check_free(case_dir, tolerance):
    """Uniform eps* on a free duct: u = eps* x + rigid motion, sigma = 0.

    flat-to-flat growth  dF = eps* F_out   (m), across the flats normal to x (corners on +-y)
    axial growth         u_z(H) = eps* H   (m), u_z = 0 on the base (Clamp_z)
    von Mises            0, checked as max(vm) / (E eps*) (-)
    """
    inp, mat, x, U, vm = load(case_dir)
    eps = float(vd.eps_star((0.0, 0.0, 0.0), mat))
    H = float(x[:, 2].max())
    tol_x = 1.0e-9
    east = np.abs(x[:, 0] - x[:, 0].max()) < tol_x     # outer flat at +x
    west = np.abs(x[:, 0] - x[:, 0].min()) < tol_x     # outer flat at -x
    dF = U[east, 0].mean() - U[west, 0].mean()
    F_out = x[east, 0].mean() - x[west, 0].mean()
    top = np.abs(x[:, 2] - H) < tol_x
    scale = float(mat["E"]) * eps
    print(f"[INFO] eps* = {eps:.6e} (S = {vd.swelling(float(mat['D0'])):.4f})")
    print(f"[INFO] flat-to-flat growth: z3st = {dF * 1e6:.4f} um, eps* F_out = {eps * F_out * 1e6:.4f} um")
    print(f"[INFO] axial growth: z3st = {U[top, 2].mean() * 1e3:.5f} mm, eps* H = {eps * H * 1e3:.5f} mm")
    print(f"[INFO] von Mises max = {vm.max():.3e} Pa, E eps* = {scale:.3e} Pa")
    errors = {
        "dF_flats": metric(dF, eps * F_out),
        "uz_top": metric(U[top, 2].mean(), eps * H),
        "vonMises_max": error_metric(vm.max() / scale),
    }
    finish(errors, tolerance, os.path.join(case_dir, "output", "non-regression.json"), case_dir)
