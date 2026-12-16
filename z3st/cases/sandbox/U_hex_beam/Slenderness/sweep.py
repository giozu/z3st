#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Slenderness sweep L/D: beam_EB and beam_ET on a clamped - pinned beam
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Clamped (z = 0) - pinned (z = L) VP1 hexagonal beam under a temperature uniform along z and linear across the
section: only the reaction shear (no thermal shear, dk/dz = 0). beam_EB and beam_ET against closed_form for
several L/D.

Run from this folder: python3 sweep.py
Writes output/sweep.csv and output/sweep_LD.png.
"""

import os
import subprocess
import sys
import tempfile

import numpy as np


HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "beam"))   # the beam codes
import beam_common as common   # noqa: E402
import beam_EB as EB           # noqa: E402
import beam_ET as ET           # noqa: E402
LD = (2, 4, 8, 16, 32)   # slenderness L/D
TOL = 1e-8               # relative difference allowed between the reaction of a code and closed_form
NZ = 80                  # elements: w is cubic and theta quadratic here, both elements should be exact at any NZ
RAMP = (0.375, 0.625)   # ramp of VP1 in z/L: core 1.5-2.5 m on 4 m
TOL_RAMP = 1e-5          # relative difference allowed between the top deflection of a code and closed_form_ramp

def make_mesh(L, folder):
    """Write folder/mesh.msh, the mesh of the beam of length L (m) with NZ elements (gmsh on mesh.geo)."""
    subprocess.run(["gmsh", "-setnumber", "H", repr(float(L)), "-setnumber", "nz", str(NZ),
                    os.path.join(HERE, "mesh.geo"), "-1", "-o", os.path.join(folder, "mesh.msh")],
                   check=True, stdout=subprocess.DEVNULL)


def closed_form(L, EI, GAs, kappa):
    """Reaction at the pin of a clamped (z = 0) - pinned (z = L) beam with a uniform free curvature, no distributed load.

    L (m); EI bending stiffness (N m^2); GAs shear stiffness k_s G A (N), np.inf for Euler-Bernoulli;
    kappa free thermal curvature (1/m).
    Returns (R, Phi): R the magnitude of the transverse reaction (N), Phi = 12 EI / (GAs L^2) (-).
    """
    Phi= 12 * EI / (GAs * L**2) 
    R= (EI*3*kappa/(2*L))/(1 + Phi/4)
    return R, Phi


def solve_point(ld):
    """One slenderness: beam_EB and beam_ET on the beam of length L = ld * D, and their closed forms.

    Returns a dict: "LD" (-), "L" (m), "Phi" (-, of beam_ET), "R_EB" and "R_ET" (N) the reaction of each code,
    "R_EB_cf" and "R_ET_cf" (N) from closed_form with GAs = np.inf and with the GAs of beam_ET,
    "w_EB" and "w_ET" (m) the largest |w_y| of each code on its sample heights out["z_s"].
    Reaction of a code: |M_y(0)| / L, with M_y(0) = out["My_s"][0] (N m).
    For the closed forms, from the card c.mat and the section c.section (not from the section sums, so that the
    check is independent): EI = E I_xx (N m^2), GAs = ET.K_SHEAR E A / (2 (1 + nu)) (N),
    kappa = alpha dT / (2 R) (1/m), free bow toward +y if > 0, with R = c.section.a_m the mid-wall corner radius (m),
    not the outer D / 2 of geometry.yaml, and dT = T(y = -R) - T(y = +R) (K, hot minus cold side) from
    common.temperature(c), called as T((x, y, z)); any z, T is uniform along z.
    """
    c = common.load_case(HERE)
    L = ld * float(c.geo["D"])
    c.H, c.geo, c.stations = L, {**c.geo, "H": L}, {"bottom": 0.0, "top": L}
    with tempfile.TemporaryDirectory() as tmp:
        make_mesh(L, tmp)
        c.dir = tmp                      # the codes read mesh.msh from c.dir
        out_eb, out_et = EB.solve(c), ET.solve(c)

    EI = c.mat["E"] * c.section.I_xx  # N m^2
    G = c.mat["E"] / (2 * (1 + c.mat["nu"]))  # Pa
    GA_s = ET.K_SHEAR * G * c.section.A  # N
    T = common.temperature(c)
    R = c.section.a_m  # m
    kappa = c.mat["alpha"] * (float(T((0.0, -R, 0.0))) - float(T((0.0, R, 0.0)))) / (2 * R)  # 1/m
    R_EB_cf, Phi_EB_cf = closed_form(L, EI, np.inf, kappa)
    R_ET_cf, Phi_ET_cf = closed_form(L, EI, GA_s, kappa)
    return {
        "LD": ld,
        "L": L,
        "Phi": Phi_ET_cf,
        "R_EB": abs(out_eb["My_s"][0]) / L,
        "R_ET": abs(out_et["My_s"][0]) / L,
        "R_EB_cf": R_EB_cf,
        "R_ET_cf": R_ET_cf,
        "w_EB": np.abs(out_eb["w_y_s"]).max(),
        "w_ET": np.abs(out_et["w_y_s"]).max(),
    }


def limit_slenderness(ld, err, tol):
    """L/D below which the error err of Euler-Bernoulli exceeds tol.

    ld (-): slenderness values, increasing. err (-): |EB - ET| / ET at each ld, positive and decreasing.
    tol (-): error accepted, > 0.
    Linear interpolation of log(err) against log(ld) between the two points that bracket tol (exact for a power
    law, as Phi / 4). Returns the limit L/D (-), np.nan if tol is outside the range of err (no extrapolation).
    """
    
    ld, err = np.asarray(ld, dtype=float), np.asarray(err, dtype=float)
    if tol < err.min() or tol > err.max():
        return np.nan
    x = np.log(err)
    x=x[::-1] # np.interp requires x to be increasing, but log(err) is decreasing with log(ld)
    y = np.log(ld)
    y=y[::-1] # inverted as well, so that y stays paired with x
    ld_limitlog=np.interp(np.log(tol), x, y)
    ld_limit = np.exp(ld_limitlog)

    return ld_limit

def plot(rows, rows_t):
    """output/sweep_LD.png: error of Euler-Bernoulli against Timoshenko vs L/D (log-log), codes and closed forms:
    reaction shear (rows, R_EB / R_ET - 1, law Phi / 4) and thermal shear (rows_t, w_EB / w_ET - 1, law K / ((L/D)^2 - K)).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ld = np.array([r["LD"] for r in rows], dtype=float)
    diff = np.array([r["R_EB"] / r["R_ET"] - 1.0 for r in rows], dtype=float)
    x = np.geomspace(ld.min(), ld.max(), 200)
    law = float(rows[0]["Phi"]) / 4.0 * (rows[0]["LD"] / x) ** 2      # Phi = 12 EI / (GAs L^2): as 1 / L^2
    plt.rcParams["font.family"] = "serif"
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.loglog(x, 100 * law, "r--", label=r"reaction shear, closed form $\Phi/4 = 3EI/(GA_s L^2)$")
    ax.loglog(ld, 100 * diff, "ks", mfc="none", ms=8, label="reaction shear, beam_EB / beam_ET - 1")
    r0 = rows_t[0]
    K = r0["LD"] ** 2 * (r0["w_EB_cf"] - r0["w_ET_cf"]) / r0["w_EB_cf"]   # (-), err = K / ((L/D)^2 - K)
    ax.loglog(x, 100 * K / (x**2 - K), "b-.", label=r"thermal shear, closed form $K/((L/D)^2 - K)$")
    ax.loglog([r["LD"] for r in rows_t], [100 * r["err"] for r in rows_t], "bo", mfc="none", ms=8,
              label="thermal shear, top deflection, beam_EB / beam_ET - 1")
    for level in (1.0, 5.0):
        ax.axhline(level, color="0.55", lw=0.8, ls=":")
        ax.text(ld.max(), level, f"{level:.0f} %", ha="right", va="bottom", color="0.4")
    ax.set_xticks(ld, [f"{v:.0f}" for v in ld])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("slenderness L/D (-), D = outer diameter")
    ax.set_ylabel("Euler-Bernoulli above Timoshenko (%)")
    ax.set_title("Reaction shear (clamped - pinned) and thermal shear (VP1 ramp)", fontsize=10)
    ax.grid(True, color="0.9")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "output", "sweep_LD.png"), dpi=150)



def closed_form_ramp(L, c, dk):
    """Free cantilever (clamp at z = 0) with the VP1 curvature rescaled in L: k = 0 below the ramp, linear over
    RAMP (z/L), dk above. Top deflection error of Euler-Bernoulli relative to Timoshenko.

    L (m); c thermal-shear constant (m^2), gamma* = -c dk/dz; dk the jump of the free curvature over the ramp (1/m).
    Returns (err, w_EB): w_EB = int_0^L (L - z) k(z) dz (m), the top deflection with no shear;
    err = (w_EB - w_ET) / w_ET (-), with w_ET = w_EB - c dk (the shear shift, the same at every L).
    """
    
    # eta=z/L #in 0-1 
    a,b=RAMP
    h=b-a
    w_EB = L**2 *dk* ( h * (1-a) /2  - h**2 / 3 + (1-b)**2 / 2 ) #int[0,L]: k(z)(L − z)dz -> L(1 − ζ) and dz = L dζ, s=(eta-a)/(b-a) in 0-1
    w_ET = w_EB- c* dk
    err = (w_EB-w_ET) / w_ET
    return err, w_EB, w_ET

def solve_ramp(ld):
    """One slenderness of the thermal-shear sweep: the VP1 case (../VP1: clamp at the bottom, free top, VP1 card and
    temperature) rescaled to L = ld * D, solved with beam_EB and beam_ET, and its closed form.

    Returns a dict: "LD" (-), "L" (m), "w_EB" and "w_ET" (m) the top deflection w_y of each code,
    "err" (-) = w_EB / w_ET - 1 of the codes, "err_cf" (-) and "w_EB_cf" (m) from closed_form_ramp,
    "dtheta" (rad) = max |theta_y,ET - theta_y,EB| along z (expected ~ 0: the thermal shear leaves the rotation alone).
    """
    c = common.load_case(os.path.join(HERE, "..", "VP1"))
    C=ET.thermal_shear_c(c.section)  # m^2
    L=ld*float(c.geo["D"])
    c.H, c.geo, c.stations = L, {**c.geo, "H": L}, {"bottom": 0.0, "top": L}
    entry = c.bcs["thermal"][c.mat_name][0]      
    expr = entry["temperature"]                  
    assert expr.count("z") == 1, f"expected one z in: {expr}"
    entry["temperature"] = expr.replace("z", f"(z*4.0/{L!r})")
    T = common.temperature(c)
    with tempfile.TemporaryDirectory() as tmp:
            make_mesh(L, tmp)
            c.dir = tmp                      # the codes read mesh.msh from c.dir
            out_eb, out_et = EB.solve(c), ET.solve(c)
    R = c.section.a_m  # m
    dk = c.mat["alpha"] * (float(T((0.0, -R, L))) - float(T((0.0, R, L)))) / (2 * R)  # 1/m at L
    err_cf, w_EB_cf, w_ET_cf = closed_form_ramp(L, C, dk)    
    ramp_sol=dict()
    ramp_sol["LD"]=ld
    ramp_sol["L"]=L
    ramp_sol["w_EB"]=out_eb["w_y_s"][-1]
    ramp_sol["w_ET"]=out_et["w_y_s"][-1]
    ramp_sol["err"]=ramp_sol["w_EB"]/ramp_sol["w_ET"] - 1.0
    ramp_sol["err_cf"]=err_cf
    ramp_sol["w_EB_cf"]=w_EB_cf
    ramp_sol["w_ET_cf"]=w_ET_cf
    ramp_sol["dtheta"]=np.max(np.abs(out_et["theta_y_s"]-out_eb["theta_y_s"]))
    return ramp_sol

def main():
    """The sweep over LD: table, output/sweep.csv, figure; exit 1 if a code departs from closed_form by more than TOL."""
    rows = [solve_point(ld) for ld in LD]
    os.makedirs(os.path.join(HERE, "output"), exist_ok=True)
    cols = ("LD", "L", "Phi", "R_EB", "R_ET", "R_EB_cf", "R_ET_cf")       # (-, m, -, N, N, N, N)
    np.savetxt(os.path.join(HERE, "output", "sweep.csv"), [[float(r[k]) for k in cols] for r in rows],
               delimiter=",", header=",".join(cols), comments="", fmt="%.10g")
    ok = True
    print(f"{'L/D':>4} {'L (m)':>7} {'R_EB (N)':>10} {'R_ET (N)':>10} {'EB/ET-1':>9} {'Phi/4':>9} {'err EB':>8} {'err ET':>8}")
    
    for r in rows:
        err_eb, err_et = abs(r["R_EB"] / r["R_EB_cf"] - 1.0), abs(r["R_ET"] / r["R_ET_cf"] - 1.0)
        ok &= bool(max(err_eb, err_et) < TOL)
        print(f"{r['LD']:4d} {r['L']:7.3f} {r['R_EB']:10.2f} {r['R_ET']:10.2f} {r['R_EB'] / r['R_ET'] - 1.0:9.3%} "
              f"{float(r['Phi']) / 4.0:9.3%} {err_eb:8.1e} {err_et:8.1e}")
    print(f"{'PASS' if ok else 'FAIL'}: reaction of both codes against closed_form, relative tolerance {TOL:.0e}")
    
    ld=[r["LD"] for r in rows]
    err = [abs(r["R_EB"] / r["R_ET"] - 1.0) for r in rows]
    tol= [0.01,0.05] # 1% and 5%
    C=ld[0]**2 *err[0] # constant of the power law err = C / (L/D)^2
    for t in tol:
        limit = limit_slenderness(ld, err, t)
        if np.isnan(limit):
            print(f"tol {t:.0%}: no limit found in the range of L/D")
        else:
            print(f"tol {t:.0%}: limit slenderness L/D = {limit:.2f}")
        ld_cf=np.sqrt(C/t)
        if np.isclose(ld_cf, limit):
            print(f"tol {t:.0%}: exact slenderness L/D = {ld_cf:.2f}")

    rows_t= [solve_ramp(ld) for ld in LD]
    cols_t = ("LD", "L","w_EB","w_ET","err","err_cf","w_EB_cf","w_ET_cf","dtheta")       # (-, m, m, m, -, -, m, m, rad)

    np.savetxt(os.path.join(HERE, "output", "sweep_ramp.csv"), [[float(r[k]) for k in cols_t] for r in rows_t],
                   delimiter=",", header=",".join(cols_t), comments="", fmt="%.10g")
    ok_t = True
    for r in rows_t:
        ld, wEB, wET, err, err_cf, dtheta = r["LD"], r["w_EB"], r["w_ET"], r["err"], r["err_cf"], r["dtheta"]
        print(f"LD {ld:4d}: w_EB {wEB:.3e}, w_ET {wET:.3e}, err {err:.3%}, err_cf {err_cf:.3%}, dtheta {dtheta:.3e}")
        ok_t &= bool(abs(r["err"]/ r["err_cf"]-1) < TOL_RAMP and r["dtheta"] < 1e-6)
    print(f"{'PASS' if ok_t else 'FAIL'}: top deflection of both codes against closed_form_ramp, relative tolerance {TOL_RAMP:.0e}, and rotation difference < 1e-6 rad")

    ld=[r["LD"] for r in rows_t]
    err=[r["err"] for r in rows_t] # relative error of the top deflection of beam_EB against beam_ET
    r0= rows_t[0] # the first row, for the constant of the power law
    K= r0["LD"]**2*((r0["w_EB_cf"]-r0["w_ET_cf"])/r0["w_EB_cf"]) # constant of the law err = K / ((L/D)^2-K)
    tol_t= [0.01,0.05] # 1% and 5%

    for t in tol_t:
        limit = limit_slenderness(ld, err, t)
        if np.isnan(limit):
            print(f"tol {t:.0%}: no limit found in the range of L/D")
        else:
            print(f"tol {t:.0%}: limit slenderness L/D = {limit:.2f}")
        ld_cf = np.sqrt(K * (1 + 1/t))
        if np.isclose(ld_cf, limit, rtol=1e-3):
            print(f"tol {t:.0%}: exact slenderness L/D = {ld_cf:.2f}")
    
    
    plot(rows, rows_t)
    sys.exit(0 if ok_t & ok else 1)

if __name__ == "__main__":
    main()
