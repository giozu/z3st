# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
IAEA VP1 / VP2 benchmark layer, shared by VP1/vp1_benchmark.py and VP2/vp2_benchmark.py
(which hold the case data, SOURCES and NOTES, and the case figures):

  1. published results of the CRP (IWGFR/75 and /76): participants' bow, linear theory,
     values declared by the IAEA (section "IWGFR data");
  2. comparison of a z3st run with the published values, with the helpers of the tables
     and figures (section "comparison with a benchmark");
  3. z3st against every reference of the CRP, with the differences in % and the IAEA
     declared values (section "tables against the codes"); ``python iwgfr_benchmark.py [VP1] [VP2]``
     writes ``U_hex_shell/results/IAEA_<case>_vs_codes.{png,csv}``.

IWGFR data. Sources:
  * IWGFR/75 (Part I): Data Table DT1BOW (Y of every participant at core
    top, LRP and URP), Analysis Table AT1BOW (URP average, spread, theory),
    AT1LEN / DT1LEN (axial expansion, theory from the average temperature);
  * IWGFR/76 (Part II): the participant papers (page in ``page``), used
    where DT1BOW is not legible and for the sensitivity studies.

IAEA definitions (IWGFR/75, paras 17-19): spread = (max - min) / average and
accuracy = (code - average) / average, both in %. AVERAGE(10) leaves out
RAINBOW (Mitsubishi), 1.8 % below the average of all 11 (para 19).

Y and dimensions in mm; Z in mm at T_ref = 20 C (stress-free temperature of
the codes, DT1LEN); stations core top 2500, LRP 3000, URP 4000 mm.

Comparison with a benchmark. A source is a dict with its T_ref (C), Y and Z per station (mm),
the mid-wall dimensions per level (across corners OY, across flats OX, mm), the outer
across-flats increase dH (mm), a plot style and whether it is the same
problem as the z3st case. The z3st Z and dimensions are rebased to the T_ref
of each source by superposing the free dilatation alpha (T_ref,case -
T_ref,source), valid away from the clamp: u_z + alpha dT z and L + alpha dT L0.
A point is flagged when |z3st - benchmark| exceeds both TOL_MM and TOL_REL of
the benchmark value.
"""

import csv
import json
import os
import sys

import matplotlib
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, *[os.pardir] * 3, "post-utils")))
import hex_compute as hc  # noqa: E402
import hex_plot as hpl  # noqa: E402


# --. IWGFR data --..
STATION_NAMES = ("Core top", "LRP", "URP")

# DT1BOW: Y (core top, LRP, URP) per participant, example 1 and 2
CODES = {
    "France (SOLO)":          {"page": "76 p. 25-27", "ex1": (1.000, 3.250, 12.250), "ex2": (1.333, 4.338, 16.334)},
    "Italy (SISCO)":          {"page": "76 p. 102",   "ex1": (1.010, 3.280, 12.310), "ex2": (1.350, 4.370, 16.410)},
    "UK (CRAMP)":             {"page": "76 p. 212",   "ex1": (0.989, 3.234, 12.213), "ex2": (1.318, 4.312, 16.284)},
    "CSSR (SANDRA)":          {"page": "76 p. 21",    "ex1": (1.000, 3.250, 12.250), "ex2": (1.333, 4.333, 16.333)},
    "India":                  {"page": "76 p. 66-67", "ex1": (1.002, 3.238, 12.180), "ex2": (1.332, 4.303, 16.190)},
    "Japan PNC (HIBEACON)":   {"page": "76 p. 192-193", "ex1": (1.005, 3.253, 12.249), "ex2": (1.339, 4.333, 16.332)},
    "Japan Mitsubishi (RAINBOW)": {"page": "76 p. 121-122", "ex1": (0.988, 3.195, 12.015), "ex2": (1.318, 4.260, 16.020)},
    "Belgium (STRAW)":        {"page": "76 p. 12-16", "ex1": (1.000, 3.249, 12.245), "ex2": (1.333, 4.332, 16.328)},
    "Germany (DDT)":          {"page": "76 p. 53-54", "ex1": (1.004, 3.265, 12.310), "ex2": (1.339, 4.354, 16.415)},
    "USSR (ACME)":            {"page": "76 p. 203",   "ex1": (1.000, 3.250, 12.250), "ex2": (1.330, 4.330, 16.330)},
    "Japan NAIG (ARKAS)":     {"page": "76 p. 135-136", "ex1": (1.011, 3.276, 12.333), "ex2": (1.348, 4.367, 16.444)},
}
REJECTED = "Japan Mitsubishi (RAINBOW)"   # out of AVERAGE(10)

# Sensitivity studies of the same problem and solutions of another T field (not in the IAEA averages)
SENSITIVITY = {
    "Japan NAIG (ARKAS), shell model": {"page": "76 p. 135-136", "same_case": True,
                                        "ex1": (1.017, 3.287, 12.165), "ex2": (1.356, 4.383, 16.219),
                                        "note": "shell model; mean of the 6 mid-wall corners"},
    "Japan PNC (HIBEACON), standard": {"page": "76 p. 158, 192", "same_case": False,
                                       "ex1": (0.89, 2.91, 11.0), "ex2": (1.20, 3.89, 14.7),
                                       "note": "face-averaged T: other T field"},
}

# Linear theory (DT1BOW / AT1BOW, small strain, 20 C geometry)
THEORY = {"ex1": (1.000, 3.250, 12.250), "ex2": (1.333, 4.333, 16.333)}

# AT1BOW at the URP: (average, spread %) declared by the IAEA
DECLARED_URP = {
    "ex1": {"AVERAGE(10)": (12.259, 1.241), "AVERAGE(ALL=11)": (12.237, 2.599)},
    "ex2": {"AVERAGE(10)": (16.340, 1.554)},
}

# Second-order solutions (DT1BOW, URP): not comparable with a small-strain run
SECOND_ORDER_URP = {"ex1": {"axial + lateral": 12.36, "axial only": 12.47, "lateral only": 12.14},
                    "ex2": {"axial + lateral": 16.480, "axial only": 16.627, "lateral only": 16.187}}

# Axial expansion Z at the URP, T_ref 20 C (AT1LEN, example 1); Belgium is at T_ref 0 C
AXIAL_URP = {"France (SOLO)": 31.97, "Italy (SISCO)": 31.87, "India": 31.95, "CSSR (SANDRA)": 31.86,
             "Germany (DDT)": 31.86, "Japan NAIG (ARKAS)": 31.89}
AXIAL_DECLARED = {"AVERAGE(6)": (31.90, 0.35)}
# DT1LEN theory from the average temperature inlet -> station (462.5 / 441.6 / 425 C), both examples
AXIAL_THEORY = (18.225, 22.77, 31.86)

# Across-flats outer dimension increase above the core, T_ref 20 C (mean T 525 C)
LATERAL = {"ex1": {"Italy (SISCO)": 1.21, "France (SOLO)": 1.208}, "ex2": {"Italy (SISCO)": 1.21}}


def accepted(ex):
    """Y of the codes in AVERAGE(10), (n, 3)."""
    return np.array([c[ex] for name, c in CODES.items() if name != REJECTED])


def band(ex):
    """Per station: average, spread (%), min, max of AVERAGE(10); at the
    URP the average and spread are the IAEA ones, elsewhere computed here."""
    Y = accepted(ex)
    out = {}
    for i, st in enumerate(STATION_NAMES):
        avg = Y[:, i].mean()
        out[st] = {"average": avg, "spread": 100 * np.ptp(Y[:, i]) / avg, "min": Y[:, i].min(),
                   "max": Y[:, i].max(), "declared": False}
    avg, spread = DECLARED_URP[ex]["AVERAGE(10)"]
    out["URP"].update(average=avg, spread=spread, declared=True)
    return out


def outer_flats(d, z):
    """Outer across-flats distance at height z (m), undeformed and deformed:
    outermost nodes on the flats axis (x for corners on +-y)."""
    X, u = d["X"], d["u"]
    zn = X[np.argmin(np.abs(X[:, 2] - z)), 2]
    on = np.abs(X[:, 2] - zn) < 1e-6
    Xs, us = X[on], u[on]
    ic = int(np.argmax(np.abs(Xs[:, :2]).max(axis=0)))   # corner axis
    f = 1 - ic
    line = np.abs(Xs[:, ic]) < 1e-9 * np.abs(Xs[:, f]).max()
    hi, lo = np.argmax(np.where(line, Xs[:, f], -np.inf)), np.argmin(np.where(line, Xs[:, f], np.inf))
    return zn, Xs[hi, f] - Xs[lo, f], (Xs[hi, f] + us[hi, f]) - (Xs[lo, f] + us[lo, f])


# --. comparison with a benchmark --..
C2K = 273.15
TOL_MM, TOL_REL = 0.1, 0.05   # (mm), (-) flag thresholds
STATIONS = {"Core top": 2.5, "LRP": 3.0, "URP": 4.0}   # (m) above the support
Z_BELOW, Z_ABOVE = 1.0, 3.5   # (m) levels of the dimensions: below the core bottom, above the core top
LEVELS = {"hot, below core bottom": Z_BELOW, "hot, above core top": Z_ABOVE, "cold": None}
HEADER = ["source", "quantity", "station / level", "z (mm)", "z3st (mm)", "benchmark (mm)",
          "diff (mm)", "diff (%)", "note"]
WIDTHS = [0.13, 0.12, 0.12, 0.05, 0.065, 0.075, 0.065, 0.065, 0.31]


def note(notes, src, qty, station):
    """Most specific note of ``notes`` for (source, quantity, station)."""
    for key in ((src, qty, station), (src, qty, None), (src, None, None)):
        if key in notes:
            return notes[key]
    return ""


def section_dims(d, z):
    """Mid-wall distance across the corners and across the flats at height z
    (m): undeformed and deformed. The corner axis is the in-plane axis
    holding the outermost node (y for 'vertical', x for 'flat')."""
    X, u = d["X"], d["u"]
    on = np.abs(X[:, 2] - z) < 1e-6
    if not on.any():
        z = X[np.argmin(np.abs(X[:, 2] - z)), 2]
        on = np.abs(X[:, 2] - z) < 1e-6
    Xs, us = X[on], u[on]
    ic = int(np.argmax(np.abs(Xs[:, :2]).max(axis=0)))   # corner axis
    out = {}
    for name, axis in (("corners", ic), ("flats", 1 - ic)):
        line = np.abs(Xs[:, 1 - axis]) < 1e-9 * max(1.0, np.abs(Xs[:, axis]).max())
        ends = []
        for sign in (1, -1):
            sel = line & (sign * Xs[:, axis] > 0)
            if sel.sum() < 2:
                raise RuntimeError(f"no inner/outer node pair on the {name} axis at z = {z}")
            ends.append(((Xs[sel, axis]).mean(), (Xs[sel, axis] + us[sel, axis]).mean()))
        out[name] = (ends[0][0] - ends[1][0], ends[0][1] - ends[1][1])
    return z, out


def profiles(case_dir, xdmf=None):
    """Section-mean bow w (towards the cold corner), u_z and the section
    dimensions of the run of ``case_dir`` (post.yaml), with the closed forms;
    ``C`` is the section factor of the closed form (1 for VP1)."""
    with open(os.path.join(case_dir, "post.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    xdmf = xdmf or os.path.join(case_dir, cfg["fields"])
    mat = hc.load_material(os.path.join(case_dir, cfg["material"]))
    d = hc.load_z3st(xdmf, temperature=cfg["temperature"], case_dir=case_dir)
    cf = hc.closed_form(cfg, mat, case_dir, hc.frame(d))
    res = hc.analyse(d, cfg.get("support", "clamped"), cf)
    z = res["z_nodes"]
    dims = {lev: section_dims(d, zl if zl is not None else Z_BELOW) for lev, zl in LEVELS.items()}
    return {"xdmf": xdmf, "z": z, "w": res["w"], "u_z": res["u_bar"][:, 2],
            "w_cf": cf.w(z), "u_z_cf": cf.u_z(z), "C": getattr(cf, "C", 1.0), "mat": mat, "dims": dims,
            "dH": outer_flats(d, Z_ABOVE)}


def shift_per_m(p, T_ref_C):
    """Free dilatation (1/1) taking the case T_ref to ``T_ref_C`` (C)."""
    return p["mat"]["alpha"] * (p["mat"]["T_ref"] - (T_ref_C + C2K))


def row(src, qty, station, z_m, fem, ref, note_, tol_mm, tol_rel):
    """One comparison row; lengths in mm, z in m."""
    diff = fem - ref
    rel = diff / ref if abs(ref) > 1e-12 else np.inf
    return {"source": src, "quantity": qty, "station": station, "z_mm": z_m * 1e3,
            "z3st_mm": fem, "benchmark_mm": ref, "diff_mm": diff, "rel": rel,
            "flagged": bool(abs(diff) > tol_mm and abs(rel) > tol_rel), "note": note_}


def compare(sources, notes, p, tol_mm, tol_rel):
    """One row per benchmark value of ``sources``: Y and Z at the stations,
    the outer across-flats increase and the mid-wall dimensions."""
    rows = []
    at = lambda f, z_m: float(np.interp(z_m, p["z"], f) * 1e3)
    add = lambda *a: rows.append(row(*a, tol_mm, tol_rel))
    for src, data in sources.items():
        sh = shift_per_m(p, data["T_ref_C"])
        for st, z_m in STATIONS.items():
            if st in data["Y"]:
                add(src, "Y", st, z_m, at(p["w"], z_m), data["Y"][st], note(notes, src, "Y", st))
            if st in data["Z"]:
                add(src, f"Z (T_ref {data['T_ref_C']:.0f} C)", st, z_m,
                    at(p["u_z"], z_m) + sh * z_m * 1e3, data["Z"][st], note(notes, src, "Z", st))
        for lev, ref in data.get("dH", {}).items():
            z_m, L0, L = p["dH"]
            add(src, f"outer flats increase (T_ref {data['T_ref_C']:.0f} C)", lev, z_m,
                ((L - L0) + sh * L0) * 1e3, ref, note(notes, src, "dH", lev))
        for lev, (oy, ox) in data["dims"].items():
            z_m, dm = p["dims"][lev]
            hot = LEVELS[lev] is not None
            for name, ref, axis in (("across corners OY", oy, "corners"), ("across flats OX", ox, "flats")):
                L0, L = dm[axis]
                fem = (L + sh * L0) * 1e3 if hot else L0 * 1e3
                add(src, name, lev, z_m if hot else np.nan, fem, ref, note(notes, src, name, lev))
    return rows


def fmt_rel(r):
    return "-" if not np.isfinite(r["rel"]) else f"{100 * r['rel']:+.2f} %"


def fmt_z(r):
    return "-" if not np.isfinite(r["z_mm"]) else f"{r['z_mm']:.0f}"


def put_table(ax, rows, highlight=None):
    """Comparison rows as a table on ``ax``; ``highlight`` marks rows (flagged)."""
    body = [[r["source"], r["quantity"], r["station"] or "-", fmt_z(r), f"{r['z3st_mm']:.3f}",
             f"{r['benchmark_mm']:.3f}", f"{r['diff_mm']:+.3f}", fmt_rel(r), r["note"] or "-"] for r in rows]
    tb = hpl.table(ax, HEADER, body, fill=True)
    for (i, c), cell in tb.get_celld().items():
        cell.set_width(WIDTHS[c])
        if c == len(HEADER) - 1 and i > 0:
            cell.set_text_props(ha="left")
            cell.PAD = 0.02
        if highlight is not None and i > 0 and highlight[i - 1]:
            cell.set_facecolor("#ffe0b2")
    tb.set_fontsize(8)
    return tb


def source_markers(ax, sources, key, p=None, residual=False):
    """Station values of every source as markers: ``key`` 'Y' or 'Z'; with
    ``residual`` z3st - source; one legend entry per label."""
    seen = set()
    for data in sources.values():
        st = [k for k in STATIONS if k in data[key]]
        if not st:
            continue
        z = np.array([STATIONS[k] for k in st]) * 1e3
        ref = np.array([data[key][k] for k in st])
        x = np.interp(z / 1e3, p["z"], p["w"]) * 1e3 - ref if residual else ref
        label = data["label"] + ("" if data["same_case"] else " (other T field)")
        ax.plot(x, z, data["marker"], ms=8, mfc="none", mec=data["color"], mew=1.6,
                label=None if label in seen else label)
        seen.add(label)


def flagged_table(ax, rows, tol_mm, tol_rel):
    """Flagged rows on ``ax``, or a note when there is none."""
    flagged = [r for r in rows if r["flagged"]]
    if flagged:
        put_table(ax, flagged)
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "no point beyond the tolerances", ha="center", va="center")
    ax.set_title(f"Points with |diff| > {tol_mm} mm and > {100 * tol_rel:.0f} % of the benchmark", fontsize=10)


def axial_panel(ax, p, sources):
    """u_z of z3st and of the closed form at the case T_ref, z3st rebased to 20 C and 0 C, sources' Z."""
    zmm = p["z"] * 1e3
    T_case = p["mat"]["T_ref"] - C2K
    ax.plot(p["u_z"] * 1e3, zmm, "-", color="tab:blue", lw=2, label=f"z3st, T_ref {T_case:.0f} C")
    ax.plot(p["u_z_cf"] * 1e3, zmm, "--", color="k", lw=1, label=f"closed form, T_ref {T_case:.0f} C")
    for T_C, col in ((20.0, "tab:green"), (0.0, "tab:purple")):
        ax.plot(p["u_z"] * 1e3 + shift_per_m(p, T_C) * zmm, zmm, "-", color=col, lw=1.5, alpha=0.7,
                label=f"z3st rebased, T_ref {T_C:.0f} C")
    source_markers(ax, sources, "Z")
    ax.set_xlabel("axial displacement u_z (mm)")
    ax.set_title("Axial growth (Z)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower right")


def write(prefix, p, rows, figures, tol_mm, tol_rel):
    """Figures {suffix: fig} as results/<prefix><suffix>.png, the rows on
    stdout and results/<prefix>_summary.json."""
    os.makedirs(hc.RESULTS, exist_ok=True)
    for suffix, fig in figures.items():
        path = os.path.join(hc.RESULTS, f"{prefix}{suffix}.png")
        fig.savefig(path, dpi=130)
        plt.close(fig)
        print(f"[INFO] {path}")
    print(f"{'source':<34}{'quantity':<36}{'station':<24}{'z':>6}{'z3st':>10}{'bench':>10}{'diff':>9}{'%':>10}")
    for r in rows:
        mark = "  <--" if r["flagged"] else ""
        print(f"{r['source']:<34}{r['quantity']:<36}{r['station']:<24}{fmt_z(r):>6}{r['z3st_mm']:>10.3f}"
              f"{r['benchmark_mm']:>10.3f}{r['diff_mm']:>+9.3f}{fmt_rel(r):>10}{mark}")
    summary = {"source": p["xdmf"], "tol_mm": tol_mm, "tol_rel": tol_rel}
    if p["C"] != 1.0:
        summary["C"] = p["C"]
    summary.update({"z_levels_m": dict(LEVELS), "rows": rows})
    with open(os.path.join(hc.RESULTS, f"{prefix}_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2, default=lambda v: None if not np.isfinite(v) else float(v))


# --. tables against the codes --..
CASES = {"VP1": "ex1", "VP2": "ex2"}
HEAD_Y = ["reference", "kind", "core top (mm)", "diff (%)", "LRP (mm)", "diff (%)", "URP (mm)", "diff (%)", "note"]
HEAD_O = ["quantity", "reference", "station", "reference (mm)", "z3st (mm)", "diff (%)", "note"]
FILL = {"IAEA": "#dbe9f6", "out": "#eeeeee"}


def pct(fem, ref):
    return f"{100 * (fem - ref) / ref:+.2f}"


def z3st_values(case_dir):
    bm = hc.import_case(f"{os.path.basename(case_dir).lower()}_benchmark", case_dir)
    p = bm.z3st_profiles()
    zs = np.array([STATIONS[s] for s in STATION_NAMES])
    Y = np.interp(zs, p["z"], p["w"]) * 1e3
    Z20 = (np.interp(zs, p["z"], p["u_z"]) + shift_per_m(p, 20.0) * zs) * 1e3
    _, L0, L = p["dH"]
    dH20 = ((L - L0) + shift_per_m(p, 20.0) * L0) * 1e3
    return bm, p, Y, Z20, dH20, L0


def table_y(ex, bm, Y):
    rows, fill = [["z3st", "this work", *sum(([f"{y:.3f}", "-"] for y in Y), []), "section-mean bow"]], [None]

    def add(name, kind, ref, note="", shade=None):
        cells = []
        for i, st in enumerate(STATION_NAMES):
            r = ref.get(st) if isinstance(ref, dict) else ref[i]
            cells += ["-", "-"] if r is None else [f"{r:.3f}", pct(Y[i], r)]
        rows.append([name, kind, *cells, note])
        fill.append(shade)

    add("linear theory", "IAEA (DT1BOW)", THEORY[ex], "small strain, 20 C geometry", "IAEA")
    b = band(ex)
    add("AVERAGE(10)", "IAEA (AT1BOW)", [b[s]["average"] for s in STATION_NAMES],
        "URP declared, spread " + ", ".join(f"{s} {b[s]['spread']:.2f} %" for s in STATION_NAMES)
        + " (core top, LRP computed here)", "IAEA")
    for name, (avg, spread) in DECLARED_URP[ex].items():
        if name != "AVERAGE(10)":
            add(name, "IAEA (AT1BOW)", {"URP": avg}, f"spread {spread} % (RAINBOW included)", "IAEA")
    cells, acc = [], []
    for i, st in enumerate(STATION_NAMES):
        inside = b[st]["min"] <= Y[i] <= b[st]["max"]
        cells += [f"{b[st]['min']:.3f}-{b[st]['max']:.3f}", "inside" if inside else "OUTSIDE"]
        a = 100 * (accepted(ex)[:, i] - b[st]["average"]) / b[st]["average"]
        acc += [f"{a.min():+.2f} / {a.max():+.2f}", pct(Y[i], b[st]["average"])]
    rows += [["range of the 10 codes", "IAEA (DT1BOW)", *cells, "min - max of the codes in AVERAGE(10)"],
             ["accuracy of the 10 codes", "IAEA (paras 17-19)", *acc,
              "codes (min / max %) vs AVERAGE(10); diff = z3st accuracy"]]
    fill += ["IAEA", "IAEA"]
    for name, c in CODES.items():
        out = name == REJECTED
        add(name, "DT1BOW", c[ex], f"IWGFR/{c['page']}" + ("; out of AVERAGE(10)" if out else ""),
            "out" if out else None)
    for name, c in SENSITIVITY.items():
        add(name, "sensitivity study", c[ex], f"IWGFR/{c['page']}; {c['note']}", None if c["same_case"] else "out")
    for name, s in bm.SOURCES.items():   # the Part II tables already in the benchmark (not from py)
        if name in CODES or name in SENSITIVITY or name.startswith("IWGFR/75") or not s["Y"]:
            continue
        notes = {st: bm.note(name, "Y", st) for st in STATION_NAMES}
        note = (next(iter(notes.values())) if len(set(notes.values())) == 1
                else "; ".join(f"{st}: {n}" for st, n in notes.items() if n))
        add(s["label"], "IWGFR/76 table", s["Y"], note,
            None if s["same_case"] else "out")
    return rows, fill


def table_other(ex, bm, p, Y, Z20, dH20, L0):
    rows, fill = [], []

    def add(qty, ref_name, station, ref, fem, note="", shade=None):
        rows.append([qty, ref_name, station, f"{ref:.3f}", f"{fem:.3f}", pct(fem, ref), note])
        fill.append(shade)

    for i, st in enumerate(STATION_NAMES):
        add("Z (T_ref 20 C)", "linear theory (DT1LEN)", st, AXIAL_THEORY[i], Z20[i],
            "average temperature inlet -> station", "IAEA")
    if ex == "ex1":   # AT1LEN gives the participants of example 1
        for name, (avg, spread) in AXIAL_DECLARED.items():
            add("Z (T_ref 20 C)", f"{name} (AT1LEN)", "URP", avg, Z20[2], f"spread {spread} %, STRAW (T_ref 0 C) out",
                "IAEA")
        for name, z in AXIAL_URP.items():
            add("Z (T_ref 20 C)", name, "URP", z, Z20[2], "AT1LEN")
    alpha = p["mat"]["alpha"]
    add("outer flats increase (T_ref 20 C)", "linear theory (computed here)", "z = 3500 mm",
        alpha * (525.0 - 20.0) * L0 * 1e3, dH20, "alpha (525 - 20) * outer across flats", "IAEA")
    for name, v in LATERAL[ex].items():
        add("outer flats increase (T_ref 20 C)", name, "z = 3500 mm", v, dH20, f"IWGFR/{CODES[name]['page']}")
    if hasattr(bm, "FIG2"):
        fem = np.interp(bm.FIG2[:, 0] / 1e3, p["z"], p["w"]) * 1e3
        dev = fem - bm.FIG2[:, 1]
        k = np.argmax(np.abs(dev))
        rows.append(["DT profile (S1 Fig. 2)", "S1, digitized", f"{len(dev)} points 0-4000 mm",
                     f"+-{bm.FIG2_ERR:.2f}", f"max |diff| {abs(dev[k]):.3f}", "-",
                     f"{np.sum(np.abs(dev) <= bm.FIG2_ERR)}/{len(dev)} within the reading uncertainty; "
                     f"max at z = {bm.FIG2[k, 0]:.0f} mm"])
        fill.append(None)
    for name, v in SECOND_ORDER_URP[ex].items():
        add("Y", f"linear theory at temperature, {name}", "URP", v, Y[2],
            "second order (DT1BOW): not comparable with a small-strain run", "out")
    return rows, fill


def _draw(ax, header, rows, fill, widths):
    tb = hpl.table(ax, header, rows, fill=True)
    for (i, c), cell in tb.get_celld().items():
        cell.set_width(widths[c])
        if c == len(header) - 1 and i > 0:
            cell.set_text_props(ha="left")
            cell.PAD = 0.02
        if i > 0 and fill[i - 1]:
            cell.set_facecolor(FILL[fill[i - 1]])
        if i == 1 and header is HEAD_Y:
            cell.set_text_props(fontweight="bold")
    tb.set_fontsize(8)


def run(case):
    case_dir = os.path.join(HERE, case)
    ex = CASES[case]
    bm, p, Y, Z20, dH20, L0 = z3st_values(case_dir)
    ty, fy = table_y(ex, bm, Y)
    to, fo = table_other(ex, bm, p, Y, Z20, dH20, L0)
    ny, no = len(ty) + 1, len(to) + 1
    H = 1.6 + 0.3 * (ny + no)
    fig = plt.figure(figsize=(20, H))
    gs = fig.add_gridspec(2, 1, height_ratios=[ny, no], hspace=0.08, top=1 - 1.1 / H, bottom=0.01,
                          left=0.01, right=0.99)
    _draw(fig.add_subplot(gs[0]), HEAD_Y, ty, fy, [0.15, 0.10, 0.065, 0.05, 0.065, 0.05, 0.065, 0.05, 0.405])
    _draw(fig.add_subplot(gs[1]), HEAD_O, to, fo, [0.13, 0.20, 0.10, 0.07, 0.09, 0.05, 0.36])
    sub = (f"example {ex[-1]}: diff = (z3st - reference) / reference; blue = IAEA theory / declared values, "
           "grey = out of the IAEA average or not comparable (other T field, second order)")
    fig.suptitle(f"IAEA {case}: z3st vs the CRP codes and the IAEA values", fontsize=15, fontweight="bold",
                 y=1 - 0.15 / H)
    fig.text(0.5, 1 - 0.55 / H, sub, ha="center", va="top", fontsize=10)
    out = os.path.join(hc.RESULTS, f"IAEA_{case}_vs_codes")
    fig.savefig(out + ".png", dpi=130)
    plt.close(fig)
    with open(out + ".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["table"] + HEAD_Y)
        w.writerows(["Y"] + r for r in ty)
        w.writerow(["table"] + HEAD_O)
        w.writerows(["other"] + r for r in to)
    print(f"[INFO] {out}.png, .csv")
    for r in ty[:6]:
        print("   ", " | ".join(r[:8]))


def main():
    matplotlib.use("Agg")   # headless when run as a script; imported, the caller keeps its backend
    os.makedirs(hc.RESULTS, exist_ok=True)
    for case in sys.argv[1:] or list(CASES):
        run(case)


if __name__ == "__main__":
    main()
