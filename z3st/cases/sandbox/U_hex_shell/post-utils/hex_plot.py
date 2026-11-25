# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Figures of the U_hex_shell post-processing: beam, displacement, stress along z,
stress and strain along s, maximum-stress table and the 3D temperature view. Every
function takes the runs built by hex_compute.analyse.

Computation: hex_compute.py. Command line and post.yaml: hex_post.py.
"""

import json
import os
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from hex_compute import (  # noqa: E402
    RUN_COLORS,
    _closed_forms,
    beam_table,
    level_mean,
    levels,
    max_stresses,
    stations,
)

LAYER_STYLES = {"inner": "-", "outer": "--"}
VERTEX_COLORS = ("darkred", "darkblue")   # hot, cold vertex lines along s


# --. figures --..
def finish(fig, title, subtitle, top=0.90):
    fig.suptitle(title, fontsize=15, fontweight="bold", y=0.995)
    fig.text(0.5, 0.96, subtitle, ha="center", va="top", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, top))
    return fig


def table(ax, header, rows, fill=False):
    """Table on ``ax``; ``fill`` stretches it over the whole axes."""
    ax.axis("off")
    kw = {"bbox": [0, 0, 1, 1]} if fill else {"loc": "center"}
    tb = ax.table(cellText=rows, colLabels=header, cellLoc="center", **kw)
    tb.auto_set_font_size(False)
    tb.set_fontsize(9)
    if not fill:
        tb.scale(1.0, 1.6)
    for (r, _), cell in tb.get_celld().items():
        if r == 0:
            cell.set_facecolor("#e8e8e8")
            cell.set_text_props(fontweight="bold")
    return tb


def _zoom_bulk(ax, data, fr, refs=()):
    """Full range on ``ax``; when the ``data`` within one D of the bottom and
    of the top (Saint-Venant end zones) stretch the x range to more than
    5 times that of the rest, an inset zoomed on the rest. ``data``,
    ``refs``: (x, z_mm, style) with style the plot kwargs; ``refs`` (reference
    lines) are drawn in the inset only."""
    z_lo, z_hi = (fr["z0"] + fr["D"]) * 1e3, (fr["z0"] + fr["H"] - fr["D"]) * 1e3
    allx = np.concatenate([x for x, _, _ in data])
    bulk = np.concatenate([x[(z > z_lo) & (z < z_hi)] for x, z, _ in data])
    if not bulk.size or np.ptp(allx) <= 5.0 * max(np.ptp(bulk), 1e-12 * np.abs(allx).max()):
        return
    lo, hi = bulk.min(), bulk.max()
    pad = 0.1 * max(hi - lo, 1e-3 * np.abs(bulk).max(), 1e-30)
    x0, x1 = ax.get_xlim()
    left = 0.5 * (lo + hi) > 0.5 * (x0 + x1)     # inset on the side away from the bulk
    ins = ax.inset_axes([0.06 if left else 0.5, 0.25, 0.44, 0.45])
    for x, z, style in list(data) + list(refs):
        ins.plot(x, z, **style)
    ins.set_xlim(lo - pad, hi + pad)
    ins.set_ylim(ax.get_ylim())
    ins.set_title(f"zoom: farther than D = {fr['D'] * 1e3:.0f} mm from the ends", fontsize=8)
    ins.tick_params(labelsize=7)
    ins.grid(alpha=0.4)


def _beam_spec(kind, r0):
    """Settings of fig_beam for ``kind`` 'w' or 'kappa'; ``diff`` is the
    difference from the closed form shown in the panel and the table."""
    is_w = kind == "w"
    cf, fr = r0["closed"], r0["frame"]
    sp = {"is_w": is_w, "zkey": "z_nodes" if is_w else "z_sec", "scale": 1e3 if is_w else 1.0,
          "unit": "mm" if is_w else "1/m", "name": "Bowing displacement" if is_w else "Curvature κ",
          "rel": cf is not None and cf.bows}
    if is_w:
        sp["dunit"], sp["diff"] = "µm", lambda v, ref, c: (v - ref) * 1e6
    else:     # in % of the largest closed-form κ: defined also where κ_closed = 0
        zg = np.linspace(fr["z0"], fr["z0"] + fr["H"], 401)
        sp["dunit"], sp["diff"] = "% of max closed-form κ", lambda v, ref, c: (v - ref) / np.abs(c.kappa(zg)).max() * 100
    return sp


def _own(r, cf):
    """Closed form a run is compared with: its own, else that of the first run."""
    return r["closed"] if r["closed"] is not None else cf


def _beam_curves(ax, runs, kind, sp, cfs, fr):
    """FEM lines and closed-form circles (red; with several closed forms, the colour of their run)."""
    lines = [(r[kind] * sp["scale"], r[sp["zkey"]] * 1e3, dict(color=color, lw=1.6, label=f"FEM {label}"))
             for (label, r), color in zip(runs, RUN_COLORS)]
    zc = np.linspace(fr["z0"], fr["z0"] + fr["H"], 26)
    one = len(cfs) == 1
    points = [((c.w(zc) if sp["is_w"] else c.kappa(zc)) * sp["scale"], zc * 1e3,
               dict(ls="none", marker="o", mfc="none", ms=7, mec="red" if one else color,
                    label="closed form (equation)" if one else f"closed form, {lab}")) for lab, c, color in cfs]
    for x, z, style in lines + points:
        ax.plot(x, z, **style)
    ax.set(xlabel=f"{sp['name']} ({sp['unit']})", ylabel="Axial location (mm)")
    ax.grid(alpha=0.4)
    ax.legend(loc="upper left", fontsize=9)
    _zoom_bulk(ax, lines + points, fr)


def _beam_difference(dax, ax, runs, kind, sp, cf, fr):
    """FEM - closed form along z, each run against its own closed form."""
    zkey = sp["zkey"]
    lines = []
    for (label, r), color in zip(runs, RUN_COLORS):
        c = _own(r, cf)
        ref = c.w(r[zkey]) if sp["is_w"] else c.kappa(r[zkey])
        lines.append((sp["diff"](r[kind], ref, c), r[zkey] * 1e3, dict(color=color, lw=1.6, label=f"FEM {label}")))
    for x, z, style in lines:
        dax.plot(x, z, **style)
    dax.axvline(0, color="red", lw=1.0)
    dax.set(xlabel=f"FEM − closed form ({sp['dunit']})", title="Difference from the closed form")
    dax.grid(alpha=0.4)
    dax.legend(loc="upper left", fontsize=9)
    plt.setp(dax.get_yticklabels(), visible=False)
    _zoom_bulk(dax, lines, fr, refs=[(np.zeros(2), np.array(ax.get_ylim()), dict(color="red", lw=1.0))])


def _beam_zero_note(ax, runs, kind, sp):
    """Closed form zero by symmetry: a note with the FEM round-off instead of the curves."""
    fem_max = max(np.abs(r[kind]).max() for _, r in runs)
    ax.axis("off")
    ax.text(0.5, 0.5, f"Closed form: {sp['name'].lower()} = 0\n(temperature symmetric under\nthe hexagon rotations)\n\n"
            f"FEM: max |{'w' if sp['is_w'] else 'κ'}| = {fem_max * sp['scale']:.1e} {sp['unit']}\n(round-off, nothing to plot)",
            ha="center", va="center", fontsize=12, transform=ax.transAxes,
            bbox=dict(boxstyle="round", fc="#f4f4f4", ec="0.7"))


def _beam_table(tax, runs, zs, sp, cf, cfs):
    """Closed form(s), FEM and their difference at the stations zs (beam_table)."""
    is_w, rel, diff = sp["is_w"], sp["rel"], sp["diff"]
    key = (lambda lab: f"w_{lab}_mm") if is_w else (lambda lab: f"kappa_{lab}")
    ck = "w_closed_mm" if is_w else "kappa_closed"
    ckey = lambda lab, c: ck if c is cf else (f"w_closed_{lab}_mm" if is_w else f"kappa_closed_{lab}")
    fmt = (lambda v: f"{v + 0.0:.3f}".replace("-0.000", "0.000")) if is_w else (lambda v: f"{v:.4e}")
    header = (["z (mm)"] + (["closed form"] if len(cfs) == 1 else [f"closed form\n{lab}" for lab, _, _ in cfs])
              + [f"FEM\n{lab}" for lab, _ in runs] + ([f"{lab}\n− closed form" for lab, _ in runs] if rel else []))
    si = 1e-3 if is_w else 1.0     # table w in mm
    body = []
    for row in beam_table(runs, zs):
        line = [f"{row['z_m'] * 1e3:.0f}"] + [fmt(row[ckey(lab, c)]) for lab, c, _ in cfs]
        line += [fmt(row[key(lab)]) for lab, _ in runs]
        if rel:
            dv = [f"{diff(row[key(lab)] * si, row[ckey(lab, _own(r, cf))] * si, _own(r, cf)):+.2f}" for lab, r in runs]
            line += [s.replace("-0.00", "0.00").replace("+0.00", "0.00") for s in dv]
        body.append(line)
    if rel:
        tb = table(tax, header, body, fill=True)
        for (r, _), cell in tb.get_celld().items():
            if r == 0:
                cell.set_height(cell.get_height() * 1.6)
    else:
        table(tax, header, body)
    ttl = f"{sp['name']} ({sp['unit']}) at the stations"
    if rel:
        ttl += f"; differences from the closed form in {sp['dunit']}"
    tax.set_title(ttl, fontsize=11)


def _beam_subtitle(sp, cf, support):
    sub = f"{sp['name']} along the axis"
    if cf is None:
        sub += " — no closed form for this case: FEM only"
    elif not cf.bows:
        sub += " — closed form zero by symmetry: values in the table"
    else:
        sub += " — FEM (lines) vs closed form (circles)"
    if not sp["is_w"]:
        sub += "\nFEM curvature: plane-section fit of ε_zz over each section"
    elif support == "clamped":
        sub += "\nclamped base, u = u' = 0; FEM: mean of the nodes of each section"
    else:
        sub += "\nfree ends: measured from the chord between the two ends; FEM: mean of the nodes of each section"
    return sub


def fig_beam(runs, zs, title, kind):
    """VTB layout: quantity on x, axial position (mm) on y; closed form as
    circles on the same axes; table at the stations."""
    r0 = runs[0][1]
    cf, fr = r0["closed"], r0["frame"]
    sp = _beam_spec(kind, r0)
    cfs = _closed_forms(runs)
    if sp["rel"]:   # curves, their difference from the closed form, table below
        fig = plt.figure(figsize=(14, 11))
        gs = fig.add_gridspec(2, 2, height_ratios=(3, 1.1), hspace=0.3)
        ax, tax = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, :])
        dax = fig.add_subplot(gs[0, 1], sharey=ax)
    else:     # curve (or note) next to the table
        fig = plt.figure(figsize=(14, 6.5))
        gs = fig.add_gridspec(1, 2, width_ratios=(1, 1.1), wspace=0.15)
        ax, tax = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    if cf is None or cf.bows:
        _beam_curves(ax, runs, kind, sp, cfs, fr)
    else:
        _beam_zero_note(ax, runs, kind, sp)
    if sp["rel"]:
        _beam_difference(dax, ax, runs, kind, sp, cf, fr)
    _beam_table(tax, runs, zs, sp, cf, cfs)
    fig.suptitle(title, fontsize=15, fontweight="bold", y=0.995)
    fig.text(0.5, 0.965, _beam_subtitle(sp, cf, r0["support"]), ha="center", va="top", fontsize=10)
    fig.subplots_adjust(top=0.89 if sp["rel"] else 0.83, bottom=0.04 if sp["rel"] else 0.09, left=0.07, right=0.97)
    return fig


def fig_displacement(runs, title):
    r0 = runs[0][1]
    cf = r0["closed"]
    e, ep = r0["e"], r0["e_perp"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 7), sharey=True)
    comps = (("u along the bowing direction", lambda r: r["u_bar"][:, :2] @ e),
             ("u perpendicular to it", lambda r: r["u_bar"][:, :2] @ ep),
             ("u_z", lambda r: r["u_bar"][:, 2]))
    for i, (name, get) in enumerate(comps):
        for (label, r), color in zip(runs, RUN_COLORS):
            ax[i].plot(get(r) * 1e3, r["z_nodes"] * 1e3, "-", color=color, lw=1.6, label=f"FEM {label}")
        ax[i].set(xlabel=f"section mean {name} (mm)")
        ax[i].grid(alpha=0.4)
    zc = np.linspace(r0["frame"]["z0"], r0["frame"]["z0"] + r0["frame"]["H"], 26)
    ref = dict(ls="none", marker="o", mfc="none", mec="red", label="closed form")
    if cf is not None and cf.bows and r0["support"] == "clamped":
        cfs = _closed_forms(runs)
        for lab, c, color in cfs:    # with several closed forms, the colour of their run
            style = ref if len(cfs) == 1 else dict(ref, mec=color, label=f"closed form, {lab}")
            ax[0].plot(c.w(zc) * 1e3, zc * 1e3, **style)
            ax[1].plot(0 * zc, zc * 1e3, **style)
            ax[2].plot(c.u_z(zc) * 1e3, zc * 1e3, **style)
    elif cf is not None and not cf.bows:
        for a in ax[:2]:
            a.plot(0 * zc, zc * 1e3, **ref)
    ax[0].set_ylabel("Axial location (mm)")
    for a in ax:
        a.legend(fontsize=8)
    sub = "Displacement along the axis (mean of the nodes of each section)"
    if cf is None:
        sub += " — no closed form: FEM only"
    if r0["support"] != "clamped":
        sub += "\nrigid-body modes removed by the solver: u_x, u_y defined up to a rigid motion"
    return finish(fig, title, sub, top=0.91)


def max_per_z(z, v):
    zu, inv = levels(z)
    out = np.full(len(zu), -np.inf)
    np.maximum.at(out, inv, v)
    return zu, out


def fig_stress_z(runs, title):
    fig, ax = plt.subplots(1, 2, figsize=(13, 7), sharey=True)
    for (label, r), color in zip(runs, RUN_COLORS):
        zc = r["frame"]["cells"]["z"]
        z, v = max_per_z(zc, r["vm"] * 1e-6)
        ax[0].plot(v, z * 1e3, "-", color=color, label=f"FEM {label}")
        z, v = max_per_z(zc, np.abs(r["ss"]) * 1e-6)
        ax[1].plot(v, z * 1e3, "-", color=color, label=f"FEM {label}")
        m = max_stresses(r)["von Mises"]
        ax[0].plot(m["MPa"], m["z_m"] * 1e3, "*", color=color, ms=14, mec="k",
                   label=f"max {label}: {m['MPa']:.1f} MPa at z = {m['z_m'] * 1e3:.1f} mm")
    ax[0].set(xlabel="max σ_vm in the section (MPa)", ylabel="Axial location (mm)")
    ax[1].set(xlabel="max |σ_ss| in the section (MPa)")
    for a in ax:
        a.set_xscale("symlog", linthresh=1.0)
        a.grid(alpha=0.4)
        a.legend(fontsize=8)
    return finish(fig, title, "Largest stresses of each section along the axis (linear below 1 MPa, log above)",
                   top=0.93)


def nearest(v, target):
    d = np.abs(v - target)
    return d < d.min() + 1e-9


def ring(f, field, z, xi):
    m = nearest(f["z"], z) & nearest(f["xi"], xi)
    return level_mean(f["p"][m], field[m])


def wall_layers(fr):
    """Wall layers drawn along s: {side: (cell xi, node xi)}, and whether
    there is a single cell through the wall."""
    xc = levels(fr["cells"]["xi"])[0]
    xn = levels(fr["nodes"]["xi"])[0]
    return {"inner": (xc[0], xn[0]), "outer": (xc[-1], xn[-1])}, len(xc) == 1


PANELS = (("vm", 1e-6, "σ_vm (MPa)"), ("ss", 1e-6, "hoop σ_ss (MPa)"),
          ("eps_ss", 1.0, "ε_ss (-)"), ("eps_zz", 1.0, "ε_zz (-)"),
          ("eps_nn", 1.0, "ε_nn (-)"), ("u_n", 1e3, "u_n relative to the section centre (mm)"))
REF_STYLE = {"inner": dict(color="0.25", ls=":", lw=2.2),
             "outer": dict(color="0.6", ls=":", lw=2.2),
             "hex": dict(color="red", ls="none", marker="o", ms=3.5, mfc="none", markevery=10),
             "slab": dict(color="k", ls="-", lw=4.0, alpha=0.3)}


PANEL = {key: (scale, ylabel) for key, scale, ylabel in PANELS}
# along-s figures at the post.yaml heights (along_s_z): one png per pair of panels
ALONG_S_GROUPS = (("stress", ("ss", "vm")), ("strain_sz", ("eps_ss", "eps_zz")), ("normal", ("eps_nn", "u_n")))
RECAP_LS, RECAP_NAMES = ("-", "--", "-."), ("solid", "dashed", "dash-dot")   # one per run in the recap
LEVEL_COLORS = ("tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown")


def along_s_references(r0, z):
    fr0, cf = r0["frame"], r0["closed"]
    if cf is None:
        return {}, "no closed form for this case: FEM only"
    return cf.references(fr0, z, wall_layers(fr0)[0])


def drawn_sides(key, single):
    """Wall layers drawn: with one cell through the wall the cell fields have
    a single (mid-wall) layer."""
    return ("inner", "outer") if (key == "u_n" or not single) else ("inner",)


def _draw_s(ax, runs, z, key, refs):
    """Closed forms and FEM of every run along s at z, for one panel key."""
    scale = PANEL[key][0]
    sides = drawn_sides(key, wall_layers(runs[0][1]["frame"])[1])
    for label, side, p, v in refs.get(key, []):
        if side in ("inner", "outer") and side not in sides:
            continue
        if label.endswith(", outer") and "outer" not in sides:
            continue
        lab = label if len(sides) > 1 else label.rsplit(",", 1)[0] + ", mid-wall"
        ax.plot(p * 1e3, v * scale, label=lab, **REF_STYLE[side])
    for (label, r), color in zip(runs, RUN_COLORS):
        f = r["frame"]["nodes"] if key == "u_n" else r["frame"]["cells"]
        lay, _ = wall_layers(r["frame"])
        for side in sides:
            xi_c, xi_n = lay[side]
            p, v = ring(f, r[key], z, xi_n if key == "u_n" else xi_c)
            lc = color if len(runs) > 1 else ("tab:blue" if side == "inner" else "tab:red")
            tag = side if len(sides) > 1 else "mid-wall"
            ax.plot(p * 1e3, v * scale, LAYER_STYLES[side], color=lc, lw=1.5, label=f"FEM {label}, {tag}")


def thermal_sides(res, z):
    """Mean T of each flat, T of each vertex, inner and outer face, at z (K)."""
    fr, T = res["frame"], res["data"]["T"]
    nd = fr["nodes"]
    at_z = nearest(nd["z"], z)
    flats = np.array([T[at_z & (nd["sector"] == m)].mean() for m in range(6)])
    P = 6 * fr["L_mid"]
    verts = []
    for m in range(6):
        dist = np.abs((nd["p"] - m * fr["L_mid"] + P / 2) % P - P / 2)
        sel = at_z & (dist < dist[at_z].min() + 1e-3 * fr["L_mid"])
        verts.append(T[sel].mean())
    xi_in, xi_out = nd["xi"][at_z].min(), nd["xi"][at_z].max()
    inner = T[at_z & nearest(np.where(at_z, nd["xi"], np.inf), xi_in)].mean()
    outer = T[at_z & nearest(np.where(at_z, nd["xi"], np.inf), xi_out)].mean()
    return {"flats": flats, "verts": np.array(verts), "inner": inner, "outer": outer,
            "span": np.ptp(T[at_z])}


def same_around(th):
    """Flats within 5 % of the T range at that height: no hot or cold side
    (the nodal mean of a flat moves by ~2 % with the corner nodes)."""
    return np.ptp(th["flats"]) < 0.05 * th["span"]


def hot_cold(res, z):
    """Hot and cold vertex (0..5) at z from the nodal T, None when T is
    uniform or the flats are within 5 % of the T range (same_around)."""
    th = thermal_sides(res, z)
    if th["span"] < 1e-3 or same_around(th):
        return None
    return int(np.argmax(th["verts"])), int(np.argmin(th["verts"]))


def s_axes(ax, fr0, key, flats=False, xlabel=False, hc=None):
    """Vertex lines (hot / cold vertex of ``hc`` in VERTEX_COLORS), labels and ticks."""
    L = fr0["L_mid"] * 1e3
    for m in range(7):
        k = hc.index(m % 6) if hc and m % 6 in hc else None
        ax.axvline(m * L, color="k" if k is None else VERTEX_COLORS[k], lw=1.0 if k is None else 2.0,
                   alpha=0.55 if k is None else 0.9)
    ax.set_ylabel(PANEL[key][1])
    ax.ticklabel_format(axis="y", useOffset=False)
    ax.grid(alpha=0.35)
    ax.legend(fontsize=7, loc="best", ncol=2)
    if flats:
        for m in range(6):
            ax.text((m + 0.5) * L, 1.01, fr0["flats"][m], ha="center", va="bottom", fontsize=9,
                    transform=ax.get_xaxis_transform())
    if xlabel:
        ax.set_xlabel("p along the perimeter at mid-wall (mm); vertical lines = vertices V1..V6"
                      + (" (dark red hot, dark blue cold)" if hc else ""))
        ax.set_xticks(np.arange(7) * L)
        tag = {hc[0]: " hot", hc[1]: " cold"} if hc else {}
        ax.set_xticklabels([f"V{m % 6 + 1}{tag.get(m % 6, '')}\n{m * L:.0f}" for m in range(7)])
        for m, lab in enumerate(ax.get_xticklabels()):
            if m % 6 in tag:
                lab.set_color(VERTEX_COLORS[hc.index(m % 6)])


def _layer_note(single):
    return ("one cell through the wall: stresses and strains at mid-wall, u_n on the inner/outer faces"
            if single else "cell layers next to the inner (solid) and outer (dashed) faces")


def fig_along_s(runs, z, title):
    r0 = runs[0][1]
    fr0 = r0["frame"]
    refs, ref_note = along_s_references(r0, z)
    fig, axes = plt.subplots(3, 2, figsize=(16, 12.5), sharex=True)
    for i, (ax, (key, _, _)) in enumerate(zip(axes.flat, PANELS)):
        _draw_s(ax, runs, z, key, refs)
        s_axes(ax, fr0, key, flats=i < 2, xlabel=i >= 4, hc=hot_cold(r0, z))
    where = f"z = {z * 1e3:.1f} mm" if fr0["is_3d"] else "plane-strain section"
    return finish(fig, title, f"Along s, {where} — {_layer_note(wall_layers(fr0)[1])}\n{ref_note}", top=0.92)


def _z_cells(fr, z):
    """Cell layers used for the height z (two when z falls on a cell face)."""
    zc = fr["cells"]["z"]
    return levels(zc[nearest(zc, z)])[0]


def fig_along_s_levels(runs, levels, keys, title):
    """Two panels (``keys``) along s at every height of ``levels`` {name: z},
    one row each, then a recap row with the heights overlaid."""
    r0 = runs[0][1]
    fr0 = r0["frame"]
    single = wall_layers(fr0)[1]
    n = len(levels)
    fig, axes = plt.subplots(n + 1, 2, figsize=(16, 3.3 * (n + 1) + 1.2), sharex=True)
    for i, (name, z) in enumerate(levels.items()):
        refs, note = along_s_references(r0, z)
        cells = "/".join(f"{c * 1e3:.0f}" for c in _z_cells(fr0, z))
        ref = "closed form shown" if refs else "FEM only: no closed form at this height"
        for j, key in enumerate(keys):
            ax = axes[i, j]
            _draw_s(ax, runs, z, key, refs)
            s_axes(ax, fr0, key, flats=i == 0, hc=hot_cold(r0, z))
            ax.set_title(f"{name}: z = {z * 1e3:.0f} mm (cell layer {cells} mm) — {ref}", fontsize=9,
                         loc="left", pad=16 if i == 0 else 4)
    # recap: color = height; solid first run, dashed the others, dotted the closed form
    for j, key in enumerate(keys):
        ax = axes[n, j]
        scale = PANEL[key][0]
        side = "outer" if key == "u_n" else "inner"
        for (name, z), color in zip(levels.items(), LEVEL_COLORS):
            for k, (label, r) in enumerate(runs):
                f = r["frame"]["nodes"] if key == "u_n" else r["frame"]["cells"]
                xi_c, xi_n = wall_layers(r["frame"])[0][side]
                p, v = ring(f, r[key], z, xi_n if key == "u_n" else xi_c)
                ax.plot(p * 1e3, v * scale, RECAP_LS[k % len(RECAP_LS)], color=color, lw=1.5,
                        label=name if k == 0 else None)
            refs, _ = along_s_references(r0, z)
            cand = [c for c in refs.get(key, []) if c[1] == "hex" and (side in c[0] or single)]
            for lab, _, p, v in cand[:1]:
                ax.plot(p * 1e3, v * scale, ":", color=color, lw=2.2)
        hcs = {hot_cold(r0, z) for z in levels.values()}
        s_axes(ax, fr0, key, xlabel=True, hc=hcs.pop() if len(hcs) == 1 else None)   # same at every height
        wall = f"{side} face" if key == "u_n" else ("mid-wall" if single else "inner layer")
        others = ", ".join(f"{RECAP_NAMES[k % len(RECAP_LS)]} {lab}" for k, (lab, _) in enumerate(runs) if k)
        ax.set_title(f"recap: all heights overlaid ({wall}; solid FEM {runs[0][0]}"
                     + (f", {others}" if others else "") + ", dotted closed form where it exists)",
                     fontsize=9, loc="left")
    sub = (f"Along s at {n} heights (rows) and recap (bottom) — {_layer_note(single)}\n"
           + along_s_references(r0, max(levels.values()))[1])
    return finish(fig, title, sub, top=1 - 1.3 / (3.3 * (n + 1) + 1.2))


def fig_max_table(runs, title):
    rows = []
    for label, r in runs:
        for name, v in max_stresses(r).items():
            rows.append([label, name, f"{v['MPa']:.2f}", v["flat"], f"{v['s_mm']:+.2f}",
                         f"{v['to_vertex_mm']:.2f}", f"{v['xi_mm']:+.2f}", f"{v['z_m'] * 1e3:.1f}",
                         f"({v['x_m'] * 1e3:+.1f}, {v['y_m'] * 1e3:+.1f})"])
    fig, ax = plt.subplots(figsize=(15, 1.3 + 0.36 * (len(rows) + 1)))
    table(ax, ["code", "quantity", "value (MPa)", "flat", "s (mm)", "to vertex (mm)", "ξ (mm)",
                "z (mm)", "(x, y) (mm)"], rows, fill=True)
    return finish(fig, title, "Maximum stresses: magnitude and position (cell values; s from mid-flat, "
                   "ξ from mid-wall, outward)", top=0.85)


def _crop(img, pad=10):
    """Trim the white border of a render."""
    ink = np.where((img[..., :3] < 250).any(axis=2))
    r0, r1 = max(ink[0].min() - pad, 0), min(ink[0].max() + pad, img.shape[0])
    c0, c1 = max(ink[1].min() - pad, 0), min(ink[1].max() + pad, img.shape[1])
    return img[r0:r1, c0:c1]


def fig_vtb_3d(res, title, path):
    """VTB figure: temperature (left) and the deformed duct, magnified,
    coloured by the displacement along the bowing direction (right)."""
    import pyvista as pv
    d, fr = res["data"], res["frame"]
    grid = pv.UnstructuredGrid({pv.CellType.HEXAHEDRON: d["cells"]}, d["X"])
    T_c = d["T"] - 273.15
    grid.point_data["T"] = T_c
    grid.point_data["u"] = d["u"]
    e = res["e"]
    bows = np.abs(res["w"]).max() > 1e-6
    if bows:
        val, label = d["u"][:, :2] @ e * 1e3, "displacement along the bowing direction (mm)"
        amp = 0.05 * fr["H"] / np.abs(res["w"]).max()
    else:
        val, label = np.linalg.norm(d["u"], axis=1) * 1e3, "|u| (mm)"
        amp = 0.05 * fr["D"] / max(val.max() * 1e-3, 1e-30)
    amp = max(1.0, round(amp))
    grid.point_data["v"] = val
    warped = grid.warp_by_vector("u", factor=amp)
    view = np.array([-e[1], e[0], 0.0])                    # looking across the bowing plane
    c = np.array(grid.center)
    panels = []
    for mesh, sc, v, lab, sub in ((grid, "T", T_c, "Temperature (°C)", "Temperature"),
                                  (warped, "v", val, label, f"Deformed shape (x{amp:.0f})")):
        p = pv.Plotter(off_screen=True, window_size=(600, 1600))
        p.set_background("white")
        p.add_mesh(mesh.extract_surface(algorithm="dataset_surface"), scalars=sc, cmap="coolwarm",
                   clim=(v.min(), v.max()), show_scalar_bar=False)
        p.camera_position = [tuple(c - view * 10 * fr["H"]), tuple(c), (0, 0, 1)]   # e to the right
        p.enable_parallel_projection()
        p.reset_camera()
        panels.append((_crop(p.screenshot(return_img=True)), v, lab, sub))
        p.close()
    fig, ax = plt.subplots(1, 2, figsize=(9, 10))
    for a, (img, v, lab, sub) in zip(ax, panels):
        a.imshow(img)
        a.axis("off")
        a.set_title(sub, fontsize=11)
        sm = plt.cm.ScalarMappable(cmap="coolwarm", norm=plt.Normalize(v.min(), v.max()))
        fig.colorbar(sm, ax=a, fraction=0.08, shrink=0.55, location="left", pad=0.02, label=lab)
    sub = ("Temperature mapping (left) and duct bowing (right, magnified), as VTB hex_duct_linear"
           if bows else "Temperature mapping (left) and deformed shape (right, magnified): no bowing")
    sub += "\nview across the bowing plane: the bowing direction points to the right"
    finish(fig, title, sub, top=0.93).savefig(path, dpi=130)
    plt.close(fig)
    print(f"[INFO] {path}")


def s_heights(res):
    """Heights of the along-s figures: the max von Mises, and mid-height."""
    fr = res["frame"]
    if not fr["is_3d"]:
        return {"section": 0.0}
    zc = fr["cells"]["z"]
    z_vm = zc[np.argmax(res["vm"])]
    z_mid = zc[nearest(zc, fr["z0"] + fr["H"] / 2)][0]
    out = {"zmaxvm": z_vm}
    if abs(z_mid - z_vm) > 1e-9:
        out["zmid"] = z_mid
    return out


def save_all(runs, out, prefix, title, zs=None, vtb_3d=True, levels=None):
    """Every figure of ``runs`` as ``out/<prefix><figure>.png``, titled ``title``.
    With ``levels`` {name: z} the along-s figures are along_s_<group>.png at
    those heights instead of along_s_<tag>.png at s_heights."""
    os.makedirs(out, exist_ok=True)
    r0 = runs[0][1]
    figs = []
    if r0["frame"]["is_3d"]:
        zs = stations(r0, zs)
        if vtb_3d:
            fig_vtb_3d(r0, title, os.path.join(out, f"{prefix}vtb_temperature_bowing.png"))
        figs += [("vtb_bowing", fig_beam(runs, zs, title, "w")),
                 ("curvature", fig_beam(runs, zs, title, "kappa")),
                 ("displacement_z", fig_displacement(runs, title)),
                 ("stress_z", fig_stress_z(runs, title))]
    if levels:
        for group, keys in ALONG_S_GROUPS:
            figs.append((f"along_s_{group}", fig_along_s_levels(runs, levels, keys, title)))
    else:
        for tag, z in s_heights(r0).items():
            figs.append((f"along_s_{tag}", fig_along_s(runs, z, title)))
    figs.append(("max_stress", fig_max_table(runs, title)))
    for name, fig in figs:
        path = os.path.join(out, f"{prefix}{name}.png")
        fig.savefig(path, dpi=130)
        plt.close(fig)
        print(f"[INFO] {path}")
    summary = {"max_stresses": {lab: max_stresses(r) for lab, r in runs}}
    if r0["frame"]["is_3d"]:
        summary["stations"] = beam_table(runs, zs)
    with open(os.path.join(out, f"{prefix}summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    return summary
