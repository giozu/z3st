# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
One-dimensional reference solution of a layered hollow sphere under irradiation.

Independent of the finite-element code: the verification cases of coated fuel
particles compare Z3ST with it. Spherical symmetry, bonded layers, pressure on
the inner and outer surfaces. Each layer is elastic and isotropic and may carry

- an inelastic strain with different radial and tangential components, given
  as a function of the fast fluence (irradiation-induced dimensional change);
- a thermal strain alpha (T - T0);
- irradiation creep, linear in stress, with a creep Poisson ratio nu_c:

      d eps_r / d Phi = K (sigma_r - 2 nu_c sigma_t)
      d eps_t / d Phi = K ((1 - nu_c) sigma_t - nu_c sigma_r)

The fluence Phi is the time-like variable. Linear elements in the radius, one
stress per element; theta-method in the fluence (theta = 0.5, second order, is
the default; theta = 1 is backward Euler). The creep law is linear, so each
step is one linear solve.

``python -m z3st.utils.layered_sphere`` checks the solver against the analytic
values printed in IAEA-TECDOC-1674, Section 9.2.3, for cases 3, 4a and 4b.
"""

import numpy as np


def solve(layers, fluence, p_in, p_out=0.0, T=None, T0=None, n_el=60, theta=0.5):
    """Stress history of the layered sphere.

    layers   list of dicts, inner layer first, with keys
               r_in, r_out  radii (m)
               E, nu        elastic constants (Pa, -); E may be a function of
                            the fluence
               K            creep coefficient (1/Pa per n/m2), a number or a
                            function of the temperature; default 0
               nu_c         creep Poisson ratio, default 0.5
               strain       function Phi -> (eps_r, eps_t), inelastic strain at
                            the fluence Phi; default none
               alpha        thermal expansion coefficient (1/K), default 0
    fluence  increasing array of fluences (n/m2); the first is the start, where
             the solution is elastic. A single value gives the elastic solution.
    p_in, p_out  pressures (Pa) on the inner and outer surface: numbers or
             functions of the fluence
    T, T0    temperature as a function of the fluence, and the stress-free
             temperature (K); needed only with alpha or K(T)
    n_el     elements per layer

    Returns (r, sigma_r, sigma_t, layer): element mid radii (n,), the stresses
    (len(fluence), n) in Pa and the layer index of each element (n,).
    """
    fluence = np.atleast_1d(np.asarray(fluence, float))
    f_of = lambda v: v if callable(v) else (lambda _phi: v)
    p_in, p_out = f_of(p_in), f_of(p_out)

    nodes, lay = [layers[0]["r_in"]], []
    for i, L in enumerate(layers):
        nodes += list(np.linspace(L["r_in"], L["r_out"], n_el + 1)[1:])
        lay += [i] * n_el
    nodes, lay = np.array(nodes), np.array(lay)
    n = len(lay)
    h, rm = np.diff(nodes), 0.5 * (nodes[1:] + nodes[:-1])
    get = lambda key, default=0.0: np.array([layers[i].get(key, default) for i in lay], float)
    nu, nu_c, alpha = get("nu"), get("nu_c", 0.5), get("alpha")

    def stiffness(phi):
        """Per element, on the pair (radial, tangential): sigma = C (eps - eps_inelastic)."""
        E = np.array([E(phi) if callable(E) else E for E in (layers[i]["E"] for i in lay)], float)
        lam, G = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
        C = np.empty((n, 2, 2))
        C[:, 0, 0], C[:, 0, 1], C[:, 1, 0], C[:, 1, 1] = lam + 2 * G, 2 * lam, lam, 2 * lam + 2 * G
        return C

    M = np.empty((n, 2, 2))  # creep rate = K M sigma
    M[:, 0, 0], M[:, 0, 1], M[:, 1, 0], M[:, 1, 1] = 1.0, -2 * nu_c, -nu_c, 1 - nu_c
    # eps = B u_e on the two nodes of the element; virtual work weights (1, 2) r^2 h.
    B = np.zeros((n, 2, 2))
    B[:, 0, 0], B[:, 0, 1] = -1 / h, 1 / h
    B[:, 1, 0] = B[:, 1, 1] = 0.5 / rm
    W = np.array([1.0, 2.0])[None, :, None] * (rm**2 * h)[:, None, None]

    def creep_K(phi):
        Tn = T(phi) if T is not None else None
        return np.array([K(Tn) if callable(K) else K for K in (layers[i].get("K", 0.0) for i in lay)], float)

    def imposed(phi):
        """Dimensional change plus thermal strain, (n, 2)."""
        e = np.zeros((n, 2))
        for i, L in enumerate(layers):
            if "strain" in L:
                e[lay == i] = L["strain"](phi)
        if T is not None:
            e += (alpha * (T(phi) - T0))[:, None]
        return e

    def step(D, e0, phi):
        """Displacement for sigma = D eps - e0 (e0 already a stress), then sigma."""
        Ke = np.einsum("eji,ejk,ekl->eil", B, W * D, B)
        fe = np.einsum("eji,ej->ei", B, W[:, :, 0] * e0)
        Kg, f = np.zeros((n + 1, n + 1)), np.zeros(n + 1)
        idx = np.arange(n)
        for a in (0, 1):
            np.add.at(f, idx + a, fe[:, a])
            for b in (0, 1):
                np.add.at(Kg, (idx + a, idx + b), Ke[:, a, b])
        f[0] += p_in(phi) * nodes[0] ** 2
        f[-1] -= p_out(phi) * nodes[-1] ** 2
        u = np.linalg.solve(Kg, f)
        eps = np.einsum("eij,ej->ei", B, np.stack([u[:-1], u[1:]], axis=1))
        return np.einsum("eij,ej->ei", D, eps) - e0

    eps_cr = np.zeros((n, 2))
    C = stiffness(fluence[0])
    sig = step(C, np.einsum("eij,ej->ei", C, imposed(fluence[0])), fluence[0])
    out = [sig]
    for phi0, phi1 in zip(fluence[:-1], fluence[1:]):
        d = phi1 - phi0
        K0, K1, C = creep_K(phi0), creep_K(phi1), stiffness(phi1)
        # (I + theta d K1 C M) sigma1 = C (eps1 - imposed1 - eps_cr0 - (1 - theta) d K0 M sigma0)
        A = np.linalg.inv(np.eye(2) + (theta * d * K1)[:, None, None] * (C @ M))
        explicit = ((1 - theta) * d * K0)[:, None] * np.einsum("eij,ej->ei", M, sig)
        e0 = np.einsum("eij,ej->ei", A @ C, imposed(phi1) + eps_cr + explicit)
        sig1 = step(A @ C, e0, phi1)
        eps_cr = eps_cr + explicit + (theta * d * K1)[:, None] * np.einsum("eij,ej->ei", M, sig1)
        sig = sig1
        out.append(sig)
    out = np.array(out)
    return rm, out[:, :, 0], out[:, :, 1], lay


def at_inner_surface(r, values, layer_index, layer):
    """Values (..., n) extrapolated linearly to the inner surface of a layer."""
    i = np.flatnonzero(layer_index == layer)[:2]
    r_in = r[i[0]] - 0.5 * (r[i[1]] - r[i[0]])
    slope = (values[..., i[1]] - values[..., i[0]]) / (r[i[1]] - r[i[0]])
    return values[..., i[0]] + slope * (r_in - r[i[0]])


def polynomial_strain(radial, tangential, unit=1.0e25):
    """Dimensional change from a strain rate given as a polynomial of the fluence.

    ``radial`` and ``tangential`` are the coefficients A0, A1, ... of the rate
    d eps / d x = sum A_i x^i, with x the fluence in ``unit`` (n/m2). Returns
    the function Phi -> (eps_r, eps_t), the integral from zero.
    """
    integral = lambda A, x: sum(a * x ** (i + 1) / (i + 1) for i, a in enumerate(A))
    return lambda phi: (integral(radial, phi / unit), integral(tangential, phi / unit))


# --. a Z3ST particle case against the reference --..


def _hook(path):
    """A card hook "module.func" as a function."""
    import importlib

    module, name = path.rsplit(".", 1)
    try:
        return getattr(importlib.import_module(module), name)
    except ModuleNotFoundError:
        return getattr(importlib.import_module("z3st." + module), name)


def case_history(case_dir, substeps=1, theta=1.0, pressure=None):
    """Reference solution of a particle case, built from its YAML files, and the
    Z3ST result at the written steps.

    With the defaults the reference uses the fluence steps of the case and
    backward Euler, the scheme of Z3ST: the difference is then the error in
    space. With ``substeps=20, theta=0.5`` the reference is converged in the
    fluence, and the difference includes the time-stepping error of the case.

    The case is a quarter disk in the axisymmetric regime with ``radii`` in
    geometry.yaml, pressure on the regions ``inner`` and ``outer``, an optional
    uniform temperature history on a Dirichlet condition, and cards with
    constant E and nu, ``creep_irr_B`` (number or hook B(T)), ``fast_flux`` and
    the ``idc_rate_*`` polynomials.

    Returns a dict: ``names`` of the layers, ``fluence`` (n/m2) of the written
    steps, and for each layer name ``fe[name]`` and ``ref[name]``, the tangential
    stress (Pa) at its inner surface: the mean over the cells of a thin band
    there, and the reference at the same cells. ``surface[name]`` is the
    reference extrapolated to the surface itself, at every time step
    (``fluence_all``).
    """
    import glob
    import os

    import yaml

    from z3st.utils.utils_extract_vtu import extract_field
    from z3st.utils.utils_load import generate_power_history

    load = lambda f: yaml.safe_load(open(os.path.join(case_dir, f)))
    geom, inp, bcs = load("geometry.yaml"), load("input.yaml"), load("boundary_conditions.yaml")
    radii = [float(r) for r in geom["radii"]]
    names = list(inp["materials"])
    cards = [load(inp["materials"][n]) for n in names]
    n_steps = inp["n_steps"]
    times, _, _ = generate_power_history(
        inp["time"], inp["lhr"], n_steps=n_steps if isinstance(n_steps, list) else n_steps - 1, filename=None
    )
    times = np.asarray(times, float)
    flux = max(float(c.get("fast_flux", 0.0)) for c in cards)
    phi = flux * times

    def history(bc_list, region, key, default):
        """A boundary value as a function of the fluence (linear between the steps)."""
        value = next((bc[key] for bc in bc_list if bc.get("region") == region and key in bc), default)
        if isinstance(value, list):
            v = np.array(value, float)
            return lambda x: np.interp(x, phi, v)
        return lambda x: float(value)

    mech = bcs["mechanical"]
    p_in = history(mech[names[0]], "inner", "traction", 0.0)
    if pressure is not None:  # inner pressure (Pa) against the fluence, in place of the listed traction
        p_in = lambda x: -pressure(x)
    p_out = history(mech[names[-1]], "outer", "traction", 0.0)
    thermal = [bc for bc_list in (bcs.get("thermal") or {}).values() for bc in bc_list]
    T = history(thermal, "outer", "temperature", None) if thermal else None

    layers = []
    for i, c in enumerate(cards):
        L = dict(r_in=radii[i], r_out=radii[i + 1], E=float(c["E"]), nu=float(c["nu"]))
        if T is not None:
            L["alpha"] = float(c.get("alpha", 0.0))
        if "creep_irr_B" in c:
            try:
                L["K"] = float(c["creep_irr_B"])
            except ValueError:
                L["K"] = lambda Tn, fn=_hook(c["creep_irr_B"]), card=c: float(fn(Tn, card))
        if "idc_rate_radial" in c:
            L["strain"] = polynomial_strain(c["idc_rate_radial"], c["idc_rate_tangential"])
        layers.append(L)

    # Reference on a grid `substeps` times finer than that of the case.
    fine = np.concatenate([[phi[0]]] + [np.linspace(a, b, substeps + 1)[1:] for a, b in zip(phi[:-1], phi[1:])])
    r, _, st, lay = solve(
        layers, fine, lambda x: -p_in(x), lambda x: -p_out(x),
        T=T, T0=float(cards[0].get("T_ref", 0.0)) if T is not None else None, theta=theta,
    )
    st = st[::substeps] if len(phi) > 1 else st

    files = sorted(glob.glob(os.path.join(case_dir, "output", "fields*.vtu")))
    steps = [int(f[-8:-4]) if f[-9] == "_" else 0 for f in files]
    out = dict(names=names, fluence=phi[steps], fluence_all=phi, fe={n: [] for n in names}, ref={n: [] for n in names})
    out["surface"] = {n: at_inner_surface(r, st, lay, i) for i, n in enumerate(names)}
    for f, k in zip(files, steps):
        x, z, _, S = extract_field(f, field_name="Stress (cells)")
        rho, tt = np.hypot(x, z), S.reshape(-1, 3, 3)[:, 1, 1]
        for i, n in enumerate(names):
            band = (rho > radii[i]) & (rho < radii[i] + 0.1 * (radii[i + 1] - radii[i]))
            out["fe"][n].append(tt[band].mean())
            out["ref"][n].append(np.interp(rho[band], r[lay == i], st[k][lay == i]).mean())
    for key in ("fe", "ref"):
        out[key] = {n: np.array(v) for n, v in out[key].items()}
    return out


def history_error(h, name):
    """Largest difference between Z3ST and the reference over the written steps,
    relative to the largest reference stress of the history."""
    return float(np.max(np.abs(h["fe"][name] - h["ref"][name])) / np.max(np.abs(h["ref"][name])))


def plot_history(h, path, title=""):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"ipyc": "#0072B2", "sic": "#D55E00", "opyc": "#009E73"}
    fig, axes = plt.subplots(1, len(h["names"]), figsize=(5 * len(h["names"]), 4.2), squeeze=False)
    for ax, n in zip(axes[0], h["names"]):
        ax.plot(h["fluence_all"] / 1e25, h["surface"][n] / 1e6, "-", color="k", lw=1, label="1D reference, at the surface")
        ax.plot(h["fluence"] / 1e25, h["fe"][n] / 1e6, "o", color=colors.get(n, "0.3"), ms=4, mfc="none", label="Z3ST, band at the surface")
        ax.set_xlabel(r"Fast fluence ($10^{25}$ n/m$^2$)")
        ax.set_ylabel("Tangential stress (MPa)")
        ax.set_title(f"inner surface of {n}", fontsize=9)
        ax.grid(True, linestyle="--", alpha=0.7)
        ax.legend(fontsize=8)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    # IAEA-TECDOC-1674, Tables 9.4 and 9.6: IPyC 40 um on SiC 35 um, inner radius 350 um.
    K_PYC = 2.715e-4 / 1e6 / 1e25  # (1/Pa per n/m2)
    pyc = dict(r_in=350e-6, r_out=390e-6, E=3.96e10, nu=0.33)
    sic = dict(r_in=390e-6, r_out=425e-6, E=3.70e11, nu=0.13)
    inner = lambda layers, phi, **kw: [
        at_inner_surface(*((res := solve(layers, phi, 25e6, 0.1e6, **kw))[0], res[2][-1], res[3], i)) / 1e6
        for i in (0, 1)
    ]
    # Case 3, elastic: 8.8 and 104.4 MPa.
    t = inner([pyc, sic], [0.0])
    assert abs(t[0] - 8.8) < 0.05 and abs(t[1] - 104.4) < 0.05, t
    # Case 4a, isotropic shrinkage -0.005 per 1e25 n/m2, no creep. The exact Lame solution
    # with an eigenstrain of -0.015 gives 928.23 and -847.19 MPa at 3e25 n/m2; the report
    # prints 926.80 and -845.71 MPa, 0.15 % lower in both layers.
    shrink = polynomial_strain([-0.005], [-0.005])
    t = inner([dict(pyc, strain=shrink), sic], [0.0, 3e25])
    assert abs(t[0] - 928.23) < 0.01 and abs(t[1] + 847.19) < 0.01, t
    assert abs(t[0] - 926.80) < 2.0 and abs(t[1] + 845.71) < 2.0, t
    # Case 4b, creep only: the pyrocarbon relaxes to -25 MPa, the carbide carries 139.34 MPa.
    t = inner([dict(pyc, K=K_PYC), sic], np.linspace(0.0, 3e25, 601))
    assert abs(t[0] + 25.0) < 0.05 and abs(t[1] - 139.34) < 0.05, t
    print("layered_sphere.py: checks passed")
