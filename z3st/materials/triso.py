# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: properties of the layers of a coated fuel particle
# Author: Giovanni Zullo
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Properties of the layers of a TRISO coated fuel particle: oxide kernel, porous
pyrocarbon buffer, dense pyrocarbon (IPyC, OPyC) and silicon carbide.

Source of every correlation: G.K. Miller et al., "PARFUME Theory and Model
Basis Report", INL/EXT-08-14497 Rev. 1 (2018), Chapter 7. Equation and table
numbers below are those of the report. The report gives the stated range of the
material models as 600-1300 C and fluence up to 3.96e25 n/m2 (E > 0.18 MeV).

Each function takes the temperature in K and works both on a UFL expression
(the material card) and on numbers (the checks at the bottom, post-processing).

The fast fluence (E > 0.18 MeV) comes from the field ``model.fluence`` (n/m2),
which Z3ST accumulates from the ``fast_flux`` of the card.

Elastic and thermal properties of the dense pyrocarbon are isotropic: the
report gives separate radial and tangential moduli and expansion coefficients
as functions of the Bacon anisotropy factor, and the functions below are their
common value at BAF = 1. The irradiation-induced dimensional change is the
isotropic one of the report unless the card gives the radial and tangential
strain rates itself (``idc_rate_radial``, ``idc_rate_tangential``).
"""

import numpy as np
import ufl
from ufl.core.expr import Expr


def _clip(x, lo, hi):
    if isinstance(x, Expr):
        return ufl.max_value(lo, ufl.min_value(x, hi))
    return np.clip(x, lo, hi)


def _exp(x):
    return ufl.exp(x) if isinstance(x, Expr) else np.exp(x)


def _where(x, threshold, below, above):
    """`below` where x < threshold, `above` elsewhere."""
    if isinstance(x, Expr):
        return ufl.conditional(ufl.lt(x, threshold), below, above)
    return np.where(x < threshold, below, above)


def _pyc_E(T, rho, fluence):
    """Eq. (7-4), which is Eq. (7-2) and (7-3) at BAF = 1 and Lc = 45 angstrom.

    rho in kg/m3, fluence in 1e25 n/m2 (E > 0.18 MeV), held at 3.96 above it.
    The report states psi as the unit of Eq. (7-4); the prefactor is the
    E0 = 25.5 GPa of Eq. (7-2) and (7-3), and GPa is used here.
    """
    phi = _clip(fluence, 0.0, 3.96)
    return 25.5e9 * (0.384 + 0.324 * rho / 1000.0) * (1 + 0.23 * phi) * (1 + 0.00015 * (T - 293.15))


def _fluence(material, model):
    """Fast fluence in 1e25 n/m2: the field of the run, or the card constant
    ``fluence`` (default 0) when there is no field."""
    field = getattr(model, "fluence", None)
    return float(material.get("fluence", 0.0)) if field is None else field / 1.0e25


def pyc_E(T, material, model=None):
    """Young's modulus (Pa) of pyrocarbon, dense or porous, from the card density
    and the fluence."""
    return _pyc_E(T, float(material["rho"]), _fluence(material, model))


def pyc_creep_coefficient(T, material):
    """Irradiation creep coefficient of pyrocarbon, Eq. (7-16), in 1/Pa per n/m2:
    strain per unit stress and unit fast fluence. Held at its 600 C and 1350 C
    values outside that range. Poisson's ratio in creep is 0.5 (Section 7.1.3.1),
    which is the deviatoric flow of the Z3ST creep model.

    ``creep_amplification`` on the card multiplies it (the CREEPAMP input of the
    report; the IAEA CRP-6 benchmark uses 2).
    """
    Tc = _clip(T - 273.15, 600.0, 1350.0)
    K = (1 + 2.38 * (1.9 - float(material["rho"]) / 1000.0)) * (2.193e-4 - 4.85e-7 * Tc + 4.0147e-10 * Tc**2)
    return float(material.get("creep_amplification", 1.0)) * K * 1.0e-31  # 1e-25 / MPa -> 1 / Pa


def _poly_integral(coefficients, x):
    """Integral from 0 to x of sum A_i x^i."""
    return sum(float(a) * x ** (i + 1) / (i + 1) for i, a in enumerate(coefficients))


# Table 7-2, isotropic rows (BAF = 1), density 1.96 Mg/m3: a1..a4 of Eq. (7-5),
# strain in % against fluence in 1e25 n/m2.
_PYC_ISO = {
    600.0: (-1.24080, 0.00175, 0.08533, -0.01253),
    1032.0: (-1.52390, 0.13048, 0.06299, -0.01072),
    1350.0: (-1.42840, -0.19563, 0.18991, -0.02591),
}
# Table 7-3: isotropic strain (%) at 1100 C and 3.7e25 n/m2 against density (Mg/m3).
_PYC_ISO_RHO = ([1.0, 1.2, 1.4, 1.5, 1.6, 1.8, 1.9, 1.96, 2.0], [-16.15, -13.11, -9.98, -8.93, -6.97, -4.42, -3.41, -2.75, -2.33])
_PHI_MAX = 3.96  # (1e25 n/m2) the strain rates are held at their value here


def pyc_isotropic_strain(T, rho, phi):
    """Irradiation-induced linear strain (-) of isotropic pyrocarbon, Section 7.1.4.

    Eq. (7-5) with the isotropic coefficients of Table 7-2, interpolated linearly
    in temperature between 600, 1032 and 1350 C (extrapolated outside), scaled
    with the density by Eq. (7-6) and Table 7-3; beyond 3.96e25 n/m2 the strain
    grows at the rate it has there. T in K, rho in kg/m3, phi in 1e25 n/m2.

    ponytail: the strain is the polynomial at the current temperature. The report
    integrates the strain rate, which differs when the temperature changes during
    the irradiation: a rate-integrated state field is the upgrade.
    """
    Tc = T - 273.15
    lo, mid, hi = (np.array(_PYC_ISO[t]) for t in (600.0, 1032.0, 1350.0))
    x = _clip(phi, 0.0, _PHI_MAX)
    strain = 0.0
    for i in range(4):
        a = mid[i] + (Tc - 1032.0) * _where(Tc, 1032.0, (mid[i] - lo[i]) / 432.0, (hi[i] - mid[i]) / 318.0)
        rate_at_max = (i + 1) * a * _PHI_MAX**i
        strain = strain + a * x ** (i + 1) + rate_at_max * (phi - x)
    rhos, eps = _PYC_ISO_RHO
    r = rho / 1000.0
    if r < 1.0:
        e = eps[0] + (eps[1] - eps[0]) / 0.2 * (r - 1.0)
    elif r > 2.0:
        e = eps[-1] + (eps[-1] - eps[-3]) / 0.1 * (r - 2.0)
    else:
        e = np.interp(r, rhos, eps)
    return strain / 100.0 * e / eps[7]


def pyc_dimensional_change(T, material, model=None, dim=3):
    """Irradiation-induced dimensional change of pyrocarbon as an eigenstrain
    (card hook ``eigenstrain``), a function of the fluence field.

    With ``idc_rate_radial`` and ``idc_rate_tangential`` on the card the strain
    is anisotropic: each key lists the coefficients A0, A1, ... of the strain
    rate d eps / d x = sum A_i x^i, x being the fluence in 1e25 n/m2 (the form of
    IAEA-TECDOC-1674, Table 9.8), and the strain is its integral from zero.
    Radial means along the line from the centre of the particle, taken at the
    origin of the mesh: e_t I + (e_r - e_t) n n, with n = (r, 0, z) / rho in the
    axisymmetric regime and x / |x| in 3D.

    Without those keys the strain is the isotropic one of the report
    (:func:`pyc_isotropic_strain`) at the density of the card.
    """
    I = ufl.Identity(dim)
    if getattr(model, "fluence", None) is None:
        return 0.0 * I
    phi = model.fluence / 1.0e25
    if "idc_rate_radial" not in material:
        if T is None:
            T = float(material.get("T_initial", material.get("T_ref")))
        return pyc_isotropic_strain(T, float(material["rho"]), phi) * I
    e_r = _poly_integral(material["idc_rate_radial"], phi)
    e_t = _poly_integral(material["idc_rate_tangential"], phi)
    return e_t * I + (e_r - e_t) * _radial_dyad(model)


def _radial_dyad(model):
    """The tensor n n of the radial direction, as a field linear in each cell,
    built once per run. As a formula in the coordinates it would be a rational
    function, which the form compiler integrates with a very high quadrature
    degree; the interpolation error is of the order of the square of the angle
    an element spans."""
    N = getattr(model, "_radial_dyad", None)
    if N is None:
        import dolfinx

        x = ufl.SpatialCoordinate(model.mesh)
        if model.regime == "axisymmetric":
            n = ufl.as_vector([x[0], 0.0, x[1]])
        elif model.regime == "3d":
            n = x
        else:
            raise ValueError("pyc_dimensional_change: anisotropic strain needs regime axisymmetric or 3d.")
        V = dolfinx.fem.functionspace(model.mesh, ("DG", 1, (3, 3)))
        N = dolfinx.fem.Function(V, name="RadialDyad")
        N.interpolate(dolfinx.fem.Expression(ufl.outer(n, n) / ufl.dot(n, n), V.element.interpolation_points))
        N.x.array[:] = np.nan_to_num(N.x.array)  # a node at the centre has no radial direction
        model._radial_dyad = N
    return N


def sic_E(T):
    """Young's modulus (Pa) of SiC, Table 7-1: linear between the tabulated points,
    constant below 25 C and above 1600 C."""
    Tc = T - 273.15
    E = 4.276e11
    for (T0, E0), (T1, E1) in zip(_SIC_E[:-1], _SIC_E[1:]):
        E = E + (E1 - E0) / (T1 - T0) * (_clip(Tc, T0, T1) - T0)
    return E


_SIC_E = [(25.0, 4.276e11), (940.0, 3.752e11), (1215.0, 3.400e11), (1600.0, 1.979e11)]


def sic_k(T):
    """Thermal conductivity (W/m/K) of SiC, Eq. (7-19)."""
    return 17885.0 / T + 2.0


def uo2_k(T):
    """Thermal conductivity (W/m/K) of the UO2 kernel, Eq. (7-17) and (7-18).

    The report uses the same correlation for UCO.
    """
    Tc = T - 273.15
    electronic = 0.0132 * _exp(1.88e-3 * Tc)
    # Eq. (7-18) is Eq. (7-17) with the lattice term frozen at 1650 C.
    return electronic + _where(Tc, 1650.0, 4040.0 / (464.0 + _clip(Tc, -273.15, 1650.0)), 1.9)


def pyc_alpha(T):
    """Thermal expansion coefficient (1/K) of isotropic pyrocarbon, Section 7.2.3.1
    with R = 2/3 (BAF = 1), where radial and tangential values coincide.

    Not a card hook (the card takes a constant alpha): it documents the number
    written in the pyrocarbon cards.
    """
    return 5.0e-6 * (1 + 0.11 * (T - 273.15 - 400.0) / 700.0)


if __name__ == "__main__":
    # Hand values from the equations and tables of the report.
    assert abs(sic_E(293.15) - 4.276e11) < 1 and abs(sic_E(2000.0) - 1.979e11) < 1
    assert abs(sic_E(940.0 + 273.15) - 3.752e11) < 1
    assert abs(sic_E(1077.5 + 273.15) - 3.576e11) < 1  # midway between 940 and 1215 C
    assert abs(sic_k(1273.15) - (17885.0 / 1273.15 + 2.0)) < 1e-12
    assert abs(uo2_k(1273.15) - (0.0132 * np.exp(1.88) + 4040.0 / 1464.0)) < 1e-12
    assert abs(uo2_k(2273.15) - (0.0132 * np.exp(3.76) + 1.9)) < 1e-12
    # 4040 / (464 + 1650) = 1.911: the two branches differ by 0.011 W/m/K at 1650 C.
    assert abs(uo2_k(1923.14) - uo2_k(1923.16)) < 0.02
    assert abs(_pyc_E(293.15, 1900.0, 0.0) - 25.5e9 * 0.9996) < 1
    assert abs(_pyc_E(293.15, 1000.0, 9.0) - 25.5e9 * 0.708 * (1 + 0.23 * 3.96)) < 1
    # Eq. (7-16) at 1000 C and 1.9 Mg/m3: 1.3577e-4 per MPa and 1e25 n/m2; twice that
    # is the 2.715e-4 of IAEA-TECDOC-1674, Table 9.4.
    K = pyc_creep_coefficient(1273.15, {"rho": 1900.0, "creep_amplification": 2.0})
    assert abs(K * 1e31 - 2.7154e-4) < 1e-8
    assert pyc_creep_coefficient(300.0, {"rho": 1900.0}) == pyc_creep_coefficient(873.15, {"rho": 1900.0})
    # Isotropic strain: Eq. (7-5) by hand at 1032 C, 1.96 Mg/m3, 2e25 n/m2 (in %).
    hand = -1.52390 * 2 + 0.13048 * 4 + 0.06299 * 8 - 0.01072 * 16
    assert abs(pyc_isotropic_strain(1305.15, 1960.0, 2.0) * 100 - hand) < 1e-12
    # Table 7-3 gives -2.75 % at 1100 C and 3.7e25 n/m2 for 1.96 Mg/m3: the polynomials give -2.78 %.
    assert abs(pyc_isotropic_strain(1373.15, 1960.0, 3.7) * 100 + 2.75) < 0.05
    # Density scaling, Eq. (7-6), and the constant rate beyond 3.96e25 n/m2.
    ratio = pyc_isotropic_strain(1305.15, 1900.0, 2.0) / pyc_isotropic_strain(1305.15, 1960.0, 2.0)
    assert abs(ratio - 3.41 / 2.75) < 1e-12
    e = [pyc_isotropic_strain(1305.15, 1960.0, x) for x in (3.96, 4.96, 5.96)]
    assert abs((e[2] - e[1]) - (e[1] - e[0])) < 1e-15
    assert abs(_poly_integral([-0.005], 3.0) + 0.015) < 1e-15
    assert abs(pyc_alpha(1273.15) - 5.0e-6 * (1 + 0.11 * 600 / 700)) < 1e-18
    # The same functions as UFL expressions.
    for f in (sic_E, sic_k, uo2_k):
        assert isinstance(f(ufl.constantvalue.FloatValue(1273.15)), Expr)
    print("triso.py: checks passed")
