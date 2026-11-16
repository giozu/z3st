# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Fuel swelling as a state-dependent eigenstrain.

A fuel material card names one of these via ``eigenstrain:
materials.fuel_swelling.<name>``; ``spine.load_materials`` resolves it to
``_eigenstrain_func`` and ``MechanicalModel.eigenstrain`` adds its return to the
total inelastic strain ε*.

Signature::

    fn(T, material, model=None, dim=3) -> UFL tensor (dim x dim)

- ``T``        : temperature field (UFL) or None.
- ``material`` : the material card dict (read parameters from it).
- ``model``    : the solver/spine — carries the accumulated burnup field
                 ``model.burnup`` (MWd/kgU), written by ``spine.update_state``.
- ``dim``      : eigenstrain tensor dimension (3 for axisymmetric/2d/3d).

"""

import dolfinx
import ufl
from petsc4py import PETSc

def solid_gas_densification(T, material, model=None, dim=3):
    """Combined solid + gaseous swelling and early-life densification.

        ΔV/V = rate_s · bu                                        (solid FP)
             + rate_g · bu · S(T)                                 (gaseous FP)
             - d0 · (1 - exp(- bu / bu_d))                        (densification)
        ε*   = (ΔV/V) / 3 · I

    - Solid swelling: as :func:`solid_swelling` (card ``swelling_rate``).
    - Gaseous swelling: activates with temperature through a smooth sigmoid 
      S(T) = 1/(1 + exp(−(T − T_on)/w)).
      Cards ``gas_swelling_rate``, ``gas_T_onset``, ``gas_T_width``.
    - Densification: Cards ``densification_dv``and ``densification_bu``. 

    All terms are UFL expressions in the burnup field (and T); both are fixed
    coefficients w.r.t. the displacement unknown.
    """
    I = ufl.Identity(dim)
    bu = getattr(model, "burnup", None)
    if bu is None:
        return 0.0 * I

    rate_s = float(material.get("swelling_rate", 7.0e-4))
    rate_g = float(material.get("gas_swelling_rate", 4.0e-4))
    T_on = float(material.get("gas_T_onset", 1200.0))
    width = float(material.get("gas_T_width", 150.0))
    d0 = float(material.get("densification_dv", 0.010))
    bu_d = float(material.get("densification_bu", 2.0))

    dv_solid = rate_s * bu
    if T is None:
        dv_gas = 0.0 * bu
    else:
        S = 1.0 / (1.0 + ufl.exp(-(T - T_on) / width))
        dv_gas = rate_g * bu * S
    dv_dens = -d0 * (1.0 - ufl.exp(-bu / bu_d))

    return ((dv_solid + dv_gas + dv_dens) / 3.0) * I


def alpha_lattice_swelling(T, material, model=None, dim=3):
    """Lattice swelling of spent fuel from alpha self-irradiation damage.

        Δa/a0 = A · (1 − exp(−B · dpa))
        ε*    = (Δa/a0) · I

    The lattice parameter grows with the displacement dose accumulated after
    discharge and saturates. Defaults are the best-estimate correlation of
    Raynaud and Einziger, A = 3.528e-3 and B = 8.492; their upper limit is
    A = 4.642e-3 and B = 28.077 (as reported by Konarski et al., J. Nucl. Mater.
    555 (2021) 153138, Eqs. 7 and 8). The correlation is for UO2.

    Cards:

    - ``alpha_dose``            dose in dpa: a scalar, or one value per time step
                                (the history is supplied by the user, e.g. from
                                the helium produced by alpha decay);
    - ``lattice_swelling_max``  A (default 3.528e-3);
    - ``lattice_swelling_rate`` B (default 8.492).

    The dose is uniform in the material. It enters as a Constant that is reset
    to the value of the current step whenever the mechanical forms are rebuilt,
    i.e. once per time step.
    """
    I = ufl.Identity(dim)
    dose = material.get("alpha_dose")
    if dose is None or model is None:
        return 0.0 * I

    if isinstance(dose, (list, tuple)):
        step = int(getattr(model, "current_step", 0))
        value = float(dose[min(step, len(dose) - 1)])
    else:
        value = float(dose)

    const = material.get("_alpha_dose_const")
    if const is None:
        const = dolfinx.fem.Constant(model.mesh, PETSc.ScalarType(value))
        material["_alpha_dose_const"] = const
    const.value = value

    a_max = float(material.get("lattice_swelling_max", 3.528e-3))
    rate = float(material.get("lattice_swelling_rate", 8.492))
    return a_max * (1.0 - ufl.exp(-rate * const)) * I
