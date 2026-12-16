# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: eigenstrain hook of the SUS316 card of the Joyo 3D case
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Eigenstrain of SUS316 for the 3D Joyo case, the form of materials.steel_1515Ti_Tdep.eigenstrain: the isotropic thermal
strain of materials.steel_SUS316_Tdep.thermal_strain (-), (eta(T) - eta(T_ref)) / (1 + eta(T_ref)), times the identity.
"""

import ufl

from z3st.materials.steel_SUS316_Tdep import thermal_strain


def eigenstrain(T, material, model=None, dim=3):
    """Eigenstrain eps* (-) = thermal_strain(T, T_ref) I, T in K (UFL), T_ref (K) from the card; zero if T is None."""
    I = ufl.Identity(dim)
    if T is None:
        return 0.0 * I
    return thermal_strain(T, float(material["T_ref"])) * I
