# Chromium Young's modulus as a symbolic E(T) material card
"""
Chromium Young's modulus E(T) as a UFL expression.

A card opts in via ``E: materials.chromium_E.E``
- spine resolves the function and builds lmbda/G as UFL expressions
  in the live temperature field (see spine.initialize_fields).

Correlation from OPERA-HPC D2.1 / TRANSURANUS (comment in chromium.yaml):
    E(T) = (291100.0 - 27.6 * T - 0.025 * (T * T)) * 1e6  Pa   (T in K)
"""

def E(T):
    """Chromium Young's modulus E(T) (Pa) as a UFL expression in T (K)"""
    return (291100.0 - 27.6 * T - 0.025 * (T * T)) * 1e6