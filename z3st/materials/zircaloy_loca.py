# High-temperature phase fraction y_s(T, H) for Zircaloy (OPERA-HPC D2.1, Eq. 11)

import numpy as np
import ufl


def y_beta(T, material):
    """Volume fraction of beta-phase y_s in Zircaloy during alpha -> beta transition.
    T (temperature)         [K]
    H (hydrogen content)    [wppm]
    """
    H = float(material.get("hydrogen_content", 0.0))
    T_mid = 1159.0 - 0.096 * H
    delta_T = 44.0 - 0.026 * H
    
    return 0.5 * (1.0 + ufl.tanh((T - T_mid) / delta_T))


# Burst criteria (Pastore et al. 2021), for post-processing with numpy.
OVERSTRAIN = 0.336  # true hoop strain at burst (= 40 % engineering), Eq. 10


def erbacher_burst_stress(T, y):
    """Erbacher overstress limit σ_b (Pa) for fresh cladding (η = η0), T in K,
    y the beta fraction: σ_b = a exp(-b T), ln a and b interpolated
    alpha -> 50/50 (y = 0.5) -> beta (Pastore et al. 2021, Eq. 12, Table 3)."""
    y = np.asarray(y, dtype=float)
    w_lo, w_hi = np.minimum(2.0 * y, 1.0), np.maximum(2.0 * y - 1.0, 0.0)
    ln_a = (1 - w_hi) * ((1 - w_lo) * np.log(830.0) + w_lo * np.log(3000.0)) + w_hi * np.log(2300.0)
    b = (1 - w_hi) * ((1 - w_lo) * 1e-3 + w_lo * 3e-3) + w_hi * 3e-3
    return 1e6 * np.exp(ln_a - b * np.asarray(T, dtype=float))
