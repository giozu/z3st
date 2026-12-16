#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Joyo S8-S10: mean absolute error, shared by the 1D (beam_EB, beam_ET) and 3D comparisons
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
mae(a, b): mean absolute error between two profiles on the same stations.
"""

import numpy as np


def mae(a, b):
    """
    MAE = (1/n) sum_i |a_i - b_i|, in the unit of a and b (e.g. mm for D(z)).

    a, b: arrays of the same shape, one value per station (a model, b the reference or the measurement).
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        raise ValueError(f"mae: shapes {a.shape} and {b.shape} differ")
    return float(np.mean(np.abs(a - b)))


def _test():
    assert mae([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]) == 0.0
    assert mae([0.0, 2.0], [1.0, 0.0]) == 1.5
    try:
        mae([1.0], [1.0, 2.0])
    except ValueError:
        return
    raise AssertionError("shape mismatch not caught")


if __name__ == "__main__":
    _test()
    print("mae: ok")
