#!/usr/bin/env python3
"""Sample the frozen symbol of the axial quartic correction on cubes."""
from itertools import product
import numpy as np


def factors(s, k):
    a = 1 - np.cos(k)
    base = 1 - s*s*a + 1j*s*np.sin(k)
    correction = (1-s*s)*(1j*s*np.sin(k)*a/3 - s*s*a*a/6)
    return base, correction


def sample():
    k = np.arange(-16, 17)*np.pi/16
    worst, arg = 0., None
    # Coordinate permutations and reflections are covered by wave symmetry.
    for i, j, m in product(range(7), repeat=3):
        if not (i >= j >= m and 0 < i+j+m <= 6):
            continue
        a, b, c = np.array([i, j, m])*.05
        x, u = factors(a, k[:, None, None])
        y, v = factors(b, k[None, :, None])
        z, w = factors(c, k[None, None, :])
        gain = np.abs(x*y*z + u+v+w)
        p = np.unravel_index(gain.argmax(), gain.shape)
        if gain[p] > worst:
            worst, arg = gain[p], ((a, b, c), k[list(p)]/np.pi)
    print("gain", worst, "displacement and wave/pi", arg)


if __name__ == "__main__":
    sample()
