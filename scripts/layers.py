"""Comparison only. Optimize over independent magnetized square-lattice layers."""

import numpy as np
from math import log, cosh, sinh, pi

sines = np.sin(pi * (np.arange(20000) + 0.5) / 20000)


def pressure(k):
    u = 2 * sinh(2 * k) / cosh(2 * k) ** 2
    return log(2 * cosh(2 * k)) + 0.5 * np.mean(
        np.log((1 + np.sqrt(1 - (sines * u) ** 2)) / 2)
    )


def trial(j, k):
    h = 1e-5
    energy = (pressure(k + h) - pressure(k - h)) / (2 * h)
    m2 = max(0, 1 - sinh(2 * k) ** (-4)) ** 0.25
    return pressure(k) + (j - k) * energy + j * m2


if __name__ == "__main__":
    for j in [0.20, 0.2216546, 0.25, 0.30]:
        # Search the magnetized branch and compare with the uncoupled trial at k=j.
        lo, hi = 0.4407, 0.8
        for _ in range(40):
            a, b = (2 * lo + hi) / 3, (lo + 2 * hi) / 3
            if trial(j, a) < trial(j, b):
                lo = a
            else:
                hi = b
        print(j, max((trial(j, k), k) for k in [j, (lo + hi) / 2]))
