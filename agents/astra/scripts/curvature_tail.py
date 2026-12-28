"""R2423. Compare two cutoffs in inverse height, without assuming a decay law."""

import numpy as np
from agents.astra.scripts.twisted_curvature import integrate, polar


def horizontal(y, n, cap, count):
    """Average over real parts using reflection and equal subdivisions."""
    return np.mean(
        [polar(x + 1j * y, n, cap, centered=True) for x in (np.arange(count) + 0.5) / (2 * count)]
    )


def band(mean, start, stop, order=4):
    """Integral of mean(y) dy/y², with u = 1/y."""
    if not 0 < start < stop:
        raise ValueError("need increasing positive heights")
    g, w = np.polynomial.legendre.leggauss(order)
    half = (1 / start - 1 / stop) / 2
    mid = (1 / start + 1 / stop) / 2
    return half * np.dot(w, [mean(1 / u) for u in mid + half * g])


def envelope(integral, cutoff, power):
    """Critical C if |mean(y)| <= C/y**power beyond cutoff."""
    if power <= -1 or cutoff <= 0:
        raise ValueError("need integrable exponent and positive cutoff")
    return abs(integral) * (power + 1) * cutoff ** (power + 1)


if __name__ == "__main__":
    print("base", integrate(10, 4, 3.2, 8, centered=True)[0])
    for grid in [(8, 7, 3), (6, 7, 6)]:
        print(grid, band(lambda y, grid=grid: horizontal(y, *grid), 3.2, 5))
    for height in [4, 5, 6]:
        print(height, [height * horizontal(height, *mesh) for mesh in [(10, 8, 3), (6, 7, 6)]])
