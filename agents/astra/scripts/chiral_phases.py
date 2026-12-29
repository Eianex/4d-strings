"""Right Ramond minima. Remove all phases common to a fixed sector."""

from collections import Counter
from itertools import product

A = (0, 0, 1, -1)
B = (0, 1, 1, -2)


def minima(k, w):
    # h = 2 p odd. Minimize |p + k w / 6| coordinate by coordinate.
    base = 2 * ((-k * w) // 6)
    opts = (base - 1, base + 1)
    dist = min(abs(3 * h + k * w) for h in opts)
    return [h for h in opts if abs(3 * h + k * w) == dist]


def helicities(weights, k, spin=0):
    """Two counters of residual sixth-root charges for the chosen spin lattice."""
    assert weights[0] == 0 and sum(weights) % 2 == 0
    plus, minus = Counter(), Counter()
    for h in product(*(minima(k, w) for w in weights)):
        if sum(h) % 4 != 2 * spin:
            continue
        charge = sum(a * b for a, b in zip(h, weights, strict=True)) // 2 % 6
        (plus if h[0] > 0 else minus)[charge] += 1
    return plus, minus


def index(weights, k, spin=0):
    plus, minus = helicities(weights, k, spin)
    return tuple(plus[j] - minus[j] for j in range(6))
