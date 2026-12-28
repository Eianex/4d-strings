"""One-loop D8 integral in the standard modular domain, R2418 and R2419."""

from collections import defaultdict
from fractions import Fraction
from math import pi

import numpy as np
from scipy.special import expn


def _products(limit):
    # Direct multiplication, independently of the logarithmic recurrence in R2416.
    f = [1] + [0] * limit
    g = f.copy()
    for j in range(1, limit + 1):
        for a, power in [(f, -6 if j % 3 == 0 else 3), (g, -6 if j % 3 == 0 else -9)]:
            for _ in range(abs(power)):
                if power < 0:
                    for k in range(j, limit + 1):
                        a[k] += a[k - j]
                else:
                    for k in range(limit, j - 1, -1):
                        a[k] -= a[k - j]
    return f, g


def coefficients(limit):
    """Integer keys are three times the two exponents. Cut each block by i+j."""
    f, g = _products(limit)
    terms = defaultdict(int)
    for i in range(limit + 1):
        for j in range(limit + 1 - i):
            terms[3 * (i - 1), 3 * j] += 6 * f[i] * g[j]
            if (i - j + 1) % 3 == 0:
                terms[i, j - 1] += 486 * g[i] * f[j]
    return {key: v for key, v in terms.items() if v}


def bounds(limit):
    """Pointwise majorants before common angular factors, limit at least 3."""
    if limit < 3:
        raise ValueError("Both leading off-diagonal terms must be included")
    diagonal = off = Fraction()
    for (left, right), v in coefficients(limit).items():
        k = abs(left - right) // 3
        if k == 1 and v > 0 or k == 0 and v < 0:
            continue
        assert left + right >= 0
        size = abs(v) * Fraction(1, 6) ** (left + right)
        if k:
            off += size
        else:
            diagonal += size
    tail = Fraction((6 * 6**3 + 486 * 6) * 3**14, 2 ** (limit + 1))
    return diagonal, off, tail


def integral(limit=96, nodes=48):
    """Average over the real part first. Keep five separate, domain-dependent pieces."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    t = (x + 1) / 4
    y = np.sqrt(1 - t * t)
    weight = w * t / (4 * y**6)
    parts = defaultdict(float)
    for (left, right), v in coefficients(limit).items():
        k = abs(left - right) // 3
        b = 2 * pi * (left + right) / 3
        if k:
            key = "polar" if b < 0 else "other_off"
            angular = -np.sin(2 * pi * k * t) / (pi * k)
            strip = 0
        else:
            key = "massless" if not left else "integer" if left % 3 == 0 else "fractional"
            angular = 1 - 2 * t
            strip = expn(5, b)
        parts[key] += float(v * (weight @ (angular * np.exp(-b * y)) + strip))
    return dict(parts)


if __name__ == "__main__":
    pieces = integral()
    print(pieces)
    print("V8 / Ms^8", -sum(pieces.values()) / (2 * (2 * pi) ** 8))
    print("diagonal, off-diagonal and tail bounds", *map(float, bounds(96)))
