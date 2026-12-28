"""R2425. Exact leading powers and horizontal characters at a fixed insertion."""

from fractions import Fraction as F
from itertools import product


def theta(m, c=0, scale=3, half=0):
    """Two lowest (q exponent, insertion exponent) pairs of one theta.

    The centre is -m/scale. The nearest two integers are inside this
    window for every characteristic used below.
    """
    offset = F(c, 3) + half
    centre = -F(m, scale) - offset
    start = centre.numerator // centre.denominator
    return sorted(
        (scale * x * x / 2 + m * x, m * x)
        for i in range(start - 1, start + 3)
        for x in [i + offset]
    )[:2]


def letter(m, k):
    """First two terms of the three-factor sum over j, no spin weight."""
    terms = []
    for j in range(3):
        factors = [theta(x, (j + i * k) % 3) for i, x in enumerate(m)]
        for row in product(*factors):
            terms.append(tuple(map(sum, zip(*row, strict=True))))
    terms.sort()
    assert terms[2][0] > terms[1][0]
    return terms[:2]


def spin(m):
    """Fourth power of the odd theta divided by the even theta, times 1/3."""
    (n, r), (n1, _) = theta(m / 2, scale=1, half=F(1, 2))
    (d, s), (d1, s1) = theta(m, scale=1)
    assert n1 - n >= F(1, 3)
    return (4 * n - d, 4 * r - s), (d1 - d, s1 - s)


def plane_heads(c):
    """A2 theta with source (alpha1+alpha2)/3, translated by tau."""
    # Complete squares in the simple-root basis. For omitted terms a
    # shifted coordinate has magnitude >= 3, giving energy >= 9/2 - 1/9.
    rows = []
    for i, j in product(range(-4, 5), repeat=2):
        a, b = i + F(2 * c, 3), j + F(c, 3)
        r = (a + b) / 3
        rows.append((a * a - a * b + b * b + r, r))
    return sorted(rows)[:2]


def diagnostic(y, real=0.125, z=0.21 + 0.12j, sign=1):
    """Three unnormalized Fourier sums in the pinned kernel of R2421."""
    import astra_ref19 as kernel
    import numpy as np
    from agents.astra.scripts.twisted_curvature import curvature

    tau = real + 1j * y
    b = np.arange(-1, 2)
    q = kernel.reduced(z + sign * tau + b, tau)
    v = curvature(q, 14) * kernel.FAC / 3
    return np.exp(-2j * np.pi * np.outer(b + 1, b) / 3) @ v


if __name__ == "__main__":
    for height in (4, 5, 6, 7):
        print(height, diagnostic(height))


def strip_heads(m, k, transverse=False):
    """Minimize 6E+R in the central half-strip, keeping all ties."""
    rows = []
    for j in range(3):
        for ns in product(range(-2, 3), repeat=3):
            x = [F(3 * n + (j + k * i) % 3, 3) for i, n in enumerate(ns)]
            if transverse and sum(x):
                continue
            e = F(3, 2) * sum(t * t for t in x)
            r = sum(t * v for t, v in zip(x, m, strict=True))
            rows.append((6 * e + r, e, r))
    return sorted(rows)[:3]
