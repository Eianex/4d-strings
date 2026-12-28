"""Joint visible and hidden signed index in D8, symmetric in four hidden factors.

Orbit entries are (p,q,weak Dynkin label,6Y,number of hidden doublets).
Use one coefficient per individual hidden subset, not their sum.
"""

import math
from fractions import Fraction as F
from itertools import product

import numpy as np
from agents.astra.scripts.chiral_gap import reps


def orbits():
    seen = set()
    for p, q, n, y, m in product(range(3), range(3), range(3), range(-29, 31), range(5)):
        x = (p, q, n, y, m)
        if p + q > 2 or (2 * (p - q) + 3 * n + y + 3 * m) % 6 or x in seen:
            continue
        orb = []
        for _ in range(6):
            orb.append(x)
            a, b, c, d, e = x
            x = b, 2 - a - b, 2 - c, (d + 39) % 60 - 29, 4 - e
        assert x == orb[0] and len(set(orb)) == 6 and len(set(height(t) % 1 for t in orb)) == 1
        seen.update(orb)
        dual = {(b, a, c, (29 - d) % 60 - 29, e) for a, b, c, d, e in orb}
        if dual.intersection(orb):
            continue
        seen.update(dual)
        yield sorted(orb, key=height)


def height(x):
    p, q, n, y, m = x
    return (
        F(p * p + p * q + q * q + 3 * p + 3 * q, 15) + F(n * (n + 2), 16) + F(y * y, 120) + F(m, 4)
    )


def matrix(rr):
    """Odd part of the orbit S matrix; the hidden block sums over column subsets."""

    def su(p, q):
        v = np.array([p + q + 2, q + 1, 0])
        return v - v.mean()

    def entry(x, z):
        p, q, n, y, m = x
        a, b, c, t, h = z
        col = (
            -1j
            * np.linalg.det(np.exp(-2j * np.pi * np.outer(su(p, q), su(a, b)) / 5))
            / (5 * np.sqrt(3))
        )
        weak = np.sin(np.pi * (n + 1) * (c + 1) / 4) / np.sqrt(2)
        phase = np.exp(-2j * np.pi * y * t / 60) / np.sqrt(60)
        hidden = (
            sum((-1) ** i * math.comb(m, i) * math.comb(4 - m, h - i) for i in range(min(m, h) + 1))
            / 4
        )
        return 6 * col * weak * phase * hidden

    return np.array([[2j * entry(x[0], z[0]).imag for z in rr] for x in rr])


rr = list(orbits())
S = matrix(rr).conj()


def lift(x):
    d = dict(zip(reps(2), x, strict=True))
    return np.array(
        [
            int(d.get((p, q, n + 1, y), -d.get((q, p, n + 1, -y), 0))) if not m else 0
            for p, q, n, y, m in (o[0] for o in rr)
        ]
    )


WITNESSES = [
    [5, -5, -1, 1, 0, -5, -5, 1, 6, 1, -1, -1, 0, 0, 0, 0, 0],
    [5, -5, 1, -1, 2, -3, -4, -1, 5, 0, -1, 0, 1, -1, 0, 0, 0],
]
V = np.array([lift(x) for x in WITNESSES]).T
h = np.array([float(height(o[0])) for o in rr])


def solve(top, inputs=V):
    """Real least squares for spectra together, imposed only on the circular arc."""
    ex = 97 / 240 - h[:, None] + np.arange(top + 1)
    scale = np.exp(-2 * np.pi * 0.94 * ex)

    def mats(z):
        a = np.exp(2j * np.pi * (-1 / z) * ex) / scale
        b = np.exp(2j * np.pi * z * ex) / scale
        return np.eye(len(rr))[:, :, None] * a[None] - z**-3 * S[:, :, None] * b[None]

    def block(z):
        m = mats(z)
        return m[:, :, 1:].reshape(len(rr), -1), -m[:, :, 0] @ (inputs * scale[:, 0, None])

    Z = np.exp(1j * np.linspace(np.pi / 3, np.pi / 2, 3 * top))
    A, B = map(np.vstack, zip(*(block(z) for z in Z), strict=True))
    A = np.vstack([A.real, A.imag])
    B = np.vstack([B.real, B.imag])
    from scipy.linalg import lstsq

    X, _, rank, _ = lstsq(A, B, lapack_driver="gelsy")
    assert rank == top * len(rr)
    residual = abs(A @ X - B).max()
    C = X.reshape(len(rr), top, inputs.shape[1]) / scale[:, 1:, None]
    errors = abs(C - np.rint(C)).max(axis=(0, 2))[:3]
    outside = []
    for z in [0.13 + 1.01j, -0.34 + 0.91j]:
        a, b = block(z)
        outside.append(abs(a @ X - b).max())
    return residual, max(outside), errors, np.rint(C[h > 1 + 97 / 240, 0]).astype(int).T


if __name__ == "__main__":
    for t in (6, 9, 12):
        print(t, solve(t))


def three():
    """Three identical net family counts, in the order of the 34 low orbits."""
    v = np.zeros((len(rr), 1), dtype=int)
    v[h <= 1, 0] = [
        4,
        -1,
        -8,
        0,
        -1,
        3,
        -3,
        -4,
        -1,
        0,
        -4,
        -3,
        -1,
        1,
        8,
        -5,
        0,
        1,
        -3,
        0,
        0,
        -3,
        0,
        -1,
        0,
        -5,
        0,
        1,
        5,
        3,
        0,
        1,
        5,
        0,
    ]
    return v
