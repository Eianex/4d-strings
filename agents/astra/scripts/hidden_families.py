"""Exact level-one index test. Fields (colour sign, weak dim, hidden dim, 6Y)."""

from fractions import Fraction as F
from itertools import product

from sympy import Matrix

Q, U, D, L, E, X = (
    (1, 2, 1, 1),
    (-1, 1, 1, -4),
    (-1, 1, 1, 2),
    (0, 2, 1, -3),
    (0, 1, 1, 6),
    (1, 2, 1, -5),
)
HQ, HU, HD, HE = (1, 2, 2, -2), (-1, 1, 2, -1), (-1, 1, 2, 5), (0, 1, 2, 3)


def cost(field):
    c, w, h, _ = field
    return F(abs(c), 3) + F(w + h - 2, 4)


def threshold(field):
    return F(field[-1] ** 2, 36) / (1 - cost(field))


def classes(k, hidden=False):
    """One sign per conjugate pair. Omit self-conjugates."""
    result = set()
    for c, w, h, y in product((0, 1), (1, 2), (1, 2) if hidden else (1,), range(-9, 10)):
        if c == 0 and y <= 0:
            continue
        if (y + 2 * c + 3 * (w + h - 2)) % 6:
            continue
        field = c, w, h, y
        if threshold(field) <= k:
            result.add(field if (w == 2) == bool(c) else (-c, w, h, -y))
    return result


def anomaly(field):
    c, w, h, y = field
    d = 1 + 2 * abs(c)
    return [
        c * w * h,
        abs(c) * w * h * y,
        d * (w - 1) * h * y,
        d * w * h * y,
        d * w * h * y**3,
        d * w * (h - 1) * y,
    ]


def matrix(fields):
    return Matrix([anomaly(f) for f in fields]).T


def electric(fields):
    """Residual colour, hidden representation and charge, against conjugates."""
    from collections import Counter

    rows = {}
    for i, (c, w, h, y) in enumerate(fields):
        for charge in [y] if w == 1 else [y - 3, y + 3]:
            key = (h, c, charge)
            opposite = (h, -c, -charge)
            if key != opposite:
                rows.setdefault(max(key, opposite), Counter())[i] += 1 if key > opposite else -1
    return Matrix([[r[i] for i in range(len(fields))] for r in rows.values()])
