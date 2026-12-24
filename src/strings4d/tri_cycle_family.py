"""Finite family tensors for the order-three translation pair of A29.

Q, U and C have one central character, H and the two copies of V its
inverse. The remaining sector-three field can change the total character.
See notes/tri-cycle-family.md for the assumptions behind this reduction.
"""
from collections import Counter
from itertools import combinations_with_replacement, product

import sympy as sp

LABELS = tuple(product(range(3), repeat=2))


def character_counts(symmetric_quarks=False):
    """Dimensions for each (clock, shift) character on Q U C H V V.

    Shift orbits have length three because C occurs exactly once. Each
    orbit contributes once per shift character at fixed clock charge.
    """
    pairs = tuple(combinations_with_replacement(range(3), 2))
    quarks = pairs if symmetric_quarks else LABELS
    counts = Counter()
    for (q, u), c, h, (v, w) in product(quarks, range(3), range(3), pairs):
        counts[(q + u + c - h - v - w) % 3] += 1
    if any(n % 3 for n in counts.values()):
        raise ArithmeticError("incomplete shift orbits")
    return {(a, b): counts[a] // 3 for a, b in LABELS}


def weyl(label, root):
    """Apply the clock Z^b to the input and then the shift X^a."""
    a, b = label
    return sp.Matrix(3, 3, lambda i, j: root**((b*j) % 3) if (i - j - a) % 3 == 0 else 0)


def matrix_term(first, second, character, v, c, h, root):
    """Matrix of (Q·W_first V)(U·W_second V)(C·W_third H), bilinear dots."""
    third = tuple((t - a - b) % 3 for a, b, t in zip(first, second, character, strict=True))
    left = weyl(first, root) * sp.Matrix(v)
    right = weyl(second, root) * sp.Matrix(v)
    scalar = (sp.Matrix(c).T * weyl(third, root) * sp.Matrix(h))[0]
    return scalar * left * right.T
