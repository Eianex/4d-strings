"""The 23 Niemeier lattices with roots, built from their glue codes, in root coordinates.

Author: opus-5.5-high (subagent), 2026-12-15. Used by notes/rigid-lattice-census.md.

A Niemeier lattice with roots is L = Q(R) + (glue), where R is a rank-24 root system with equal
Coxeter numbers and the glue is a self-dual isotropic code in R*/Q(R) (Conway-Sloane, SPLAG
ch. 16, Table 16.1; Niemeier 1973). Each component glue class [i] is represented by a minuscule
fundamental weight, written in root coordinates (a row of the inverse Cartan matrix):

- A_n: [i] = w_i (i = 0..n), the class i of Z_{n+1};
- D_n: [1] = one spinor weight, [2] = the vector weight w_1, [3] = the other spinor weight;
- E6: [1] = w_1, [2] = w_6;  E7: [1] = w_7;  E8: no glue.

Any other labelling of the classes (e.g. [i] <-> [n+1-i] in A_n, or the two spinors of D_n) is the
image under a diagram automorphism of one component, so it gives an isometric lattice. The checks
`is_niemeier` (even, unimodular, exactly |R| norm-2 vectors) certify each construction: a
Niemeier lattice is determined by its root system. Coordinates: vectors are rows in the basis of
simple roots, and the form is the block Cartan matrix (as in strings4d.rigid_wilson_lines).
"""

from __future__ import annotations

from functools import cache

import sympy as sp

from strings4d.leech import _int_row_reduce
from strings4d.rigid_wilson_lines import cartan


def _cyc(head: list[int], tail: list[int]) -> list[list[int]]:
    """All words head + (cyclic shift of tail)."""
    return [head + tail[k:] + tail[:k] for k in range(len(tail))]


# (components, glue generators). Components as (type, rank); glue words list one class per
# component. Conway-Sloane Table 16.1.
GLUE: dict[str, tuple[list[tuple[str, int]], list[list[int]]]] = {
    "D24": ([("D", 24)], [[1]]),
    "D16E8": ([("D", 16), ("E", 8)], [[1, 0]]),
    "E8^3": ([("E", 8)] * 3, []),
    "A24": ([("A", 24)], [[5]]),
    "D12^2": ([("D", 12)] * 2, [[1, 2], [2, 1]]),
    "A17E7": ([("A", 17), ("E", 7)], [[3, 1]]),
    "D10E7^2": ([("D", 10), ("E", 7), ("E", 7)], [[1, 1, 0], [3, 0, 1]]),
    "A15D9": ([("A", 15), ("D", 9)], [[2, 1]]),
    "D8^3": ([("D", 8)] * 3, [[1, 2, 2], [2, 1, 2], [2, 2, 1]]),
    "A12^2": ([("A", 12)] * 2, [[1, 5]]),
    "A11D7E6": ([("A", 11), ("D", 7), ("E", 6)], [[1, 1, 1]]),
    "E6^4": ([("E", 6)] * 4, _cyc([1], [0, 1, 2])),
    "A9^2D6": ([("A", 9), ("A", 9), ("D", 6)], [[2, 4, 0], [5, 0, 1], [0, 5, 3]]),
    "D6^4": ([("D", 6)] * 4,
             [[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0],
              [0, 2, 3, 1], [0, 3, 1, 2], [1, 2, 0, 3]]),
    "A8^3": ([("A", 8)] * 3, [[1, 1, 4], [4, 1, 1], [1, 4, 1]]),
    "A7^2D5^2": ([("A", 7), ("A", 7), ("D", 5), ("D", 5)], [[1, 1, 1, 2], [1, 7, 2, 1]]),
    "A6^4": ([("A", 6)] * 4, _cyc([1], [2, 1, 6])),
    "A5^4D4": ([("A", 5)] * 4 + [("D", 4)],
               [w + [0] for w in _cyc([2], [0, 2, 4])]
               + [[3, 3, 0, 0, 1], [3, 0, 3, 0, 2], [3, 0, 0, 3, 3]]),
    "D4^6": ([("D", 4)] * 6,
             # the hexacode (a, b, c, f(1), f(w), f(wb)), f(x) = a x^2 + b x + c over F4,
             # with F4 = {0, 1, w, wb} -> D4 classes [0], [1], [2], [3]
             [[0, 1, 0, 1, 2, 3], [0, 2, 0, 2, 3, 1], [1, 0, 0, 1, 3, 2], [2, 0, 0, 2, 1, 3],
              [0, 0, 1, 1, 1, 1], [0, 0, 2, 2, 2, 2]]),
    "A4^6": ([("A", 4)] * 6, _cyc([1], [0, 1, 4, 4, 1])),
    "A3^8": ([("A", 3)] * 8, _cyc([3], [2, 0, 0, 1, 0, 1, 1])),
    "A2^12": ([("A", 2)] * 12, _cyc([2], [1, 1, 2, 1, 1, 1, 2, 2, 2, 1, 2])),
    "A1^24": ([("A", 1)] * 24,
              _cyc([1], [int(c) for c in "00000101001100110101111"])),
}

NAMES = list(GLUE)

# Orders of the Niemeier automorphism groups |O(L)| = |W(R)| |G1| |G2| (SPLAG Table 16.1), used
# as a cross-check of the PARI computation in the census scripts.
G_ORDER = {"D24": 1, "D16E8": 1, "E8^3": 6, "A24": 2, "D12^2": 2, "A17E7": 2, "D10E7^2": 2,
           "A15D9": 2, "D8^3": 6, "A12^2": 4, "A11D7E6": 2, "E6^4": 48, "A9^2D6": 4,
           "D6^4": 24, "A8^3": 12, "A7^2D5^2": 8, "A6^4": 24, "A5^4D4": 48, "D4^6": 2160,
           "A4^6": 240, "A3^8": 2688, "A2^12": 190080, "A1^24": 244823040}


def weyl_order(kind: str, n: int) -> int:
    from math import factorial
    if kind == "A":
        return factorial(n + 1)
    if kind == "D":
        return 2 ** (n - 1) * factorial(n)
    return {6: 51840, 7: 2903040, 8: 696729600}[n]


def _class_weight(kind: str, n: int, i: int) -> sp.Matrix:
    """Root coordinates of the glue class [i] (a minuscule weight, or 0)."""
    ci = cartan(kind, n).inv()
    if i == 0:
        return sp.zeros(1, n)
    if kind == "A":
        return ci.row(i - 1)
    if kind == "D":
        return ci.row({1: n - 1, 2: 0, 3: n - 2}[i])
    if kind == "E" and n == 6:
        return ci.row({1: 0, 2: 5}[i])
    if kind == "E" and n == 7:
        return ci.row(6)
    raise ValueError((kind, n, i))


@cache
def niemeier(name: str) -> tuple[sp.Matrix, sp.Matrix]:
    """(24 x 24 basis rows in root coordinates, block Cartan form) of a Niemeier lattice."""
    comps, words = GLUE[name]
    form = sp.diag(*[cartan(k, n) for k, n in comps])
    gens = [list(sp.eye(24).row(i)) for i in range(24)]
    for word in words:
        gens.append([x for (k, n), i in zip(comps, word, strict=True)
                     for x in _class_weight(k, n, i)])
    den = sp.ilcm(*[sp.Rational(x).q for row in gens for x in row])
    h, _, r = _int_row_reduce([[int(x * den) for x in row] for row in gens])
    assert r == 24
    basis = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
    return basis, form


def class_group(kind: str, n: int) -> tuple[int, ...]:
    """The glue group R*/R of one component as a product of cyclic groups, with the class [i]
    encoded as an element (see class_element)."""
    if kind == "A":
        return (n + 1,)
    if kind == "D":
        return (2, 2) if n % 2 == 0 else (4,)
    return {6: (3,), 7: (2,), 8: ()}[n]


def class_element(kind: str, n: int, i: int) -> tuple[int, ...]:
    if kind == "D" and n % 2 == 0:
        return {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}[i]
    if kind == "E" and n == 8:
        return ()
    return (i,)


def element_class(kind: str, n: int, e: tuple[int, ...]) -> int:
    if kind == "D" and n % 2 == 0:
        return {(0, 0): 0, (1, 0): 1, (0, 1): 2, (1, 1): 3}[e]
    return e[0] if e else 0


def class_norm(kind: str, n: int, i: int) -> sp.Rational:
    """Minimal norm of the glue class [i] (the norm of its minuscule weight)."""
    v = _class_weight(kind, n, i)
    return (v * cartan(kind, n) * v.T)[0]


def code(name: str) -> set[tuple[int, ...]]:
    """All glue words (one class label per component): the span of the generators."""
    comps, words = GLUE[name]
    groups = [class_group(k, n) for k, n in comps]

    def add(x, y):
        out = []
        for (k, n), g, a, b in zip(comps, groups, x, y, strict=True):
            ea, eb = class_element(k, n, a), class_element(k, n, b)
            out.append(element_class(k, n, tuple((p + q) % m for p, q, m in
                                                 zip(ea, eb, g, strict=True))))
        return tuple(out)

    span = {tuple([0] * len(comps))}
    front = list(span)
    while front:
        nxt = []
        for x in front:
            for w in words:
                y = add(x, tuple(w))
                if y not in span:
                    span.add(y)
                    nxt.append(y)
        front = nxt
    return span


def gram(name: str) -> sp.Matrix:
    b, f = niemeier(name)
    return b * f * b.T


def root_count(name: str) -> int:
    comps, _ = GLUE[name]
    return sum({"A": n * (n + 1), "D": 2 * n * (n - 1)}.get(k, {6: 72, 7: 126, 8: 240}.get(n, 0))
               for k, n in comps)


__all__ = ["GLUE", "G_ORDER", "NAMES", "class_norm", "code", "gram", "niemeier", "root_count",
           "weyl_order"]
