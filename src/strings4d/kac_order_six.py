"""Order-6 inner automorphisms with a semisimple fixed subalgebra: only E8 has them.

Author: opus-5.5-high (2026-12-10). Note: notes/niemeier-e6-z6ii.md §3j.

Physics motivation: the FI term of the anomalous U(1) is a vector x_A that is invariant under the
unbroken Weyl group, so its visible part lies in the centre (the U(1) factors) of the unbroken
visible group. If the visible group of an order-6 shift had no U(1) factor, the anomalous U(1)
could not touch the visible sector at all.

Lie theory (literature: V. G. Kac, *Infinite-dimensional Lie algebras*, 3rd ed., ch. 8): an
inner automorphism of order m has Kac coordinates s_0..s_r >= 0 on the extended Dynkin diagram
with sum_i a_i s_i = m (a_i the marks, a_0 = 1); its fixed subalgebra has centre of dimension
#{i: s_i != 0} - 1. A semisimple fixed subalgebra of order exactly 6 therefore needs a single
node of mark 6. The marks are <= 3 for E6, <= 4 for E7 and F4, and E8 has one node of mark 6:
the trivalent node of the extended diagram T(2,3,6), whose arms make the condition
1/2 + 1/3 + 1/6 = 1 for an affine (Euclidean) star diagram. Its fixed subalgebra is
A1 + A2 + A5 = SU(2) x SU(3) x SU(6).

This module checks the statement by brute force on the torus: shifts h = sum_i c_i omega_i / 6
(c in (Z/6)^r, omega_i fundamental coweights), fixed roots = {alpha: alpha . h in Z} =
{alpha : sum_i n_i c_i = 0 mod 6} (n_i the simple-root coefficients of alpha).
"""

from __future__ import annotations

import itertools
from math import gcd

import numpy as np

E6_CARTAN = ((2, 0, -1, 0, 0, 0), (0, 2, 0, -1, 0, 0), (-1, 0, 2, -1, 0, 0),
             (0, -1, -1, 2, -1, 0), (0, 0, 0, -1, 2, -1), (0, 0, 0, 0, -1, 2))
# Bourbaki E8: chain 1-3-4-5-6-7-8, node 2 attached to 4
E8_CARTAN = tuple(tuple(int(x) for x in row) for row in (
    np.array([[2, 0, -1, 0, 0, 0, 0, 0], [0, 2, 0, -1, 0, 0, 0, 0], [-1, 0, 2, -1, 0, 0, 0, 0],
              [0, -1, -1, 2, -1, 0, 0, 0], [0, 0, 0, -1, 2, -1, 0, 0],
              [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, -1],
              [0, 0, 0, 0, 0, 0, -1, 2]])))


def positive_roots(cartan) -> np.ndarray:
    """Positive roots (simple-root coefficients) of a simply-laced algebra, by reflection."""
    c = np.array(cartan, dtype=int)
    r = len(c)
    simple = [tuple(int(i == j) for j in range(r)) for i in range(r)]
    roots = set(simple)
    front = list(simple)
    while front:
        new = []
        for a in front:
            av = np.array(a)
            for i in range(r):
                k = int(av @ c[:, i])          # <a, alpha_i^vee>
                b = av.copy()
                b[i] -= k
                t = tuple(int(x) for x in b)
                if all(x >= 0 for x in t) and any(t) and t not in roots:
                    roots.add(t)
                    new.append(t)
        front = new
    return np.array(sorted(roots), dtype=int)


def order_six_semisimple(cartan, c_range=None) -> list[tuple[tuple[int, ...], int]]:
    """[(c, number of fixed positive roots)] for shifts of order exactly 6 whose fixed roots span
    the full rank (fixed subalgebra semisimple). c ranges over (Z/6)^r (or `c_range`)."""
    pos = positive_roots(cartan)
    r = pos.shape[1]
    out = []
    it = c_range if c_range is not None else itertools.product(range(6), repeat=r)
    for c in it:
        if 6 // gcd(6, *c) != 6:
            continue
        fixed = pos[(pos @ np.array(c)) % 6 == 0]
        if len(fixed) >= r and np.linalg.matrix_rank(fixed) == r:
            out.append((tuple(c), len(fixed)))
    return out


def e8_trivalent_order_six() -> tuple[int, list[int]]:
    """Fixed positive roots of the E8 shift omega_4 / 6 (node 4 = trivalent, mark 6) and the
    sizes of the connected components of its fixed simple system (A1 + A2 + A5 -> 1, 2, 5)."""
    pos = positive_roots(E8_CARTAN)
    c = np.zeros(8, dtype=int)
    c[3] = 1
    fixed = pos[(pos @ c) % 6 == 0]
    # simple system of the fixed roots: positive fixed roots not sums of two others
    fs = {tuple(x) for x in fixed}
    simple = [x for x in fs
              if not any(tuple(np.array(x) - np.array(y)) in fs for y in fs if y != x)]
    cart = np.array(E8_CARTAN)
    n = len(simple)
    adj = {i: [j for j in range(n) if j != i
               and int(np.array(simple[i]) @ cart @ np.array(simple[j])) != 0] for i in range(n)}
    comps, seen = [], set()
    for i in range(n):
        if i in seen:
            continue
        stack, comp = [i], set()
        while stack:
            k = stack.pop()
            if k not in comp:
                comp.add(k)
                stack += adj[k]
        seen |= comp
        comps.append(len(comp))
    return len(fixed), sorted(comps)


def e8_a2_2_plane_commutants() -> dict[tuple[int, int], int]:
    """For a fixed norm-4 vector u of E8 and every norm-4 w with u.w = -2 (an A2(2) plane), the
    (number of E8 roots orthogonal to the plane, rank of their span): {type: count}.
    In the 6A construction the A2(2) plane lies in the Phi1^8 fixed space, so an untouched E8
    copy would have to host it; the visible algebra is then (at most) this commutant."""
    c = np.array(E8_CARTAN)
    pos = positive_roots(E8_CARTAN)
    roots = np.vstack([pos, -pos])
    gram = roots @ c @ roots.T
    n4 = sorted({tuple(roots[i] + roots[j]) for i in range(len(roots))
                 for j in range(len(roots)) if gram[i, j] == 0})
    n4 = np.array(n4)
    u = n4[0]
    out: dict = {}
    for w in n4:
        if int(u @ c @ w) != -2:
            continue
        orth = roots[(roots @ c @ u == 0) & (roots @ c @ w == 0)]
        key = (len(orth), int(np.linalg.matrix_rank(orth)) if len(orth) else 0)
        out[key] = out.get(key, 0) + 1
    return out
