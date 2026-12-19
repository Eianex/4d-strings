"""Finite averaging on branch sewing charts of the W18 cutoff."""

from itertools import product
from math import comb, factorial

import sympy as sp


def certify():
    triples = tuple(map(frozenset, product(range(4), range(4, 8), range(8, 12))))
    families = {0: [()]}
    for d in range(1, 5):
        families[d] = [
            (*g, i)
            for g in families[d - 1]
            for i in range(g[-1] + 1 if g else 0, len(triples))
            if all(not triples[i] & triples[j] for j in g)
        ]
        assert len(families[d]) == comb(4, d) ** 3 * factorial(d) ** 2

    # A marginal consists of the triple plus one of two disjoint crossed pairs.
    pair = ({12, 13}, {14, 15})
    for B in triples:
        A, C = (B | S for S in pair)
        assert A & C == B and A - C and C - A and len(A | C) < 18

    Q = sp.symbols("q1:5", nonzero=True)
    t = sp.symbols("t1:5", nonzero=True)
    c = sp.symbols("c")
    points = sp.Matrix(
        [
            Q[0],
            Q[0] * t[0],
            1 + Q[1],
            1 + Q[1] * t[1],
            1 / Q[2],
            1 / (Q[2] * t[2]),
            c + Q[3],
            c + Q[3] * t[3],
            c,
        ]
    )
    J = points.jacobian((*sum(zip(Q, t, strict=True), ()), c))
    assert sp.factor(J.det()) == Q[0] * Q[1] * Q[3] / (Q[2] ** 3 * t[2] ** 2)

    # Exact parity of a local Laurent term after the discrete orbit average.
    for d in (1, 2, 3, 4):
        for exponents in product(range(-2, 3), repeat=d):
            mean_times_size = sum(
                (-1) ** (sum(a for a, s in zip(exponents, signs, strict=True) if s) % 2)
                for signs in product((0, 1), repeat=d)
            )
            assert mean_times_size == (0 if any(a % 2 for a in exponents) else 2**d)
    print("Disjoint colored triples:", [len(families[d]) for d in range(1, 5)])
    print("Holomorphic Jacobian:", sp.factor(J.det()))
    print("All parity tests pass; at most 16 chart evaluations.")


if __name__ == "__main__":
    certify()
