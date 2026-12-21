"""Projected divisors, compatible chain multiplicity and cutoff exponents."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations


def chain(rows, beta, s=F(0)):
    """Maximum number of ties simultaneously possible over one base divisor."""
    ties = sorted((part for part, (a, b) in rows.items() if a + s * b == beta), key=len)
    lengths = {}
    for part in ties:
        lengths[part] = 1 + max((v for smaller, v in lengths.items() if smaller < part), default=0)
    return max(lengths.values(), default=0)


def certify(fibres):
    assert len(fibres) == 64 and all(len(rows) == 64 for rows in fibres.values())
    lines = Counter(line for rows in fibres.values() for line in rows.values())
    assert len(lines) == 16 and sum(lines.values()) == 4096
    print("Projected lines (gamma, K2/2):", sorted(lines.items()), flush=True)

    # Check the two affine pieces on the entire enlarged interval by
    # convexity of each comparison. The global holomorphy test is separate.
    for s, beta in ((F(-1, 4), F(0)), (F(0), F(1)), (F(5, 13), F(3, 13))):
        assert min(a + b * s for a, b in lines) == beta
        win = sorted((a, b) for a, b in lines if a + b * s == beta)
        heights = Counter(chain(rows, beta, s) for rows in fibres.values())
        assert heights == {3 if s == 0 else 1: 64}
        print("Projected endpoint", s, beta, win, sorted(heights.items()), flush=True)
    assert {(F(1), F(4)), (F(1), F(-2))} <= lines.keys()
    for a, b in lines:
        assert a >= 1
        # The unique active line at s=-1/4 (resp. +5/13) remains
        # the only active line in the open interval up to zero.
        assert (a - b / 4 > 0) == ((a, b) != (1, 4))
        assert (a + b * F(5, 13) > F(3, 13)) == ((a, b) != (1, -2))

    ordinary = {3, 7, 11, 15, 16, 17}
    expected = {frozenset(), frozenset({3, 7, 16, 17})}
    expected.update(map(frozenset, combinations(ordinary, 2)))
    for rows in fibres.values():
        assert set(part for part, (a, b) in rows.items() if a == 1) == expected
        assert chain(rows, 1) == 3
    assert lines[1, 4] == 128 and lines[1, -2] == 256
    print("Zero: ties empty, all 15 pairs, and the union of the two crossed pairs.", flush=True)
