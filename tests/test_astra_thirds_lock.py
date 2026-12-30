from fractions import Fraction as F
from math import gcd

from agents.astra.scripts.thirds_lock import (
    ROOTS,
    Y6,
    A,
    B,
    H,
    S,
    dot,
    matches,
    phase,
    twists,
    vacuum,
)


def test_local_input():
    for k, r in enumerate(ROOTS):
        for j in range(4):
            q = r[::-1] if j == 1 else r
            assert dot(q, q) == 2
            assert (phase(H[j], q), phase(S[j], q), dot(Y6[j], q)) == (
                (2, 2, -3) if j < 2 and k else (0, 0, 0)
            )


def test_inverse():
    cases = list(twists())
    assert len(cases) == 36
    results = set()
    for t in cases:
        net = sum(sign for _, sign, _ in matches(t))
        assert net % 3 == 0
        if not net:
            continue
        assert t.count(0) == 1 and abs(net) == 3
        order = 6 // gcd(6, *t)
        results.add((order, tuple(sorted(min(x, 6 - x) for x in t)), vacuum(t)))
    assert results == {(3, (0, 2, 2, 2), 0), (6, (0, 1, 1, 2), -F(1, 6))}
    assert not sum(sign for _, sign, _ in matches((0, 1, 2, 3)))


def test_projection():
    assert matches(A) == [(1, 1, 1), (2, 1, 1), (3, 1, 0)]
    assert matches(A, second=B) == [(2, 1, 1)]
    assert [matches(A, second=B, s=s) for s in (0, 2, 4)] == [[(3, 1, 0)], [(2, 1, 1)], [(1, 1, 1)]]
    assert matches(A, shift=0) == [(0, 1, 0), (0, -1, 0)]
    assert matches(A, shift=0, second=B) == []


def test_unknown_phase():
    # c reduced modulo half a turn. If k is the net, then 2*k*c is integral.
    # Enumerate its exact solutions in the open interval (0, 1/2).
    from itertools import product

    solutions = set()
    for n in range(1, 4):
        for signs in product((-1, 1), repeat=n):
            k = abs(sum(signs))
            for numerator in range(1, k):
                c = F(numerator, 2 * k)
                for parity in product((0, 1), repeat=n):
                    angles = [(s * c + F(p, 2)) % 1 for s, p in zip(signs, parity, strict=True)]
                    if sum(angles) % 1 == 0:
                        # Recount both orientations. For c=1/4 they coincide modulo 1/2.
                        net = sum(s for t in angles for s in (-1, 1) if (2 * (t - s * c)) % 1 == 0)
                        if c == F(1, 4):
                            assert net == 0
                            continue
                        assert abs(net) == k
                        solutions.add((n, k, tuple(sorted(min(x, 1 - x) for x in angles))))
    assert solutions == {(3, 3, (F(1, 3),) * 3), (3, 3, (F(1, 6), F(1, 6), F(1, 3)))}
