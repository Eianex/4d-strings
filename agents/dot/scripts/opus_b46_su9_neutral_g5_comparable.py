"""Exact right-polynomial degree bounds in the comparable bare-T corners."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from opus_b46_su9_neutral_g5_angular_jet import context
from opus_b46_su9_neutral_g5_radial import run

T = (0, 2, 5)
ORD = (3, 7, 11, 15, 16, 17)
CROSSED = {(3, 17), (7, 16)}
FOUR = (3, 7, 16, 17)
LAMBDA = {a: F(5, 6) if a < 16 else F(1, 2) for a in ORD}


def support(s):
    return tuple(sorted(T + tuple(s)))


def subsets(s, sizes):
    return [u for k in sizes for u in combinations(s, k)]


def degree_bound(s, h):
    """Enumerate monomials allowed by the exact proper-subset growth bounds."""
    m = len(s)
    h_s = h[support(s)][1]
    d = h_s - (3 + m) + F(5, 2) + 3 * sum(LAMBDA[i] for i in s)
    assert d.denominator == 1
    constraints = {}
    for j in subsets(s, range(1, m)):
        q = tuple(i for i in s if i not in j)
        cap = h_s - h[support(q)][1] - len(j) + 3 * sum(LAMBDA[i] for i in j)
        assert cap.denominator == 1
        constraints[j] = int(cap)
    monomials = [
        dict(zip(s, exp, strict=True))
        for exp in product(*(range(constraints[(i,)] + 1) for i in s))
        if sum(exp) <= d
    ]
    allowed = [
        v for v in monomials if all(sum(v[i] for i in j) <= cap for j, cap in constraints.items())
    ]
    degree = max(sum(v.values()) for v in allowed)
    return int(d), degree, constraints


def main():
    _, _, data, saved, shift = context()
    pairs = list(combinations(T + ORD, 2))
    h = run(
        saved,
        None,
        None,
        shift,
        external=data,
        probe=pairs + [support(s) for s in subsets(ORD, range(7))],
        all_pictures=True,
    )
    get = lambda p: h[tuple(sorted(p))]  # noqa: E731
    assert h[T] == (F(3, 2), F(3, 2))
    assert all(get(p)[1] == F(7, 6) for p in combinations(T, 2))
    assert all(get(p)[1] == 2 for p in combinations(ORD, 2))
    assert all(get((b, a))[1] == 2 - LAMBDA[a] for b, a in product(T, ORD))
    assert all(h[support((a,))] == (1, 2) for a in ORD)

    stats = Counter()
    for s in subsets(ORD, (2, 4)):
        h_left, h_right = h[support(s)]
        if len(s) == 4 and s != FOUR:
            assert h_left + h_right > 3
            continue
        assert h_right == F(3, 2)
        assert h_left == (F(1, 2) if s in CROSSED else F(3, 2))
        d, degree, constraints = degree_bound(s, h)
        gap = d - degree
        assert gap >= 2
        if s == FOUR:
            assert [constraints[(i,)] for i in s] == [1, 1, 0, 0]
            assert gap == 3
            # At any nested Q with one or two ordinary marks held fixed,
            # the individual caps already improve the combined escape.
            for j in subsets(s, (2, 3)):
                assert constraints[j] - sum(constraints[(i,)] for i in j) == 1
        else:
            assert gap == 2
        # The bare-T coefficient has no room at the h_R(S) floor.
        h_eff_r = h_right + gap - 1
        for ell in (h_left, F(3, 2)) if s in CROSSED else (h_left,):
            radial = ell + h_eff_r - 4  # d^(2m)a, after its radial Jacobian
            spin = ell - h_eff_r
            assert radial >= -1
            if radial == -1:
                assert spin == -2
        stats[len(s), gap] += 1
        print(f"S={s}: h=({h_left},{h_right}), D={d}, max ordinary degree={degree}")
    assert sum(stats.values()) == 16
    print("Comparable overlap degree deficits:", sorted(stats.items()))


if __name__ == "__main__":
    main()
