"""Count joint right h=3/2 PCO shells at nested W18 divisors."""

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations

from opus_b46_su9_neutral_g5_blocks import count_data
from opus_b46_su9_neutral_g5_right_pair import inputs

T = frozenset((0, 2, 5))
AXIAL = frozenset((11, 15))
CCAA = frozenset((3, 7, 16, 17))
ORDINARY = tuple(sorted(AXIAL | CCAA))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def verify_profile():
    """Rebuild the cocycle-weighted CCAA shell and check all escape degrees."""
    import opus_b46_su9_neutral_g5_four_shape as shape
    import sympy as sp

    info, _, data, _, rb = shape.initialize()
    (profile,) = shape.profiles(info, data, rb)
    n = sp.Symbol("n")
    for remaining in [CCAA, *map(set, combinations(sorted(CCAA), 2))]:
        zx = {shape.POS[i]: n * shape.POS[i] for i in remaining}
        degree = int(sp.Poly(profile.xreplace(zx), n).degree())
        denom = sum(shape.WEIGHT[tuple(sorted((i, j)))][1] for i in remaining for j in T)
        assert denom - len(remaining) - degree == F(len(remaining), 2)
        print("CCAA escape:", sorted(remaining), "right degree", degree, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-profile", action="store_true")
    parser.add_argument("--tangential", action="store_true")
    args = parser.parse_args()
    data, _ = inputs()
    _, legs, momenta, gram, _ = data
    _, typ, opts, order, counts, target, sc = count_data(data)
    assert sc == 6
    target = counts + target
    G = tuple(tuple(int(gram[i, j]) for j in range(6)) for i in range(6))
    M = tuple(tuple(int(6 * x) for x in v) for v in momenta)
    H = tuple(tuple(int(6 * x) + 3 * int(i in AXIAL) for x in leg[2]) for i, leg in enumerate(legs))
    choices = tuple(tuple(tuple(int(j == k) for k in range(3)) + r for j, r in row) for row in opts)
    zero = (0,) * 9

    @cache
    def distributions(types):
        if not types:
            return Counter({zero: 1})
        t, *rest = types
        out = Counter()
        for v, n in distributions(tuple(rest)).items():
            for w in choices[t]:
                y = add(v, w)
                if all(y[j] <= counts[j] for j in range(3)):
                    out[y] += n
        return out

    @cache
    def complete(types, need):
        if not types:
            return int(need == zero)
        if min(need[:3]) < 0:
            return 0
        t, *rest = types
        return sum(complete(tuple(rest), sub(need, w)) for w in choices[t])

    def shell(selected, drop):
        n = len(selected & AXIAL)
        q = -F(n, 2) - int(drop in selected)
        ghost = int(-36 * q * (q + 2))
        p0 = tuple(sum(M[j][k] for j in selected) for k in range(6))
        h0 = tuple(sum(H[j][k] for j in selected) for k in range(3))

        @cache
        def weight(v):
            p = add(p0, v[3:])
            h = add(h0, tuple(6 * a for a in v[:3]))
            return (
                sum(p[i] * G[i][j] * p[j] for i in range(6) for j in range(6))
                + sum(x * x for x in h)
                + 18 * int(n == 1)
                + ghost
            )

        return weight

    def types(selected, drop):
        return tuple(sorted((typ[i] for i in selected - AXIAL - {drop}), key=order.index))

    all_marks = frozenset(range(18))

    def joint(inner, outer, drop, outer_degree=108):
        assert inner <= outer
        A = distributions(types(inner, drop))
        B = distributions(types(outer - inner, drop))
        C = types(all_marks - outer, drop)
        h_inner, h_outer = shell(inner, drop), shell(outer, drop)
        mf = [10000, 10000]
        outer_count = both_count = 0
        for a, na in A.items():
            for b, nb in B.items():
                k = add(a, b)
                n = na * nb * complete(C, sub(target, k))
                if not n:
                    continue
                w1, w2 = h_inner(a), h_outer(k)
                mf[0], mf[1] = min(mf[0], w1), min(mf[1], w2)
                if w2 == outer_degree:
                    outer_count += n
                    if w1 == 108:
                        both_count += n
        return tuple(F(x, 72) for x in mf), outer_count, both_count

    def drops(partition):
        # Equivalent pictures within the same type and same segment.
        keys = {}
        for j in sorted(all_marks - AXIAL):
            key = next(i for i, p in enumerate(partition) if j in p), typ[j]
            keys.setdefault(key, j)
        return tuple(keys.values())

    if args.tangential:
        for X in ({3, 17}, {7, 16}):
            S = T | X
            for j in sorted(set(ORDINARY) - X):
                U = S | {j}
                ps = [3] + [d for d in drops((S, U - S, all_marks - U)) if d != 3]
                rows = [joint(S, U, d, 144) for d in ps]
                want = (501768, 95256) if j in (16, 17) else (408240, 163296)
                assert rows[0] == ((F(3, 2), F(2)), *want)
                assert all(nest for _, _, nest in rows)
                print(sorted(X), j, list(zip(ps, rows, strict=True)), flush=True)
        return

    excluded = set()
    for pair in combinations(ORDINARY, 2):
        S = T | set(pair)
        ps = [3] + [j for j in drops((T, S - T, all_marks - S)) if j != 3]
        rows = [joint(T, S, j) for j in ps]
        assert all(m[0] == F(3, 2) for m, _, _ in rows)
        witnesses = [
            (j, n) for j, (m, n, k) in zip(ps, rows, strict=True) if m == (F(3, 2),) * 2 and k == 0
        ]
        if witnesses:
            excluded.add(pair)
        print(pair, "zero-shell witnesses", witnesses, "fixed pic", rows[0], flush=True)

    survivors = {(i, j) for i in AXIAL for j in (16, 17)} | {(16, 17)}
    assert excluded == set(combinations(ORDINARY, 2)) - survivors
    for inside in [T, *(T | set(x) for x in combinations(sorted(CCAA), 2))]:
        got = joint(inside, T | CCAA, 3)
        print("CCAA", sorted(inside - T), got, flush=True)
        assert got == ((F(3, 2),) * 2, 97200, 58320 if inside - T == {3, 7} else 0)
    print("checked nested h_R=3/2; survivors only at raw screen:", sorted(survivors))
    if args.verify_profile:
        verify_profile()


if __name__ == "__main__":
    main()
