"""Model B: exact root-free D and stringent F with gauge conservation alone."""

from collections import Counter, defaultdict

import sympy as sp
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import F, add, dot, f5, f6, lift

from strings4d import front_a8 as a8

VEVS = (50, 95, 127, 134, 142, 196, 229, 233, 264, 268, 270, 271, 301, 302, 306)
D_POINT = (78, 1, 1, 6, 1, 1, 1, 4, 18, 12, 12, 37, 6, 6, 6)
KERNEL = (0, 1, 1, 0, 1, 1, 1, -2, 0, 0, 0, 1, 0, 0, 0)


def verify(st, data, s):
    t, d = f6.MODEL_B
    roots = {r for rs in f6.gauge_factors("diagonal", f6.a5_of(t), d).values() for r in rs}
    assert set(VEVS) <= set(a8.neutral_singlets(st, s))
    assert a8.T20 in [st[i][1] for i in VEVS]
    assert not root_pairs(st, data, VEVS, roots)
    m = sp.Matrix([st[i][1] for i in VEVS]).T
    ta = sp.Matrix(a8.anomalous_direction(st, s))
    assert all(n > 0 for n in D_POINT)
    assert m * sp.Matrix(D_POINT) == -ta
    assert m.rank() == 14 and m*sp.Matrix(KERNEL) == sp.zeros(28, 1)
    # Independent equation solving for every chiral matter weight as a source.
    # No rational nonnegative solution, stronger than integer solvability.
    piv = list(m.rref()[1])
    base = m[:, piv]
    rows = list(base.T.rref()[1])
    targets = sp.Matrix([[-sp.Rational(x) for x in w] for _, w, _ in st]).T
    sol = base[rows, :].inv() * targets[rows, :]
    residual = base*sol-targets
    counts = Counter()
    for j in range(len(st)):
        if any(residual[:, j]):
            counts["outside span"] += 1
            continue
        x = [F(0)]*len(VEVS)
        for a, p in enumerate(piv):
            x[p] = a8._fr(sol[a, j])
        if any(y == 0 and z < 0 for z, y in zip(x, KERNEL, strict=True)):
            counts["negative fixed"] += 1
            continue
        lo = max(-z/y for z, y in zip(x, KERNEL, strict=True) if y > 0)
        hi = min(-z/y for z, y in zip(x, KERNEL, strict=True) if y < 0)
        assert lo > hi
        counts["empty interval"] += 1
    assert counts == {"outside span": 269, "negative fixed": 51, "empty interval": 24}
    assert {k: len(v) for k, v in a8.unbroken_roots(VEVS, st).items()} == {
        "A5@b2": 6, "A2@b3": 6, "A2@b4": 0, "A2@D4": 0,
    }
    # Exclude diagonal locking of distinct simple factors: each broken root
    # coefficient must vanish by singleton target elimination.
    targets_roots = defaultdict(set)
    index = {x: i for i, x in enumerate(st)}
    for i in VEVS:
        k, w, r = st[i]
        for a in roots:
            x = k, add(w, a), r
            if x in index and data[x] == data[st[i]]:
                assert dot(w, a) == -1
                targets_roots[index[x]].add(a)
    broken = {a for a in roots if any(dot(a, st[i][1]) for i in VEVS)}
    rows = list(targets_roots.values())
    assert len(broken) == 36
    forced = set()
    while True:
        singles = {next(iter(r-forced)) for r in rows if len(r-forced) == 1}
        if not singles:
            break
        forced.update(singles)
    assert forced == broken
    assert a8.fractional_states(VEVS, st, [0]*len(st)) == (54, 0)
    print("D exact, no root pairs; F cone exclusions:", counts)


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(list(data), data, s)


if __name__ == "__main__":
    check()
