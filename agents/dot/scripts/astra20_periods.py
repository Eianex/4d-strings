"""Exact homogeneous right period lattices for the two terms of issue #586."""

from math import lcm

import sympy as s
from astra20_flat_seven import A
from sympy.matrices.normalforms import hermite_normal_form as hnf
from sympy.matrices.normalforms import smith_normal_form as snf

IDENTITY = s.eye(6)


def hrow(m):
    d = lcm(*(int(x.q) for x in m))
    assert all(x.is_integer for x in m * d)
    n = hnf((m * d).applyfunc(int).T).T / d
    return n


def period_data(model, ks):
    g = model.theta
    # Three right rational eigenplanes: g+g^-1 = 1,-1,-2.
    b = g + g.inv()
    ps = [
        (b + IDENTITY) * (b + 2 * IDENTITY) / 6,
        -(b - IDENTITY) * (b + 2 * IDENTITY) / 2,
        (b - IDENTITY) * (b + IDENTITY) / 3,
    ]
    assert sum(ps, s.zeros(6)) == IDENTITY and all(p * p == p and p.rank() == 2 for p in ps)
    assert all(p * q == s.zeros(6) for i, p in enumerate(ps) for q in ps[i + 1 :])
    # A sign on an individual plane does not lift with the left held
    # fixed; the joint sign on the two D4 planes does.
    lifts = []
    for p in (*ps, ps[0] + ps[2]):
        r = IDENTITY - 2 * p
        a = model.coords * s.diag(s.eye(24), r) * model.form * model.coords.T * model.gram.inv()
        assert a * a == s.eye(a.rows)
        lifts.append(all(q.is_integer for q in a))
    assert lifts == [False, False, False, True]
    gammaR = model.coords[:, 24:]
    M = {k: hrow(gammaR * (IDENTITY - g**k)) for k in (1, 2)}
    for k in M:
        assert all(q.is_integer for q in M[k])
    n = len(ks)
    assert ks[0] == ks[-1] == 1 and sum(ks) % 6 == 0
    powers = [sum(ks[:i]) for i in range(n)]

    def loops(ts):
        parts = []
        for p in ps:
            active = [i for i, k in enumerate(ks) if (IDENTITY - g**k) * p != s.zeros(6)]
            part = []
            for i, j in zip(active[:-2], active[1:-1], strict=True):
                order = lcm(ks[i], ks[j])
                ui = sum((g**u for u in range(0, order, ks[i])), s.zeros(6))
                uj = sum((g**u for u in range(0, order, ks[j])), s.zeros(6))
                assert (
                    g ** (ks[i] * (order // ks[i])) - g ** (ks[j] * (order // ks[j]))
                ) * p == s.zeros(6)
                part.extend((ts[i] * ui - ts[j] * uj) * p)
            parts.append(part)
        return parts

    assert M[2] == hrow(M[1] * (IDENTITY + g))
    rows = []
    for j in range(1, n - 1):
        for row in M[ks[j]].tolist():
            ts = [s.zeros(1, 6) for _ in ks]
            ts[j] = s.Matrix([row])
            ts[-1] = -ts[j] * g ** (powers[j] - powers[-1])
            assert hrow(s.Matrix.vstack(M[1], ts[-1])) == M[1]
            assert sum(
                (t * g**k for t, k in zip(ts, powers, strict=True)), s.zeros(1, 6)
            ) == s.zeros(1, 6)
            rows.append(loops(ts))
    cols = [s.Matrix([r[k] for r in rows]) for k in range(3)]
    bas = [hrow(x) for x in cols]

    def coords(x, b):
        p = list(b.rref()[1])
        y = x[:, p] * b[:, p].inv()
        assert y * b == x and all(q.is_integer for q in y)
        return y

    c = s.Matrix.hstack(*(coords(x, b) for x, b in zip(cols, bas, strict=True)))
    assert c.rows == c.cols
    form = snf(c.applyfunc(int), domain=s.ZZ)
    diag = tuple(abs(int(form[i, i])) for i in range(c.rows))
    return [b.rows for b in bas], diag


def check():
    m, *_ = A._model()
    for ks, expected in [
        ((1,) * 6, ([8, 8, 8], (1,) * 20 + (3,) * 4)),
        ((1, 1, 1, 2, 1), ([6, 6, 4], (1,) * 14 + (3,) * 2)),
    ]:
        actual = period_data(m, ks)
        assert actual == expected
        print(ks, actual, flush=True)


if __name__ == "__main__":
    check()
