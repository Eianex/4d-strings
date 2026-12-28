"""Exact necessary conditions on the two extracted supports."""

import json
from itertools import combinations
from pathlib import Path

from sympy import Matrix, zeros
from sympy.matrices.normalforms import hermite_normal_form as hnf

BASE = Path(__file__).resolve().parents[1] / "agents/astra"
DATA = json.loads((BASE / "parity_balance.json").read_text())
OLD = json.loads((BASE / "dual_support.json").read_text())[1:3]
ODD = Matrix([0] * 16 + [1])


def constraints(i, cut):
    model = DATA[i]
    h = {k: a for k, a, _ in OLD[i]["spectators"]}
    rows = [
        p + [h[k]] if k in h else [2 * x for x in p] + [0]
        for k, p in enumerate(model["support"])
        if k not in cut
    ]
    return Matrix(rows + [v + [0] for v in model["roots"]] + [[0] * 16 + [2]]).T


def contains(basis, v):
    return hnf(basis.row_join(v)) == basis


def test_minimal_cuts():
    for i, m in enumerate(DATA):
        assert m["id"] == OLD[i]["id"]
        p = m["support"]
        h = {k: a for k, a, _ in OLD[i]["spectators"]}
        assert all(p[k] == v for k, _, v in OLD[i]["spectators"])
        triples = [
            set(t)
            for t in combinations(h, 3)
            if sum(h[k] for k in t) % 2
            and all(sum(x) == 0 for x in zip(*(p[k] for k in t), strict=True))
        ]
        good = []
        for n in range(len(m["cut"]) + 1):
            for cut in combinations(range(len(p)), n):
                if all(t.intersection(cut) for t in triples) and not contains(
                    hnf(constraints(i, cut)), ODD
                ):
                    good.append(list(cut))
        assert good == [m["cut"]]
        active = Matrix([v for k, v in enumerate(p) if k not in m["cut"]])
        assert active.rank() == 12 and min(m["powers"]) > 0
        assert active.T.row_join(Matrix(m["fi"])) * Matrix(m["powers"]) == zeros(16, 1)
        g = [0] * 16
        if i == 0:
            g[5] = g[6] = 2
            g[8] = g[12] = 1
        assert all(x % 24 == 0 for x in constraints(i, m["cut"]).T * Matrix(g + [12]))


def test_doublet_sign():
    for i, m in enumerate(DATA):
        a, b = [
            Matrix(p + [h])
            for name, s, p, h, n, t in m["fields"]
            if name == "Q" and s == 1 and not t
            for _ in range(n)
        ]
        H = hnf(constraints(i, m["cut"]))
        if i == 0:
            assert contains(H, a - b - ODD)
        else:
            assert (a[-1] - b[-1]) % 2 == 0


def test_signed_indices():
    m = DATA[1]
    H = hnf(constraints(1, m["cut"]))
    step = Matrix([0] * 15 + [24, 0])
    assert contains(H, 2 * step)
    for name, expected in [("d", [2, 1, 4, -4]), ("e", [16, -13, 6, -6])]:
        v = zeros(17, 1)
        v[12] = v[15] = 12
        if name == "d":
            v[2] = 24
        reps = [v, v + ODD, v + step, v + step + ODD]
        counts = [0] * 4
        for kind, s, p, h, n, twisted in m["fields"]:
            if kind != name:
                continue
            odd = n // 3 if twisted else 0
            for flip, num in enumerate([n - odd, odd]):
                if not num:
                    continue
                x = Matrix([s * a for a in p] + [h + flip + int(s < 0)])
                (k,) = [k for k, r in enumerate(reps) if contains(H, x - r)]
                counts[k] += s * num
        assert counts == expected
        a, b, c, d = counts
        assert a + b + c + d == 3
        assert [max(0, -x, x - 3) for x in (a + c, a + d)] == ([3, 2] if name == "d" else [19, 7])


def test_light_doublet_compatibility():
    m = DATA[1]
    cols = constraints(1, m["cut"])
    step = Matrix([0] * 15 + [24, 0])
    rows = [
        (s, n, t, Matrix([s * x for x in p] + [h + int(s < 0)]))
        for name, s, p, h, n, t in m["fields"]
        if name == "Q"
    ]
    assert [(s, n, t) for s, n, t, _ in rows] == [(-1, 1, False)] * 2 + [(1, 1, False)] * 2 + [
        (1, 3, True)
    ]
    c, d, a, b, t = [v for _, _, _, v in rows]
    # Relative to a: triplet majority, first and second effective conjugates.
    allowed = []
    for k, left, z in [(0, 0, 1), (0, 1, 0), (1, 1, 1)]:
        H = hnf(Matrix.hstack(cols, a - b, t - a - k * ODD, c - a - left * ODD, d - a - z * ODD))
        if not contains(H, ODD):
            allowed.append((k, left, z))
            assert not contains(H, step) and not contains(H, step - ODD)
    assert allowed == [(0, 0, 1)]
