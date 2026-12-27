# ruff: noqa: E501, E741
"""Targeted checks of agents/opus-5.5-high/reports/origin-review.md."""

from fractions import Fraction as F
from itertools import product

import numpy as np
from origin_review_strings import NAMES, Model, deg, factors, law_residual
from origin_review_table import DIMS, fits, fits_weak, pattern, quarks_b, ten


def models():
    rng = np.random.default_rng(5)
    for m, N, ferm in ((1, 3, False), (2, 3, False), (3, 3, False), (2, 6, True)):
        k = 0
        while k < 2:
            M = Model(rng.integers(-1, 3, 16) if N == 3 else rng.integers(-2, 5, 16), m, N, ferm)
            if M.ok:
                k += 1
                yield M


def test_law_with_turned_space_planes():
    for M in models():
        r, s = law_residual(M)
        assert abs(r) < 1e-10 * max(s, 1)
        bad, _ = law_residual(M, drop_b=True)  # gravity left out of the B field factor
        net, _ = M.net()
        if s > 1:
            assert abs(bad) > 1e-6 * s


def test_ten_dimensions():
    net = {}
    for a in (0, 8):
        for s in product((1, -1), repeat=8):
            if s.count(-1) % 2 == 0:
                v = [0] * 16
                v[a : a + 8] = s
                net[tuple(v)] = 1
    for i, j in product(range(8), repeat=2):
        for s, t in product((2, -2), repeat=2):
            v = [0] * 16
            v[i], v[8 + j] = s, t
            net[tuple(v)] = -1
    rng = np.random.default_rng(0)
    x, z = rng.normal(size=4), rng.normal(size=16)
    _, f = deg((0, net, 0), x, z, 1, 10, 6)  # charges in units 1/2
    k = (z @ z - x @ x) / 24
    assert max(abs(f[:4])) < 1e-9 and abs(f[4]) > 1e-3
    assert abs(f[6] - k * f[4]) < 1e-9 * abs(f[6])
    # quarks: one colour weight, w = Dynkin label of the weak SU(2)
    t = ten()
    third = F(1, 3)
    for c in ((-2 * third, third, third), (-third, -third, 2 * third)):
        up = {w: sum(m for (d, a, b), m in t.items() if d == c and a == w) for w in (-1, 0, 1)}
        assert {w: m // 3 for w, m in up.items()} == {-1: 4, 0: -8, 1: 4}


def test_six_dimensions():
    M = Model([-2, 4, 0, 4, -2, 0, 4, 0, 0, 3, 4, 1, -1, 4, -2, 1], 2, 6, True)
    fs = factors(M.roots(), 6)
    assert [NAMES[f[:2]] for f in fs] == ["SU(9)", "SU(6)", "SU(2)", "SU(2)"]
    net, _ = M.net()
    Q, mu = np.array(list(net)), np.array(list(net.values())) / 2
    a = fs[0][2][0]
    b = next(r for r in fs[0][2] if 2 * (r @ a) == -(a @ a))
    c = np.stack([2 * (Q @ v) // (a @ a) for v in (a, b)], 1)
    tot = {}
    for w, m in zip(map(tuple, c), mu, strict=False):
        tot[w] = tot.get(w, 0) + m
    assert all(m == 0 for w, m in tot.items() if w != (0, 0))  # colour sees no hand
    nets = [mu[(c == (1, 0)).all(1) & (2 * (Q @ f[2][0]) // (a @ a) == 1)].sum() for f in fs[2:]]
    assert sorted(nets) == [-9, 9]


def test_six_dimensions_without_tachyon():
    """One Wilson line; colour in SO(8), weak in SU(4), all at level 1."""
    line = [-2, 8, 0, -2, 2, 0, 2, 0, 0, 0, -2, -2, -2, 2, 0, 0]
    M = Model([8, 2, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0], 2, 6, True).wilson([line, [0] * 16])
    assert M.ok and M.tachyons() == 0
    r, s = law_residual(M)
    assert abs(r) < 1e-10 * s and abs(law_residual(M, drop_b=True)[0]) > 1e-3
    fs = factors(M.roots(), 6)
    assert [NAMES[f[:2]] for f in fs] == ["SO(8)", "SU(4)", "SU(4)", "SU(3)"]
    net, _ = M.net()
    Q, mu = np.array(list(net)), np.array(list(net.values())) / 2
    a, w = fs[0][2][0], fs[2][2][0]
    b = next(r for r in fs[0][2] if 2 * (r @ a) == -(a @ a))
    c = np.stack([2 * (Q @ v) // (a @ a) for v in (a, b)], 1)
    w = 2 * (Q @ w) // (a @ a)
    tot = {}
    for q, t, m in zip(map(tuple, c), w, mu, strict=False):
        tot[q, t] = tot.get((q, t), 0) + m
    tot = {k: int(m) for k, m in tot.items() if m}
    triplet = {(1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (-1, 0)}
    assert {q for q, _ in tot} == triplet | {(0, 0)} and {t for _, t in tot} == {-1, 0, 1}
    assert all((tot[q, 1], tot[q, 0], tot[q, -1]) == (4, -8, 4) for q in triplet)
    # doublets, field and CPT image counted together: 24 N, that is T = 12 N
    assert sum(m for (_, t), m in tot.items() if t == 1) == 24 * 4


def test_table():
    r = {D: fits(pattern(3, True), 3, D) for D in DIMS}
    assert r == {2: None, 4: "free", 6: (3, 1, 3), 8: None, 10: None}
    assert [n for n in range(2, 13) if fits(pattern(n, True), n, 6)[0].denominator == 1] == [2, 3, 5, 11]
    assert [n for n in range(2, 8) if fits(quarks_b(n), n, 8)] == [2]
    for n, m in ((2, 3), (3, 2), (3, 3), (4, 2)):
        assert fits_weak(n, m, True, 4) == "free" and fits_weak(n, m, True, 8) is None
    assert fits_weak(2, 3, False, 8) == (6, 1)


def test_net_sixteens_per_level():
    n = 5
    e4 = [1] + [240 * sum(d**3 for d in range(1, k + 1) if k % d == 0) for k in range(1, n)]

    def times(a, b):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(n)]

    eta = [1] + [0] * (n - 1)
    for k in range(1, n):
        f = [0] * n
        f[0], f[k] = 1, -1
        eta = times(eta, f)
    inv = [1] + [0] * (n - 1)
    for k in range(1, n):
        inv[k] = -sum(eta[i] * inv[k - i] for i in range(1, k + 1))
    a, b = e4, e4
    for _ in range(9):
        a = times(a, eta)
    for _ in range(15):
        b = times(b, inv)
    assert a[:4] == [1, 231, 27, -6252]  # coefficients of Delta x index, not numbers of states
    assert b[:2] == [1, 255] and min(b) > 0


def test_one_family_of_quarks_in_four_dimensions():
    V = [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 1, 1, 1, 2]
    lines = [
        [0, 1, 1, 1, -1, -1, 0, -1, 3, 2, 3, 1, 1, 1, 1, 2],
        [1, 0, 2, 3, 2, 1, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 1, 0],
    ]
    M = Model(V, 3).wilson(lines)
    assert M.ok
    r, s = law_residual(M)
    assert abs(r) < 1e-10 * max(s, 1)
    fs = factors(M.roots(), 3)
    assert [NAMES[f[:2]] for f in fs] == ["SU(3)"] * 5
    net, _ = M.net()
    Q, mu = np.array(list(net)), np.array(list(net.values()))
    seen = set()
    for i, j in product(range(5), repeat=2):
        if i != j:
            a, w = fs[i][2][0], fs[j][2][0]
            b = next(r for r in fs[i][2] if 2 * (r @ a) == -(a @ a))
            d = [2 * (Q @ v) // (a @ a) for v in (a, b, w)]
            seen.add(abs(int(mu[(d[0] == 1) & (d[1] == 0) & (d[2] == 1)].sum())))
    assert seen == {0, 1}
