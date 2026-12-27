# ruff: noqa: E501, E741
"""Targeted test of the task w-minus.  Run: pytest -o addopts= FILE  (two or three minutes; the orbit table is cached in /tmp/w-minus)."""

import itertools
import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import origin3_quarks as qk
import wminus_anomaly as An
import wminus_break as Bk
import wminus_census as S
import wminus_charges as C
import wminus_flags as W
import wminus_free as Fr
import wminus_hyper_all as HA
import wminus_types as T

DATA = Path(__file__).parent.parent / "data"
TYPES = json.load((DATA / "wminus_types.json").open())
OPEN = json.load((DATA / "wminus_open.json").open())


def test_census_is_complete():
    o = W.orbits()
    assert sum(t[3] for t in o["triples"]) == 3**24 and len(o["triples"]) == 11935
    assert len(W.flags(o)[4]) == 807


def test_three_planes_never_give_three():
    """Half turn of the three planes without a (3,2) gauge boson: Q comes in multiples of 6; the origin gives net zero and the untwisted number is even."""
    n = Counter()
    for vab, _, _, _, w in Fr.models(W.orbits(), "A"):
        if not Fr.boson(*vab):
            q, c = Fr.quarks(w)
            d = [a - b for a, b in zip(q, c, strict=True)]
            assert d[0] % 2 == 0 and d[1] == 0 and (d[2] + d[3]) % 2 == 0
            n[abs(3 * sum(d))] += 1
    assert dict(n) == {0: 1731, 6: 684, 12: 80, 18: 50}


def test_old_models_keep_su5():
    """In the four stored models of origin-8 the twelve (3,2) bosons of SU(5) are there; they lie along the Standard Model charges, so no neutral field breaks them."""
    r = qk.fam.e8_roots()
    for e in json.load((DATA / "origin8_models.json").open()):
        sm = np.array([*e["colour, weak"], e["Y"]])
        x = r[(np.rint(r @ np.array(e["w"]).T).astype(int) % 3 == 0).all(1)]
        x = x[np.abs(np.abs(6 * x @ sm[3]) - 5) < 1e-6]
        assert len(x) == 12 and np.linalg.matrix_rank(np.r_[sm, x], tol=1e-9) == 4


def test_38_models():
    """Exactly three families, one Q triple, charge-sum law, cubic top, and whole-number proof that 29 of them keep extra charged bosons."""
    assert len(TYPES) == 38 and Counter(e["type"] for e in TYPES) == {"U": 25, "T": 13}
    z = np.random.default_rng(0).normal(size=(4, 16))
    stuck = 0
    for e in TYPES:
        w1, w2 = T.w_of((e["v,a,b"], e["second"]))
        n, rest = S.net(S.spectrum(w1, w2))
        assert set(n.values()) == {3} and not rest and e["gross"]["Q"][1] == e["gross"]["Q"][3] == 0
        w = np.c_[w1, w2]
        p, m, tw, f = C.raw(w)
        y = p @ z.T
        assert np.abs((np.where(tw > 0, 3 * m, 3)[:, None] * (y**3 / 6 - (z**2).sum(1) / 24 * y)).sum(0)).max() < 1e-8
        assert HA.tops(p, tw, f, np.r_[C.Y, np.zeros(8)])
        P, mm, _, _, neutral, R, _, extra, _ = Bk.setting(e)
        c = e["break"]["y"]
        if e["break"]["left unbroken"]:
            stuck += 1
            v, N = np.array(c), P[neutral]
            t = (mm[:, None] * P).sum(0)
            off = N[N @ v > 0]
            on = N[N @ v == 0]
            assert (N @ v >= 0).all() and t @ v == 0 and len(off)
            pair = np.rint(R[extra] @ np.linalg.inv(Bk.S16 @ Bk.S16.T) @ on.T).astype(int)
            assert (~pair.any(1)).sum() >= e["break"]["left unbroken"]
    assert stuck == 29


def test_one_axion():
    for e in TYPES:
        assert len(set(An.quiet(np.concatenate(T.w_of((e["v,a,b"], e["second"])), 1)))) == 1
    assert An.sample(W.orbits(), "A", 29).keys() == {"equal"}


def test_27_opens_mu():
    """2Q + D = t, u + d + d' = t, d' + D = t and the two quark Yukawas give H_u + H_d = t, in every Z_N; the first three terms exist in models 0, 1 and 29."""
    for n in (2, 3, 4, 8, 9):
        for t, q, u in itertools.product(range(n), repeat=3):
            D = (t - 2 * q) % n
            dp = (t - D) % n
            d = (t - u - dp) % n
            assert ((t - q - u) + (t - q - d) - t) % n == 0
    for i in (0, 1, 29):
        e = OPEN[i]
        w = np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), W.ALL[list(e["second"])] @ C.SIMPLE]
        p, _, tw, f = C.raw(w)
        q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2]).astype(int)
        weak = np.rint(p[:, :8] @ C.B0).astype(int)
        bar = [p[(q == h).all(1) & (weak == 0) & (f == 0).all(1)] for h in ((0, 1), (1, -1), (-1, 0))]
        assert [len(b) for b in bar] == [3, 3, 3]
        assert any(np.abs(a + b + c).max() < 1e-9 for a in bar[0] for b in bar[1] for c in bar[2])
        up, dn = p[(q == (1, 0)).all(1) & (weak == 1)], p[(q == (-1, 1)).all(1) & (weak == -1)]
        trip = p[(q == (0, -1)).all(1) & (weak == 0)]
        assert any(np.abs(a + b + c).max() < 1e-9 for a in up for b in dn for c in trip)


def test_hypercharge_three():
    """Model 27: with k_Y = 3 exactly three families and whole electric charges."""
    y = np.array([1 / 6] * 3 + [0, 0, 1 / 2, 1 / 2, 1 / 2, 1 / 3, 1 / 3, -2 / 3] + [0] * 5)
    e = OPEN[27]
    assert abs(2 * y @ y - 3) < 1e-9
    _, p, n, tw, f = HA.fields(e)
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0, 6 * p @ y]).astype(int)
    assert np.abs(6 * p @ y - q[:, 3]).max() < 1e-9
    tot = Counter()
    for a, k in zip(q.tolist(), n.tolist(), strict=True):
        if min(a[:3]) >= 0:
            c = (a[1], a[0], a[2], -a[3])
            if tuple(a) != c:
                tot[max(tuple(a), c)] += k if tuple(a) > c else -k
    assert {k: v for k, v in tot.items() if v} == {(1, 0, 1, 1): 3 // 3, (1, 0, 0, 4): -1, (1, 0, 0, -2): -1, (0, 0, 1, 3): -1, (0, 0, 0, 6): 1}
    assert HA.tops(p, tw, f, y) and F(3) == F(5, 3) + F(4, 3)
