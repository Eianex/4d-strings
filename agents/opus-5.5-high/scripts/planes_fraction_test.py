# ruff: noqa: E501, E741
"""Focused checks of task planes-fraction.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -q -o addopts= FILE"""

import itertools
import json
from fractions import Fraction as F

import numpy as np
import planes_fraction_charges as PC
import planes_fraction_fit as FT
import planes_fraction_rot as RT
import planes_fraction_rule as RU

MODELS = json.load(open(RU.T3.DATA / "origin16.json"))["models"]
THREE = json.load(open(RU.T3.DATA / "planes_charm.json"))["three lines"]


def test_identity_with_fractional_charges_in_the_strings():
    """sum (lambda.p)^2 y.p = L colour(y) for every y orthogonal to colour, the weak force and Y; D^2 L even."""
    for s in MODELS + THREE:
        L, D, (p, m, lam) = RU.denominators(s)
        assert (L * D * D).denominator == 1 and (L * D * D) % 2 == 0
        y = np.array([float(F(v)) for v in s["Y"]])
        sm = np.array([*[np.r_[x, np.zeros(8)] for x in (RU.C.A1, RU.C.A2, RU.C.B0)], y])
        perp = np.linalg.svd(sm)[2][4:]
        lab = np.rint(p[:, :8] @ np.array([RU.C.A1, RU.C.A2, RU.C.B0]).T).astype(int)
        hw = (lab >= 0).all(1)
        c3 = np.where(lab[:, 0] + lab[:, 1] == 1, 1 + lab[:, 2], 0) * hw                # colour index times 2, highest weights
        g = p @ perp.T
        lhs = ((m * lam**2)[:, None] * g).sum(0)                                       # all weights
        rhs = float(L) * ((m * c3)[:, None] * g).sum(0)
        assert np.allclose(lhs, rhs, atol=1e-6) and np.abs(rhs).max() > 1


def test_order_of_mu():
    assert RU.order(F(4), 1) == (1, 1) and RU.order(F(2), 1) == (1, 1)
    assert RU.order(F(115, 42), 42) == (2, 81) and RU.order(F(3), 4) == (64, 1)
    for m, D in itertools.product(range(1, 60), range(1, 40)):                        # D odd: no factor 2; D not a multiple of 3: no factor 3
        o = RU.order(F(2 * m, D * D), D)
        assert (D % 2 == 0 or o[0] == 1) and (D % 3 == 0 or o[1] == 1)
    assert [x[1] for x in RU.confined(F(115, 42), 11)] == [[(2, 1), (3, 1), (3, 1), (7, 2)]]


def test_one_pair():
    """One pair: order 2 has one pattern (u and H_u odd) and needs L odd, that is fractional charges; no order 3, 4 only through it, 9 only with light Dirac neutrinos."""
    s = list(PC.solutions((0, 0, 0), 2, 1))
    assert len(s) == 1 and s[0][1] == [1] and s[0][0] == {"u": (1, 1, 1), "d": (0, 0, 0), "l": (0, 0, 0), "e": (0, 0, 0), "hu": (1,), "hd": (0,)}
    assert PC.proton((0, 0, 0), s[0][0], 0, 2) == (False, True, True, True)
    for a in ((0, x, y) for x in range(3) for y in range(3)):
        assert not list(PC.solutions(a, 3, 1)) and not list(PC.solutions(a, 3, 1, True))
    assert not list(PC.solutions((0, 0, 0), 9, 1))


def test_two_pairs_order_three():
    """One plane apart: exactly one of H_u, H_d has two classes; L and H_d share classes and Q L d is allowed; at k_Y = 17/3 (L = 1 mod 3) the two classes are in H_d."""
    n = 0
    for s, L in PC.solutions((0, 0, 1), 3, 2):
        u, d = len(set(s["hu"])), len(set(s["hd"]))
        assert {u, d} == {1, 2} and set(s["l"]) <= set(s["hd"]) and PC.proton((0, 0, 1), s, 1, 3)[1]
        assert 1 not in L or d == 2
        n += 1
    assert n == 45


def test_three_classes_of_q_fail_the_data():
    one, cyc = ((0, 0, 1), (0, 1, 0), (1, 0, 0)), ((0, 1, 1), (1, 0, 1), (1, 1, 0))
    assert FT.fit(one, cyc, tries=15) > 50 and FT.fit(one, ((0, 0, 1), (1, 1, 0), (1, 1, 1)), tries=15) > 50
    assert FT.fit(((0, 1, 1), (0, 1, 1), (1, 0, 0)), ((1, 1, 1), (1, 1, 1), (0, 0, 1))) < 1


def test_exchange_fixed_by_ckm():
    """M_u in blocks 2 + 1 and one H_d per class of Q: the flavour-changing coupling of the heavy scalar is (t + 1/t) V*_ai V_aj m_j."""
    r = np.random.default_rng(4)
    c = lambda *n: r.normal(size=n) + 1j * r.normal(size=n)  # noqa: E731
    A = np.zeros((3, 3), complex)
    A[:2, :2], A[2, 2] = c(2, 2), 3 * c()
    M, tb = c(3, 3), 1.7
    u, d, w = np.linalg.svd(A)[0], *np.linalg.svd(M)[:2]
    wd = np.linalg.svd(M)[2]
    k = int(np.argmax(np.abs(u[2])))
    V = u.conj().T @ d
    N = d.conj().T @ (np.diag([tb, tb, -1 / tb]) @ M) @ wd.conj().T                    # rows 1, 2 from one doublet, row 3 from the other
    want = tb * np.diag(w) - (tb + 1 / tb) * np.outer(V[k].conj(), V[k]) @ np.diag(w)
    assert np.allclose(N, want)


def test_strings():
    """Control: three pairs, class 225, 96 patterns, 270 sets of vevs, none with D = 0 (R9304).  The three-line string of class 225 has two pairs and D = 0 with a relative turn of two planes."""
    s = next(x for x in MODELS if x["class"] == 225 and x["k_Y"] == "17/3")
    X = RT.Rot(s).scan((0, 0, 0), RT.patterns((0, 0, 0), 3))[0]
    assert len(X) == 96
    t = next(x for x in THREE if x["class"] == 225)
    S = RT.Rot(t)
    X = S.scan((1, 2, 0), RT.patterns((0, 1, 2), 2))[0]
    assert len(X) == 114
    for turn in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        assert not len(S.scan(turn, RT.patterns((0, 0, 2) if turn[2] else (0, 2, 0) if turn[1] else (0, 1, 1), 2))[0])
