# ruff: noqa: E501, E741
"""Directed tests of nosusy-quarter:  python -m pytest -o addopts= -q agents/opus-5.5-high/scripts/nosusy_quarter_test.py"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from nosusy_quarter import FS, T4, S, U, cubic, current, supercurrent  # noqa: E402
from nosusy_quarter_fall import build, contact, half, pieces, quartic, scalars  # noqa: E402
from nosusy_quarter_yukawa import table as table3  # noqa: E402
from origin22_half import anomaly, net, summary  # noqa: E402
from origin22_turns import table  # noqa: E402

DATA = Path(__file__).parents[1] / "data" / "nosusy_quarter.json"
E10 = np.eye(10)


def test_turns_with_s_at_least_one_and_a_complex_plane():
    """Among turns of the three planes with S >= 1 in every power, the ones with a plane of angle different from 1/2 (complex polarisation): third and quarter turn."""
    ok = [r[0] for r in table((1, 2, 3, 4, 6)) if r[4] and r[2] >= 1]
    assert {tuple(map(str, f)) for f in ok if any(x != Fr(1, 2) for x in f)} == {("1/3", "1/3", "1/3"), ("1/4", "1/4", "1/2")}


def test_one_supersymmetry_survives_both_lifts():
    for s3 in (1, -1):
        for lift in (0, Fr(1, 2)):
            ph = [(a * Fr(1, 4) + b * Fr(1, 4) + a * b * s3 * Fr(1, 2)) / 2 + lift for a, b in itertools.product((1, -1), repeat=2)]
            assert sum(x % 1 == 0 for x in ph) == 1


def test_right_points():
    """Even sublattices of index 1, 2 of D6 where the turn (four negative cycles 2, 2, 1, 1) acts trivially on I*/I: D6, D4 + A1^2, A3^2 only.  |det| = 16 / copies^2 and a form of order 16 has an isotropic vector, so all are found here."""
    B = np.array([[1, -1, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 1, -1], [0, 0, 0, 0, 1, 1]], float)
    R = np.array([s * np.eye(6)[i] + t * np.eye(6)[j] for i, j in itertools.combinations(range(6), 2) for s in (1, -1) for t in (1, -1)])
    th = np.zeros((6, 6))
    for a in (0, 2):
        th[a + 1, a], th[a, a + 1] = 1, -1
    th[4, 4] = th[5, 5] = -1
    assert abs(np.linalg.det(np.eye(6) - th) - 16) < 1e-9
    found = []
    for h in itertools.product((0, 1), repeat=6):
        C, h = np.eye(6), np.array(h)
        if h.any():
            k = int(np.flatnonzero(h)[0])
            C[:, k] = np.where(h == 1, 1, C[:, k])
            C[k, k] = 2
        X = C @ B
        D = np.linalg.inv(X @ X.T) @ X
        Z = (D - D @ th.T) @ np.linalg.inv(X)
        if np.abs(Z - Z.round()).max() < 1e-6:
            x = R @ np.linalg.inv(X)
            found.append((round(np.linalg.det(X @ X.T)), int((np.abs(x - x.round()).max(1) < 1e-6).sum())))
    assert sorted(found) == [(4, 60), (16, 24), (16, 24), (16, 28)]    # roots: D6 60, A3^2 12 + 12, D4 + A1^2 24 + 4


def test_shift_form_of_the_turn():
    """The shift (u; s) leaves the supercurrent invariant and has the eigenvalues of the turn on the root lattice."""
    V = np.r_[U, 0, S[1:]]
    assert np.abs(FS @ V - np.round(FS @ V)).max() < 1e-12 and len(FS) == 24 and np.abs((FS**2).sum(1) - 3).max() < 1e-12
    for n, t in T4.items():
        F = supercurrent(n)
        assert np.abs(F @ np.r_[t, 0, 0, 0, 0] - np.round(F @ np.r_[t, 0, 0, 0, 0])).max() < 1e-12
    # 60 roots + 6 Cartan: trace of the turn on so(12) = (trace on the 12)^2/2 - trace of its square/2, trace 12 = 2 sum cos
    e = np.eye(6)
    R = np.array([a * e[i] + b * e[j] for i, j in itertools.combinations(range(6), 2) for a in (1, -1) for b in (1, -1)])
    assert abs(6 + np.exp(2j * np.pi * R @ U).sum() - ((2 * np.cos(2 * np.pi * U).sum())**2 - 2 * np.cos(4 * np.pi * U).sum()) / 2) < 1e-9


def lam(w12, k1, k2):
    return -contact(w12, [float(k1 @ k) for k in pieces(k2)], float(k1 @ k2))[0]


def test_real_polarisation_is_flat_and_complex_is_not():
    """V = |a|^4 - |a.a|^2 for one left weight: plane with a complex phase, fields (w; e): lam/2 t^2 > 0; plane at half a turn, (w; e) and (w; -e) both present: t1 = t2 costs nothing."""
    for p in (7, 8, 9):
        e = E10[p]
        own = lam(2., e, e) / 2
        assert abs(own - 1) < 1e-6 and abs(own + lam(2., e, -e)) < 1e-6
    assert abs(lam(2., E10[7], E10[8]) - 1) < 1e-6                     # two planes with the same phase: |a|^4 again


def test_cubic_supercurrent_pairs():
    """Every quartic number is -1/2 W, 1/2 W or that plus the root term, W = w1.w2:  the size of the U(1) exchange."""
    for k1, k2 in itertools.product((E10[7], np.array([0, 0, .5, .5, .25, .25, 0, .25, .25, -.5]), np.array([0, 0, 0, 0, .5, .5, 0, .5, -.5, 0])), repeat=2):
        n = [float(k1 @ k) for k in pieces(k2)]
        for W in (-.5, 0., .5):
            w = W + (n[0] - W) - round(n[0] - W)
            assert min(abs(abs(lam(w, k1, k2)) - abs(w) / 2), abs(abs(lam(w, k1, k2)) - abs(w))) < 1e-6


def test_no_mass_term_with_nothing_on():
    """Two left-handed fermions with total power 0 of the turn: powers 0 and 0 (phases 0 + 0 or 1/2 + 1/2), or 2 and 2.  Their total right charge is odd under half a turn of plane 3 (points D6, D4 + A1^2) or of plane 1 (A3^2)."""
    four = [np.array([a, b, a * b]) / 2 for a, b in itertools.product((1, -1), repeat=2)]
    for a, b in itertools.combinations_with_replacement(four, 2):
        if ((a + b) @ S[1:]) % 1 < 1e-9:
            assert abs(((a + b)[2] / 2) % 1 - .5) < 1e-9 or abs(((a + b)[0] / 2) % 1 - .5) < 1e-9


def test_untwisted_third_plane_is_never_chiral():
    """Left phases of the untwisted fermions: 1/4 twice (two equal copies), 0 and 1/2 once: weights with phase 0 or 1/2 come with their opposites."""
    ph = sorted(float((np.array([a, b, a * b]) / 2 @ S[1:]) % 1) for a, b in itertools.product((1, -1), repeat=2))
    assert ph in ([0, .25, .25, .5], [0, .5, .75, .75])


def test_stored_strings():
    D = json.loads(DATA.read_text())
    for r, n in ((D["oriented"][0], {2}), (D["oriented"][3], {1, 2})):
        M = build(r)
        s = summary(M)
        F = s["fermions"]
        assert not s["tachyons"] and s["neutral"] == [0, 0] and set(net(F).values()) == n and anomaly(F)[0] < 1e-5
        sc = scalars(M)
        assert all(x[0][1] == 0 for x in sc) and not cubic(sc, current(M))
        assert quartic(half(sc), current(M))[1] < 1e-6
    f = [x for x in D["frustrated"]]
    assert len(f) == 40 and all(x["cubic"] or x["least quartic"] < -.05 for x in f) and all(abs(x["least quartic"]) < 1e-3 for x in D["oriented"])


def test_two_plus_one_quarks():
    """A string at A3^2 with two untwisted Q and one of power 2, net three; no Higgs of an odd power joins an untwisted Q of planes 1 and 2 to a twisted one."""
    D = [r for r in json.loads(DATA.read_text())["three Q"] if r["T"][0][1] == "A3^2"]
    _, t = table3(build(D[0]))
    assert t[0]["Q"] == [2, 0, 1, 0] and t[0]["mirror"] == [0, 0, 0, 0] and set(t[0]["couplings"]) == {"Q0 q2 H2", "Q2 q2 H0"}
