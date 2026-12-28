# ruff: noqa: E501, E741
"""Focused checks of task planes-charm.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -q -o addopts= FILE"""

import itertools
import json
from fractions import Fraction

import numpy as np
import planes_charm_rules as PR
import planes_charm_third as T3
import planes_charm_z2 as Z

MODELS = json.load(open(PR.DATA / "origin16.json"))["models"]
Z2 = {(1, 0, 1, 1): 3, (0, 1, 1, -1): 3, (0, 1, 0, -4): 2, (1, 0, 0, 4): 2, (0, 1, 0, 2): 1, (1, 0, 0, -2): 1, (0, 0, 1, -3): 1, (0, 0, 1, 3): 1, (0, 0, 0, 6): 1, (0, 0, 0, -6): 1}


def model(cl, ky):
    return next(s for s in MODELS if (s["class"], s["k_Y"]) == (cl, ky))


def test_higgs_mass_of_an_ordinary_symmetry():
    """Universal anomalies colour = weak force = z (z^2 = 2 + 2 n): solutions with all masses need (p + 6 n) (h_u + h_d) = 0 mod N; R7361 and R8722 are the case p = 1."""
    for n, p in itertools.product((0, 1), (1, 2, 3)):
        for N in (2, 3, 4):
            seen = set()
            for q, h, hd, l in itertools.product(range(N), repeat=4):
                u, d, e = -q - h, -q - hd, -l - hd
                a3 = 3 * (2 * q + u + d)
                a2 = 9 * q + 3 * l + p * (h + hd)
                az = 3 * (3 * q + 2 * u + d + l + e) + p * (h + hd)
                if (a3 - a2) % N == 0 and (az - (2 + 2 * n) * a3) % N == 0:
                    seen.add((h + hd) % N)
            assert all((p + 6 * n) * m % N == 0 for m in seen)
            if p == 1 or N != 3:
                assert p == 2 or seen == {0}


def test_anomalies_are_universal_with_the_characters_of_the_points():
    """sum z^2 g = 4 sum over triplets of g, modulo 3, for g = number of twisted fields, f1, f2, and exactly for the gauge directions (k_Y = 17/3)."""
    for cl in (213, 221, 235):
        s = dict(model(cl, "17/3"))
        s["w"] = (2 * np.r_[T3.R.model(s), np.zeros((1, 16))]).tolist()
        S = Z.Study(s)
        hw = np.flatnonzero((S.lab >= 0).all(1))
        i3 = np.array([(int(a + b)) * (1 + int(c)) for a, b, c in S.lab])            # index of colour times 2
        i2 = np.array([int(c) * (3 if a + b else 1) for a, b, c in S.lab])
        zz = np.array([Z2.get((*S.lab[i].tolist(), int(S.q[i])), None) if i in set(hw.tolist()) and (S.lab[i].any() or S.q[i]) else 0 for i in range(len(S.p))], float)
        assert not np.isnan(zz[hw]).any()
        chars = [S.tw > 0, S.f[:, 0], S.f[:, 1], S.f[:, 2]]
        for g in chars:
            x3, x2, x1 = ((S.m * g * w)[hw].sum() for w in (i3, i2, zz))
            assert (x3 - x2) % 3 == 0 and (x1 - 4 * x3) % 3 == 0
        perp = np.linalg.svd(S.sm)[2][4:]                                             # directions orthogonal to colour, weak force and Y
        g = S.p @ perp.T
        x3, x2, x1 = ((S.m[hw, None] * g[hw] * w[hw, None]).sum(0) for w in (i3, i2, zz))
        assert np.allclose(x3, x2) and np.allclose(x1, 4 * x3) and np.abs(x3).max() > 1


def test_half_turn_gives_even_types_of_plane_q():
    """Six (3, 2) with (v, a, b, c) in F_3^4 and sum 0, none zero; a permutation keeps v and turns the lines.  The number with lines = 0 is even, so three plane Q are impossible, for any number of lines."""
    rng = np.random.default_rng(1)
    for _ in range(2000):
        k = rng.integers(0, 4)                                                       # pairs exchanged by the half turn
        x = [(int(rng.integers(3)), *map(int, rng.integers(0, 3, 3))) for _ in range(k)]
        x = [t for t in x if any(t[1:])]
        six = x + [(t[0], *(-a % 3 for a in t[1:])) for t in x]
        rest = 6 - len(six)
        assert rest % 2 == 0
    # a vector equal to its image has lines = 0
    assert all(any(t[1:]) or t == (t[0], 0, 0, 0) for t in itertools.product(range(3), repeat=4))


def test_unequal_planes_leave_one_family_unmixed():
    """A symmetry that treats one plane apart: the mass matrices of both signs keep the same zero, whatever the kinetic terms if that row is empty."""
    rng = np.random.default_rng(2)
    K = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    K = K @ K.conj().T + np.eye(3)
    w, v = np.linalg.eigh(K)
    r = v @ np.diag(w**-0.5) @ v.conj().T
    left = []
    for _ in range(2):
        m = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        m[2] = 0
        left.append(np.linalg.svd(r @ m)[0])
    ckm = np.abs(left[0].conj().T @ left[1])
    assert np.isclose(ckm[2, 2], 1) and np.allclose(ckm[2, :2], 0) and np.allclose(ckm[:2, 2], 0)


def test_orders_of_213():
    m = PR.Model(model(213, "17/3"))
    m.group()
    f = {k: m.fields(k) for k in ("Q", "u", "Hu", "Hd", "Hd_", "d")}
    Q = {a: x for a, x in f["Q"]}
    H3 = next(x for a, x in f["Hu"] if a == 3)
    assert PR.best(m, [(H3, z) for _, z in f["Hd_"]]) == (True, 8)
    assert PR.best(m, [(Q[1], u, H3) for a, u in f["u"] if a == "pt"]) == (True, 9)
    assert [PR.best(m, [(Q[i], d, h) for _, d in f["d"] for _, h in f["Hd"]])[1] for i in (1, 2, 3)] == [4, 5, 8]
    assert m.all_orders(np.array([0] * 18 + [3, 0, -3]))




def test_three_line_model():
    """A stored model with a third line: spectrum, D = 0 with every extra boson broken, no light Higgs by itself, bottom row open for the three Q."""
    import planes_charm_third_orders as O3

    s = json.load(open(PR.DATA / "planes_charm.json"))["three lines"][0]
    w, y = np.array(s["w"]) / 2, np.array([float(Fraction(v)) for v in s["Y"]])
    assert T3.net(T3.contents(*(T3.raw(w)[i] for i in (0, 1, 2)), y)) == T3.GOAL and np.isclose(2 * y @ y, 17 / 3)
    S = Z.Study(s)
    S.z, S.a = np.zeros((len(S.p), 1), int), np.ones((1, 1), int)
    on, rank, (fi, left) = S.flat(0)
    assert (len(on), rank, bool(fi), left) == (120, 12, True, 0)
    m = O3.Model3(s)
    O3.group(m)
    f = {k: m.fields(k) for k in ("Q", "d", "Hu", "Hd", "Hd_")}
    H3 = next(x for a, x in f["Hu"] if a == 3)
    assert PR.best(m, [(H3, z) for _, z in f["Hd_"]]) == (True, 4)
    assert [PR.best(m, [(dict(f["Q"])[i], d, h) for _, d in f["d"] for _, h in f["Hd"]])[1] for i in (1, 2, 3)] == [4, 4, 4]
