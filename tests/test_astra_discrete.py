from collections import Counter

import numpy as np
from agents.astra.scripts.discrete import (
    ACTIVE,
    DUAL,
    FIVE_X,
    SIZE4,
    TORUS,
    characters,
    fixture,
    joint,
    neutral,
    separation,
)


def test_selection():
    assert not len(characters(fixture(39), 3))
    r = fixture(40)
    a = characters(r, 3)
    b = characters(r, 2)
    assert (len(a), len(b)) == (2916, 320)
    assert np.all(a[:, ACTIVE] == 0)
    p = np.asarray(r["p"])
    assert (p @ TORUS % 36 == 0).all()
    assert ((a == p @ TORUS // 36 % 3).all(1)).any()
    i, j = joint(r, a, b)
    assert len(i) == 93312
    n = neutral(r)
    assert not (a[:, n[(p @ FIVE_X)[n] != 0]] == 0).any()
    masks = np.unique((a[i[:, None], n] == 0) & (b[j[:, None], n] == 0), axis=0)
    assert masks.shape == (12, 55)
    # A common exact separating functional for all allowed condensates.
    dual = np.zeros(30, int)
    for k, v in DUAL.items():
        dual[k] = v
    assert (p[n[masks.any(0)]] @ dual >= 0).all()
    assert p.sum(0) @ dual == 432


def test_flat():
    r = fixture(40)
    p = np.asarray(r["p"])
    assert set(ACTIVE) <= set(neutral(r))
    assert (p[ACTIVE] @ np.asarray(r["g"]).T == 0).all()
    assert (p.sum(0) + 3 * np.array(SIZE4) @ p[ACTIVE] == 0).all()
    for i in neutral(r):
        separation(p, i)
    # An external field with nonzero visible Cartan weight or Y cannot be sourced.
    assert not any(np.array(r["y30"])[ACTIVE])


def test_baryon():
    r = fixture(40)
    p = np.array(r["p"])
    assert (np.array(r["g"]) @ FIVE_X == 0).all()
    assert (np.array(r["vis"]) @ TORUS == 0).all()
    x = p @ FIVE_X
    assert (x % 36 == 0).all()
    x = x // 36
    assert (x[ACTIVE] == 0).all()
    y = np.array(r["y30"])
    assert sum(x) == sum(x**3) == sum(x * y**2) == sum(x * x * y) == 0
    assert set(x[neutral(r)]) == {-5, 0, 5}
    totals = {}
    for nm, yy, left, right in r["groups"]:
        totals[nm, yy] = int(x[left].sum() + x[right].sum())
        if len(left) == len(right):
            continue
        assert np.array_equal(x[left + right], 5 * (p[left + right] @ TORUS // 36))
        diff = Counter(x[left])
        diff.subtract(-x[right])
        key = {
            ("(3,2)", 1): 0,
            ("(3,1)", 4): -5,
            ("(3,1)", -2): 5,
            ("(1,2)", 3): -5,
            ("(1,1)", 6): -10,
        }[nm, yy]
        assert diff == Counter({key: len(left) - len(right)})
    assert totals["(1,2)", 3] == 15 and totals["(1,2)", 1] == -15
    assert 3 * totals["(3,2)", 1] + totals["(1,2)", 3] + totals["(1,2)", 1] == 0
    assert (
        sum(v * (2 if n == "(3,2)" else 1) for (n, _), v in totals.items() if n.startswith("(3"))
        == 0
    )
    _, _, left, right = r["groups"][4]
    assert set(x[left]) == {-5} and set(x[right]) == {0}
    assert x[67] == 0 and x[18] + x[19] + x[67] + x[54] == 0


def test_cubic():
    r = fixture(40)
    v = np.column_stack([r["p"], r["k"], r["h"]])
    goal = np.r_[r["vis"][2], np.zeros(8, int), [36] * 3]
    assert [
        (i, j, k)
        for i in r["groups"][0][2]
        for j in r["groups"][3][3]
        for k in r["groups"][5][2]
        if np.array_equal(v[i] + v[j] + v[k], goal)
    ] == [(30, 19, 16), (31, 18, 16)]


def test_direct_operators():
    from itertools import combinations, combinations_with_replacement

    r = fixture(40)
    p = np.asarray(r["p"])
    first, second, weak = np.array(r["vis"])
    groups = r["groups"]
    up = groups[3][3]
    down = groups[1][3]
    leptons = groups[5][3]
    electrons = groups[9][2]
    # Species representatives use the same anti-colour and upper doublet component.
    # Three anti-colours require adding 2 alpha1 + alpha2.
    for i in up + down:
        assert (p[i] @ np.array(r["vis"]).T == [-(36**2), 0, 0]).all()
    colour = 2 * first + second
    for i in up:
        for j, k in combinations(down, 2):
            separation(np.vstack([p, p[i] + p[j] + p[k] + colour]), -1)
    for i, j in combinations(up, 2):
        for d in down:
            for e in electrons:
                separation(np.vstack([p, p[i] + p[j] + p[d] + p[e] + colour]), -1)
    # QQQL always has nonzero X, including the additional negative doublets.
    x = p @ FIVE_X
    assert (x[groups[0][2]] == 0).all() and (x[leptons] != 0).all()
    for i, j in combinations_with_replacement(leptons, 2):
        separation(np.vstack([p, p[i] + p[j] + 2 * p[16] - 2 * weak]), -1)
    for i in groups[1][2]:
        for j in down:
            if (i, j) != (73, 95):
                separation(np.vstack([p, p[i] + p[j]]), -1)
    assert (p[[73, 95, 204, 243]].sum(0) == 0).all()
    for i in (16, 236):
        for j in leptons:
            separation(np.vstack([p, p[i] + p[j] - weak]), -1)
