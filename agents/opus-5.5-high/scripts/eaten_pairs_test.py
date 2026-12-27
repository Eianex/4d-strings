# ruff: noqa: E501
"""How many pairs does a broken vector eat?  Targeted test of zero_scan.pairs_eaten and mu_nogo_certificates.pairs_eaten (task old-checks).

1. By hand.  SU(2)_R x U(1)_X broken to hypercharge Y = T_R + X by one pair of doublets D = (N, e), D' = (N', e') with <N> = <N'> = v.  The broken charged vectors are W+ and W-, two roots.
   W+ v moves one field with the charge of e, W- v one with the charge of e'.  With M such doublet pairs there are M pairs (e, e'), and W eats ONE: M - 1 need a mass term.
   The superpotential agrees: every W(D_i . D'_j) that allows <N>, <N'> without breaking supersymmetry (F = 0) has a mass matrix of rank at most M - 1.
   A weak triplet vector with a hidden charge (R and its conjugate, both of type (0, 0, 2, 0)) moves two triplets, so 2 of the n triplets need no mass.
2. In the stored contents (data/protected_f.json): T v for random vevs on the stored set.  The rank of the moved directions of each type is the number of eaten fields of that type.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/eaten_pairs_test.py
"""

import json
from collections import Counter
from pathlib import Path

import mu_nogo_certificates as mc
import numpy as np
import zero_scan as zs

DATA = Path(__file__).resolve().parents[1] / "data" / "protected_f.json"
EB = zs.bar(zs.E)


def by_hand(m=3):
    vectors = [zs.E, EB]
    lower, raise_ = np.array([[0, 0], [1, 0]]), np.array([[0, 1], [0, 0]])  # on (N, e)
    vev = np.zeros((m, 2))
    vev[0, 0] = 1.0
    e = (lower @ vev.T).T[:, 1]  # field directions with the charge of e moved by one root, from D
    eb = (raise_.T @ vev.T).T[:, 1]  # the same for D', with the other root
    assert np.linalg.matrix_rank(e[None]) == np.linalg.matrix_rank(eb[None]) == 1
    rng = np.random.default_rng(0)
    a = rng.normal(size=(m, m))  # W = sum a_ij D_i . D'_j; F_N = 0 at <N_0>, <N'_0>: first row and column of a vanish
    a[0], a[:, 0] = 0, 0
    assert np.linalg.matrix_rank(a) == m - 1
    old = zs.OLD
    zs.OLD = False
    assert zs.pairs_eaten(vectors) == {min(zs.E, EB): 1} and dict(mc.pairs_eaten(vectors)) == {min(zs.E, EB): 1}
    w = (0, 0, 2, 0)
    assert 2 * zs.pairs_eaten([w, w])[w] == 2 == 2 * mc.pairs_eaten([w, w])[w]
    zs.OLD = True
    assert zs.pairs_eaten(vectors) == {min(zs.E, EB): 2}  # the defect
    zs.OLD = old
    return m - 1


def moved(r, on, rng):
    """{type: rank of T v} from charges and torsion, one random number for each vev and pair of components."""
    red = lambda x: tuple(int(a) % m if m else int(a) for a, m in zip(x, r["div"], strict=True))  # noqa: E731
    co, v, rows = np.array(r["co"]), {i: rng.normal() for i in on}, {}
    for t, e in zip(r["eaten"], np.array(r["eaten labels"]), strict=True):
        x = np.zeros(len(co))
        for i in on:
            for j in range(len(co)):
                if list(r["type"][j]) == list(t) and red(co[j] - co[i]) == red(e):
                    x[j] = v[i] * rng.choice([-1, 1])
        rows.setdefault(tuple(t), []).append(x)
    return {t: int(np.linalg.matrix_rank(np.array(x))) for t, x in rows.items()}


def check(r, names):
    at = {"{}.{}".format(*c): i for i, c in enumerate(r["comp"])}
    k = moved(r, [at[n] for n in names], np.random.default_rng(1))
    want = zs.pairs_eaten(r["eaten"])
    for t, n in k.items():
        assert n == want[min(t, zs.bar(t))] * (2 if t == zs.bar(t) else 1), (r["key"], t, n, want)
    return Counter(map(tuple, r["eaten"]))


def main():
    print("by hand: 3 pairs (e, e'), pairs that need a mass:", by_hand())
    d = json.loads(DATA.read_text(encoding="utf8"))
    rs, n, some = {r["key"]: r for r in d["contents"]}, 0, set()
    for s in d["sets"]:
        if check(rs[s["key"]], s["names"]):
            some.add(s["key"])
        n += 1
    print(n, "stored sets agree;", len(some), "contents with broken vectors of Standard Model charge")


if __name__ == "__main__":
    main()
