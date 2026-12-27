# ruff: noqa: E501, E741
"""Targeted test of task k-masses (kept here, not in tests/, by the rules of the delegated work).  Run: python FILE   (about one minute; no label files needed)."""

import json

import k_masses as km
import numpy as np
from k_masses_scales import CONTENT, reheat, run
from t2_vacuum import Model

STORED = json.loads((km.DATA / "k_masses.json").read_text())


def test_rule_on_a_toy():
    """Z3 with w = 1: classes 0, 1, 2 of X Y give K, W, 2W; with W on no vev, K alone reaches class 0."""
    v = km.Vacuum({"f": [[0], [0], [0]], "f-": [[0], [1], [2]]}, {}, [[0]], [[3]], [1])
    assert v.order == 3 and [v.name(v.add([0], [k])) for k in range(3)] == ["K", "W", "2W"]
    p = v.pairs()["f"]
    assert (p["massless in W"], p["mass from K"], p["class 2W"], p["other class"]) == (2, 1, 1, 0)


def test_tables():
    """Contents of the reports of t3-vacuum and t3-point-a, classes as stored, and the counting rule n(2W) - n(K) = tau (mod 3) wherever every pair is in one of the two classes."""
    s = km.sets("")
    want = {"A": {"D": 1, "t": 1, "L": 1}, "P34": {"f": 8, "D": 2, "t": 4, "d": 2, "L": 2}, "P44": {"f": 10, "D": 4, "t": 6, "d": 2, "L": 1}, "P53": {"f": 12, "D": 4, "t": 4, "d": 5, "L": 3},
            "T1": {"f": 6, "D": 1, "d": 2, "e": 3, "L": 6}, "X": {"f": 24, "D": 8, "t": 8, "d": 5, "L": 3}}  # fmt: skip
    for name, c in want.items():
        v = s[name]()
        p = v.pairs()
        assert {k: r["massless in W"] for k, r in p.items()} == c, (name, p)
        for k, r in p.items():
            assert all(STORED[name]["pairs"][k][z] == r[z] for z in ("mass from K", "class 2W", "other class")), (name, k)
        for kinds, t in ((("f", "D"), 1), (("f", "t"), 1)):
            q = [p[k] for k in kinds if k in p]
            if name != "T1":
                assert v.tau(kinds) == t
                if not any(r["other class"] for r in q):
                    assert sum(r["class 2W"] - r["mass from K"] for r in q) % 3 == t, name
        print(name, {k: (r["mass from K"], r["class 2W"], r["other class"]) for k, r in p.items()})


def test_no_vevs():
    """K masses that need no vev join two fields of the sector theta^3, the one with a fixed plane."""
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    v = km.table_model(m, [])
    ra, rb, rw = ([int(6 * km.Fr(x)) for x in q] + [0] * 10 for q in m.d["colour and weak"])
    f = [(km.KIND[int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])], km.project(x, l, ra, rb, rw), t) for x, l, t in zip(m.v, m.lab, m.t, strict=True) if min(l[:3]) >= 0]
    n = [(a[2], c[2]) for i, a in enumerate(f) for c in f[i:] if (km.PAIR.get(a[0]) == c[0] or km.PAIR.get(c[0]) == a[0]) and not km.reduce(v.b, np.array(a[1]) + np.array(c[1])).any()]
    assert n and set(n) == {(3, 3)}, set(n)


def test_scales():
    k, x = CONTENT["A"]
    assert abs(run(k, x, 3e3, 3e3)["miss"] - 0.86) < 0.01
    assert not run(*CONTENT["P34"], 3e3, 3e3)["perturbative"] and run(*CONTENT["P29"], 3e3, 3e3)["perturbative"]
    a, b = reheat(3e3)
    assert 70 < a < 80 and 43 < b < 52


if __name__ == "__main__":
    test_rule_on_a_toy()
    test_tables()
    test_no_vevs()
    test_scales()
    print("ok")
