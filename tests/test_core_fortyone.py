"""core-41 (R760-R764): the six R714 spectator Wilson lines of D4 + E8^2 give no consistent model.

Fast checks (~15 s) on the frozen tests/data/core41.json (scripts/core41_wilson.py) plus small
recomputations: the single-translation norms, the p = 2 exhaustive scan, the sigma action on the
discrete-torsion choices of stored groups and the B1 level-matching failure at p = 2."""

from __future__ import annotations

import numpy as np

from strings4d import core_fortyone as c41

SIX = [(2, f) for f in c41.W_LINES[2]] + [(3, f) for f in c41.W_LINES[3]]


def test_frozen_six_lines():
    d = c41.load()
    assert d["gamma"]["ok"]
    assert set(d["lines"]) == {str(f) for _, f in SIX}
    for p, f in SIX:
        rec = d["lines"][str(f)]
        assert rec["single"]["exists"] is False
        assert rec["C"]["lambda"] == (1 if p == 2 else 2)
        assert all(g["stable"] == 0 for g in rec["C"]["groups"])
        full = rec["full"]
        assert full["stable"] == 0
        if p == 2:
            assert (full["modules"], full["b1"]) == (3, 3)
        else:
            assert (full["generators"], full["modules"], full["b1"]) == (531441, 19602, 0)
            assert full["by_dim"] == {"2": 19602}


def test_r760_single_translation():
    for p, f in (SIX[0], SIX[3]):
        s = c41.single_lines(p, f)
        assert s["exists"] is False
        assert s["needed"] == (2 if p == 2 else 1)
        assert s["norms_mod"] == ([0] if p == 2 else [0, 2])


def test_r761_p2_exhaustive():
    for p, f in SIX[:3]:
        r = c41.full_scan(p, f)
        assert r["modules"] == 3 and r["stable"] == [] and r["b1"] == 3


def test_r761_sigma_permutes_torsion():
    d = c41.load()
    for p, f in (SIX[0], SIX[3], SIX[5]):
        for s in d["lines"][str(f)]["sample"][:3]:
            u = np.array(s["U"], dtype=np.int64)
            perm = c41.sigma_on_complements(u, p)
            assert perm == s["perm"]
            assert all(i != j for i, j in enumerate(perm))      # no invariant torsion choice
            assert len(perm) == p                               # d = 2: p complements


def test_r762_b1_level_matching_p2():
    d = c41.load()
    for _, f in SIX[:3]:
        for s in d["lines"][str(f)]["sample"]:
            assert s["b1"]["index"] == 2 and s["b1"]["min_dual_h"] == "1/24"
            assert s["b1"]["theta_level_matching"] is False
    u = np.array(d["lines"][str(SIX[0][1])]["sample"][0]["U"], dtype=np.int64)
    assert c41.b1_after(u, 2)["theta_level_matching"] is False
    assert c41.b1_after(np.zeros((1, 28), dtype=np.int64), 2)["min_dual_h"] == "1/6"


def test_r763_all_spectator_lines():
    d = c41.load()["all_lines"]
    assert sum(1 for k in d if k.startswith("2:")) == 3
    assert sum(1 for k in d if k.startswith("3:")) == 40
    six = [v for v in d.values() if v["r714"]]
    assert len(six) == 6
    for v in six:
        assert v["stable"] == 0
        assert sorted(map(tuple, v["fix_algebra"]["comps"])) == [(2, 1.0), (6, 1.0), (6, 1.0)]
    # the pattern: a consistent completion exists iff a^2 = 0 mod p (a not a root class)
    for v in d.values():
        assert (v["stable"] > 0) == (v["a2_mod"] == 0)
    good = [v for v in d.values() if v["stable"]]
    assert len(good) == 13
    for v in good:   # no level-1 su(3) (6 roots at level 1) in the spectator E8
        assert not any(n == 6 and lv == 1.0 for n, lv in v["fix_algebra"]["comps"])


def test_r764_g0_samples():
    d = c41.load()["g0_samples"]
    assert len(d) == 13
    rows = [r for v in d.values() for r in v["rows"]]
    assert len(rows) == 52 and all(r["consistent"] for r in rows)
    kinds = {(r["roots"], tuple(map(tuple, r["g0"]))) for r in rows}
    assert {k[0] for k in kinds} == {"D4 + E8^2", "A2^3 + E6^2", "A2 + D4 + E6"}
    assert len(kinds) == 5
    for r in rows:
        f = [(t, lv) for t, lv in r["g0"]]
        su3_1 = [x for x in f if x == ("su(3)", 1.0)]
        su5_up = [x for x in f if x[1] == 1.0 and x[0] in ("su(5)", "su(6)", "su(7)", "su(8)",
                                                           "su(9)", "so(10)", "e6", "e7")]
        # a level-1 colour that is not inside a level-1 factor with an su(5) (R720: k_Y >= 17/3)
        if su3_1 and r["roots"] != "D4 + E8^2":
            assert not su5_up
