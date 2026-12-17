"""R640-R645 (notes/astra-line21.md): the copy-1 lemma (hidden share of k_Y >= 5/3 on all 1098
pairs), the centralizer charge audit (dot's ASTRA-R474-CENTRALIZADOR as a regression), the
index-level rescue of the k_Y = 2 point, the SUSY-scale scan and the physical-charge pass.
Fast subset (~1-3 min); the full runs are in tests/data/astra_line21.json.
Author: opus-5.5-high (2026-12-16)."""

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "src"), str(ROOT / "tests")]

DATA = json.loads((ROOT / "tests" / "data" / "astra_line21.json").read_text())
R474 = {"s1": [0, 0, 0, 1, 0, 0], "p": [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6],
        "pair": [4, 2]}
R471 = {"s1": [0, 0, 0, 1, 0, 3], "p": [[1, 1, 1, 1], [1, 0, 1, 0, 0, 3], [3, 1, 0, 0, 0, 0]],
        "pair": [2, 1]}


@pytest.fixture(autouse=True)
def _fine_scale():
    """Hold three_family_point.SCALE at the fine scale during each test (as test_astra_line19)."""
    import astra_line15_scan as S15

    import strings4d.three_family_point as tfp
    tfp.SCALE = S15.FINE_SCALE
    yield
    tfp.SCALE = 6


_CACHE: dict = {}


def _setup(case):
    import astra_line21 as L
    k = json.dumps(case)
    if k not in _CACHE:
        _CACHE[k] = L.setup(case["s1"], case["p"], *case["pair"])
    return _CACHE[k]


def _r474_y():
    import astra_line20_audit as AU
    return next(r["y"] for r in AU.cases() if r["s1"] == R474["s1"] and r["p"] == R474["p"]
                and r["pair"] == R474["pair"])


def test_copy_one_lemma_all_pairs():
    """R640: on every one of the 1098 pairs the three Q classes (one weight each, same sign,
    only in copy 1) fix the copy-1 part of y: the kernel of the Q conditions in the hypercharge
    space has zero copy-1 projection and the copy-1 share is exactly 1/3. With R530 (k_Y >= 2)
    the hidden share k_Y - 1/3 is >= 5/3 on all pairs."""
    cen = DATA["census"]
    assert len(cen) == len({r["key"] for r in cen}) == 1098
    for r in cen:
        assert r["nq"] == 3 and r["q_only_copy1"]
        assert r["kernel_copy1_rank"] == 0 and r["copy1_share"] == "1/3"
    assert len(DATA["groups"]) == 13
    assert sum(g["pairs"] for g in DATA["groups"].values()) == 1098


def test_copy_one_lemma_recomputed():
    """R640 recomputed exactly on the R474 pair."""
    import astra_line21 as L
    lem = L.copy_one_lemma(_setup(R474))
    assert lem["kernel_copy1_rank"] == 0 and lem["copy1_share"] == "1/3"
    assert lem["q_rank"] == 3 and lem["q_only_copy1"]


def test_centralizer_matches_dot():
    """R641: dot's numbers at the R474 point. Whole-factor rule (R570): 43 free fractional
    weights, 39 chiral under K, net 9 true singlets with Y = +1/2; full centralizer (SU(6) keeps
    SU(3) x SU(2)): 16, 12, 6. Violations of the centre rule unchanged (160)."""
    import astra_line21 as L
    s = _setup(R474)
    y = [Fraction(t) for t in _r474_y()]
    want = {"factor": (43, 39, 9), "centralizer": (16, 12, 6)}
    for mode, (free, chiral, sing) in want.items():
        fq = L.FastQuant(s, *R474["pair"], mode=mode)
        a = fq.check(y)
        assert a["free"] == free and a["violations"] == 160
        assert L.Rescue(s, *R474["pair"], y, fq).pattern([])["free_chiral"] == chiral
        assert fq.singlet_index(s["wts"], y, a["unbroken"]) == {"-1/2 0": -sing, "1/2 0": sing}
    groups = L.FastQuant(s, *R474["pair"]).check(y)["groups"]
    assert [5, 2, 2, 6] in groups and [5, 2, 1, 2] in groups       # SU(3) x SU(2) inside SU(6)


def test_audit_r471_unchanged():
    """R641: the two R471 hypercharges keep their R534 verdicts with the centralizer: 37/15 has
    quantised charges, 7/3 has 160 centre violations."""
    import astra_line21 as L
    rows = [r for r in DATA["reaudit"] if r["s1"] == R471["s1"] and r["p"] == R471["p"]
            and r["pair"] == R471["pair"]]
    assert len(rows) == 1 and rows[0]["phys"]["ky"] == "37/15"
    s = _setup(R471)
    fq = L.FastQuant(s, *R471["pair"])
    assert fq.check(rows[0]["phys"]["y"])["violations"] == 0
    assert rows[0]["by_ky"]["7/3"]["viol_min"] == 160


def test_reaudit_sample():
    """R641: re-audit of all subspaces of the R534 sample and of the 18 pairs with 19/9: the
    centralizer lowers the free counts (43 -> 16, 90 -> 54, 63 -> 54, 24 -> 18) but no new
    hypercharge passes; the only physical one is 37/15 at R471."""
    phys = [r["phys"]["ky"] for r in DATA["reaudit"] if r["phys"]]
    assert phys == ["37/15"]
    for r in DATA["reaudit"]:
        for ky, v in r["by_ky"].items():
            assert v["free_min"] <= v["old_free_min"]
            assert v["viol_min"] == v["old_viol_min"]
            if ky == "2":
                assert (v["free_min"], v["old_free_min"]) == (16, 43)


def test_rescue_r474_data():
    """R642: at the R474 point, breaking the two copy-0 SU(2), the copy-1 SU(3)' and the
    SU(3) x SU(2) left of the copy-2 SU(6) (keeping the copy-3 E6) leaves no light free
    fractional weight and no centre violation among light weights; a root-clash-free Cartan
    D-flat set of Y-neutral SM singlets breaks all of them, and all 110 then-free fractional
    weights have gauge-allowed (weight-sum) mass partners of degree <= 4."""
    r = DATA["rescue"]
    pat = r["minimal_pattern"]
    assert pat["free_chiral"] == 0 and pat["viol_chiral"] == 0
    assert [g[:2] for g in pat["broken_groups"]] == [[0, 0], [1, 0], [3, 1], [5, 2], [5, 2]]
    assert r["broken_by_vevs"] == pat["broken"]
    assert r["matched"] == r["targets"] == 110 and r["clashes"] == 0
    assert r["true_singlets_after"] == {} and r["true_singlets_before"] == {"-1/2 0": -6,
                                                                            "1/2 0": 6}


def test_rescue_r474_dflat_exact():
    """R642: the stored vev set is exactly D-flat (a positive rational null vector of its
    weights) and has no pair of weights differing by a root."""
    import astra_line21 as L
    import sympy as sp
    s = _setup(R474)
    res = L.Rescue(s, *R474["pair"], _r474_y())
    vev = DATA["rescue"]["vevs"]
    assert not res.roots_between(vev)
    pos = L._positive(res.fq.W[vev].astype(float))
    assert pos.min() > 0
    # exact: write the LP vector in an exact null-space basis, round the coefficients to
    # rationals and check that the exact null vector obtained is still positive
    mat = sp.Matrix(res.fq.W[vev].T.tolist())
    basis = sp.Matrix.hstack(*mat.nullspace())
    nb = np.array(basis.tolist(), dtype=float)
    coef = np.linalg.lstsq(nb, pos, rcond=None)[0]
    c = sp.Matrix([sp.Rational(round(x * 10**6), 10**6) for x in coef])
    v = basis * c
    assert mat * v == sp.zeros(mat.rows, 1)
    assert all(x > 0 for x in v)


def test_susy_scale_does_not_help():
    """R643: with k_Y = 2 and the R474 thresholds, lowering M_SUSY raises sin^2 and lowers
    alpha_s, but even at M_SUSY = 100 GeV (one loop) alpha_s = 0.19 > 0.118 and sin^2 = 0.218
    < 0.231; the thresholds needed (x, y) ~ (6.2, 1.9) are far from R474's (3.64, 0.38)."""
    import strings4d.gauge_running as G
    d = (-2.14383, 43.6055, 48.42922)
    lo = G.ky_prediction(2.0, 100.0, delta=d)
    assert 0.185 < lo["alpha_s"] < 0.195 and 0.215 < lo["sin2"] < 0.22
    prev = None
    for ms in (1e2, 1e3, 1e4, 1e6):
        a = G.ky_prediction(2.0, ms, delta=d)["alpha_s"]
        assert prev is None or a > prev
        prev = a
    x, y = G.ky_needed(2.0, 100.0)
    assert x > 6 and y > 1.8


def test_pass_physical_floor():
    """R644: the cut-5/2 pass with the centralizer audit on 8 new pairs of each of the 13
    invariant groups (104 pairs; 142 with the R534 sample): no physical hypercharge below 37/15,
    37/15 physical on all 8 new pairs of the R471 group and nowhere else, and no solution below
    5/2 pairs everything under the full unbroken group."""
    pas = DATA["pass"]
    sample = {g for g, v in DATA["groups"].items() if v.get("sample")}
    assert len(pas) == 104 and {r["inv"] for r in pas} == set(DATA["groups"]) == sample
    keys = {json.dumps([r["s1"], r["p"], r["pair"]]) for r in pas}
    assert len(keys) == 104
    phys = {}
    for r in pas:
        assert r["status"] in ("certified", "found", "no-solution")
        assert r.get("full_pairing") is None
        for ky in r.get("by_ky", {}):
            assert Fraction(ky) >= 2
        if r.get("phys"):
            assert r["phys"]["ky"] == "37/15"
            phys.setdefault(r["inv"], 0)
            phys[r["inv"]] += 1
    assert phys == {"d7a5d8026c4f": 8}


def test_limit_pair_closed():
    """R645: the R531 node-limit pair has no hypercharge with k_Y < 19/9."""
    r = DATA["limit_pair"]
    assert r["s1"] == [0, 0, 0, 1, 0, 3] and r["pair"] == [5, 4]
    assert r["kmax"] == "19/9" and r["status"] == "certified" and r["n_sols"] == 0
