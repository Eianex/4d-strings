"""R530-R534 (notes/astra-line19.md): the k_Y floor on all 1098 unprotected y > 0 pairs, the
y = +1.21 minimum 19/9, the copy-1 share 1/3 and the charge audit of the hits. Fast subset
(~2-4 min); the full runs are in tests/data/astra_line19.json.
Author: opus-5.5-high (2026-12-16)."""

import json
import sys
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "src"), str(ROOT / "tests")]

DATA = json.loads((ROOT / "tests" / "data" / "astra_line19.json").read_text())
L20 = json.loads((ROOT / "tests" / "data" / "astra_line20.json").read_text())


@pytest.fixture(autouse=True)
def _fine_scale():
    """Hold three_family_point.SCALE at the fine scale during each test (as test_astra_line18)."""
    import astra_line15_scan as S15

    import strings4d.three_family_point as tfp
    tfp.SCALE = S15.FINE_SCALE
    yield
    tfp.SCALE = 6


def _new_k2():
    """A k_Y = 2 pair found by this pass that is not one of the R474 pairs."""
    old = {json.dumps([c["s1"], c["p"], c["pair"]]) for c in L20["cases"]}
    return next(r for r in DATA["records"] if r["min_ky"] == "2"
                and json.dumps([r["s1"], r["p"], r["pair"]]) not in old)


def test_floor_complete():
    """R530: every one of the 1098 y > 0 pairs went through an exact pass with cut >= 2 and no
    pair has a hypercharge with k_Y < 2. R531: no y = +1.21 pair reaches k_Y = 2."""
    recs = DATA["records"]
    assert DATA["pairs"] == len(recs) == 1098
    for r in recs:
        assert Fraction(r["kmax"]) >= 2
        assert r["status"] in ("certified", "no-solution", "found", "limit")
        if r["min_ky"] is not None:
            assert Fraction(r["min_ky"]) >= 2
    lim = [r for r in recs if r["status"] == "limit"]
    assert len(lim) == 1 and lim[0]["certified_below"] == "41/20"
    hi = [r for r in recs if r["y"] > 1]
    assert len(hi) == 450
    assert all(r["run"] == "k212" for r in hi)
    assert {r["min_ky"] for r in hi} == {None, "19/9"}
    assert sum(r["min_ky"] == "19/9" for r in hi) == 18
    lo2 = [r for r in recs if r["y"] < 1 and r["min_ky"] == "2"]
    assert len(lo2) >= 127
    assert all(r["split"] == ["0", "1/3", "5/3", "0"] or r["split"] == ["0", "1/3", "0", "5/3"]
               for r in lo2)


def test_new_k_y_two_is_an_sm_hypercharge():
    """R530: a new k_Y = 2 pair (not in R474) checked independently: orthogonal to colour, weak
    and the anomalous U(1), exactly three SM families net."""
    import astra_line17_scan as A
    import astra_line19_floor as G

    import strings4d.three_family_point as T
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    r = _new_k2()
    sol = next(s for s in DATA["k2_solutions"] if s["key"] == G.key(r))
    y = [Fraction(t) for t in sol["y"]]
    assert 2 * T.dot(y, y) == 2
    mo = A._model()
    _, b1, g1, _ = mo
    ts, facs = A.setup_point(tuple(r["s1"]), tuple(tuple(x) for x in r["p"]))
    c, w = r["pair"]
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    assert T.dot(T.anomalous_vector(total, b1, g1), y) == 0
    assert all(T.charge(x, y) == 0 for f in (facs[c], facs[w]) for x in f.simple)
    st = T.sm_states(chiral_weights_fast(total, weight_matrix(g1, b1)), facs, c, w, [y])
    net = sum(m if lab == (1, 0) else -m for lab, wd, m, _ in st if wd == 2 and lab != (0, 0))
    cls = T.classify(st, (1, 0) if net > 0 else (0, 1))
    assert T.is_three_families(cls, [T.charge(x, y) for *_, x in cls])


def test_copy_one_share_is_one_third():
    """R533: the three Q weights live in copy 1 only, each with multiplicity 1 and the same
    sign, so all three need Y = 1/6; the minimum of k_Y under these three equations alone is
    exactly 1/3, and it is reached inside copy 1. Every solution found has copy-1 share 1/3."""
    import astra_line18_floor as F
    import numpy as np

    from strings4d.three_family_point import LF, dot
    r = _new_k2()
    s = F.setup(r["s1"], r["p"], *r["pair"])
    qs = [(cl, sg, m, wv, f) for (cl, sg, m, wv), f in zip(s["cls"], s["forms"], strict=True)
          if cl == "Q"]
    assert len(qs) == 3 and {(sg, m) for _, sg, m, _, _ in qs} == {(1, 1)}
    for *_, wv, _ in qs:
        v = list(np.array(wv) @ LF)
        assert all(x == 0 for i, x in enumerate(v) if not 6 <= i < 12)
    aff = F.IntAffine(len(s["ys"]))
    for *_, f in qs:
        a, _ = F.int_form(list(f) + [Fraction(1, 6)])
        aff = aff.add(a[:-1], a[-1])
    y = F.min_y(aff, s)
    assert 2 * dot(y, y) == Fraction(1, 3)
    assert F.copy_split(y) == ["0", "1/3", "0", "0"]
    for rec in DATA["records"]:
        if rec["split"] is not None:
            assert rec["split"][1] == "1/3"


def test_quant_matches_r570():
    """The cached charge audit (astra_line19_floor.Quant) gives the numbers of R570 at the
    first R474 pair: 272 fractional left weights, 43 free (Q = +-1/2), 160 centre violations."""
    import astra_line19_floor as G
    import astra_line20_audit as AU
    c = L20["cases"][0]
    y = next(x["y"] for x in AU.cases() if x["s1"] == c["s1"] and x["p"] == c["p"])
    q = G.Quant(c["s1"], c["p"], *c["pair"])
    res = q.check(y)
    assert res["fractional"] == c["fractional_weights"] == 272
    assert res["free"] == c["free_fractional_weights"] == 43
    assert res["violations"] == c["quantisation_violations_min"] == 160
    assert res["free_charges"] == ["-1/2", "1/2"]


def test_quant_data():
    """R534: no k_Y = 2 subspace (12 pairs) and no 19/9 subspace (18 y = +1.21 pairs) has
    quantised electric charges; in the 38-pair sample with every solution below 5/2 audited, the
    only one that passes is k_Y = 37/15 at the R471 pair (no free fractional weight, Q mod 1 a
    centre element of SU(3)_c x SU(3) x SU(5) x SU(5)); recomputed with astra_line20_audit."""
    qd = DATA["quant"]
    for r in qd:
        assert r["checked"] == sum(b["n"] for b in r["by_ky"].values())
    main = [r for r in qd if r["src"] in ("quant_k2", "quant_k212")]
    assert len(main) == 30 and all(r["first_ok"] is None for r in main)
    assert {k for r in main for k in r["by_ky"]} == {"2", "19/9"}
    ok = [r for r in qd if r["first_ok"] is not None]
    assert len(ok) == 1 and ok[0]["first_ok"]["ky"] == "37/15"
    assert ok[0]["by_ky"]["7/3"]["viol_min"] > 0
    aud = DATA["r534"]["audit"]
    assert aud["free_fractional_weights"] == 0 and aud["quantisation_violations_min"] == 0
    assert aud["hidden_unbroken"] == [2, 4, 4]


def test_couplings():
    """R532: rigid thresholds and running at the k_Y = 2 and 19/9 hits (data)."""
    cp = DATA["couple"]
    assert len(cp) == 30
    two = {(r["result"]["x"], r["result"]["running"]["mssm_2l"]["sin2"]) for r in cp
           if r["sol"]["ky"] == "2"}
    nine = {(r["result"]["x"], r["result"]["running"]["mssm_2l"]["sin2"]) for r in cp
            if r["sol"]["ky"] == "19/9"}
    assert two == {(3.6406, 0.2169)}
    assert nine == {(0.8262, 0.19723)}
    r34 = DATA["r534"]["result"]
    assert r34["x"] < 0 and r34["running"]["mssm_2l"]["alpha_s"] is None
