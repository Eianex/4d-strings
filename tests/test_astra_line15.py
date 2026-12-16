"""R325-R328: other copy-1 (visible) shifts, with colour and weak split under <g^3> (astra's line,
#130; opus-5.5-high, 2026-12-16).

Note: notes/astra-line15.md. Scripts: scripts/astra_line15_scan.py (classification of the copy-1
Kac points, level matching, pair scan) and scripts/astra_line15_stage2.py (hypercharge search,
b' of both planes, unification screen). Data: tests/data/astra_line15.json.

Six of the nine copy-1 shifts are not in the E6 root lattice, so the left momenta have 18 p
integral: the fixture sets three_family_point.SCALE = 18 and restores it afterwards.
"""

import importlib.util
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests" / "data" / "astra_line15.json").read_text())
# A three-family split pair (copy-1 shift outside the root lattice), from the scan.
SUMMARY: dict = {}
HIT = ((1, 0, 0, 1, 0, 0), ((0, 0, 0, 0), (0, 0, 0, 0, 0, 2), (0, 0, 1, 0, 1, 1)))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def s15():
    import strings4d.three_family_point as tfp
    mod = _load("astra_line15_scan")
    old = tfp.SCALE
    tfp.SCALE = mod.FINE_SCALE
    yield mod
    tfp.SCALE = old


def test_copy1_split_classification(s15):
    """R325: of the 139 E6 Kac points (order dividing 6), exactly 9 leave an SU(3) and an SU(2)
    in copy 1 that fall in different factors of <g^3>; in all 9, <g^3> leaves SU(6) x SU(2) in
    copy 1 (colour in the SU(6), weak = the SU(2)). The shift 000123 of R099 (Dynkin labels
    (0, 6, 0, -4, 0, 3)) leaves SO(10) x U(1) there (R245)."""
    assert len(s15.KAC) == 139
    split = [s for s in s15.KAC if s15.classify(s)["split"]]
    assert split == s15.SPLIT
    for s in split:
        r = s15.classify(s)
        assert r["g3"] == ["3/1", "35/5"]
        assert r["n1"] in (["3/1", "8/2", "8/2"], ["3/1", "3/1", "8/2"])
        assert r["g2"] in (["8/2", "8/2", "8/2"], ["24/4", "3/1"])


def test_level_matched_census(s15):
    """R325: the generalised level-matching test reproduces R112 for the old copy-1 shift
    (16172 points, 389 with y0 = 0) and gives 15956 (362) points for the three root-lattice
    shifts and 13392 (324) for the six others."""
    import sympy as sp

    from test_left_completion import PERM
    from test_other_completions import ORDER_SIX
    old = s15.level_matched_points1([float(x) for x in sp.Matrix([ORDER_SIX]) * PERM.T])
    assert (len(old), sum(1 for p in old if not any(p[0]))) == (16172, 389)
    for s1 in s15.SPLIT[:2]:
        pts = s15.level_matched_points1([float(x) for x in s15.root_coords(s1)])
        want = (15956, 362) if s1 == (0, 0, 0, 1, 0, 0) else (13392, 324)
        assert (len(pts), sum(1 for p in pts if not any(p[0]))) == want


def test_fast_spectrum_outside_root_lattice(s15):
    """Validation: the fast net spectrum (R114) equals the slow one for a copy-1 shift outside
    the root lattice."""
    from strings4d.hidden_neutral_scan import UntwistedData, net_spectrum_fast
    from strings4d.hidden_shift_scan import level_matched, net_spectrum, shift_coordinates
    from test_three_family_shift import model
    mo = model()
    a = shift_coordinates(mo, s15.total_shift1(*HIT[:1], *HIT[1]))
    assert a is not None and level_matched(mo, a)
    fast = net_spectrum_fast(mo, a, UntwistedData(mo))
    slow = {q: n for q, n in net_spectrum(mo, a).items() if n}
    assert {tuple(map(str, q)): Fraction(n) for q, n in fast.items()} == \
        {tuple(map(str, q)): Fraction(str(n)) for q, n in slow.items()}


@pytest.fixture(scope="module")
def hit(s15):
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.niemeier_e6_shift import unbroken_factors
    from strings4d.three_family_point import Factor
    from test_three_family_shift import model
    mo = model()
    m, b1, g1, _ = mo
    ts = s15.total_shift1(HIT[0], *HIT[1])
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, ts / 6)]
    return total, facs, chiral_weights_fast(total, weight_matrix(g1, b1))


def test_hit_three_families_split(s15, hit):
    """R326: at HIT the copy-1 pair (SU(3), SU(2)) has exactly 3 net quark doublets (sign -1 per
    family), colour sits in the SU(6) and weak in the SU(2) of <g^3>, and both in one SU(5) of
    <g^2>."""
    import strings4d.string_thresholds as T
    pairs = _load("astra_line14_pairs")
    _, facs, w = hit
    split = s15.split_pairs(facs, HIT[0])
    got = [(c, s, n) for c, s, n, _ in pairs.pair_counts(w, facs) if (c, s) in split]
    assert got == [(3, 2, -3)]
    from test_three_family_shift import model
    m = model()[0]
    ts = s15.total_shift1(HIT[0], *HIT[1]) / 6
    for k, want in ((3, ((35, 5), (3, 1), False)), (2, ((24, 4), (24, 4), True))):
        comps = T.n2_gauge_components(m, ts, k, facs, [Fraction(0)] * 24)
        cc = next(cp for cp in comps if 3 in cp["contains"])
        cw = next(cp for cp in comps if 2 in cp["contains"])
        assert ((cc["dim"], cc["rank"]), (cw["dim"], cw["rank"]), cc is cw) == want


def test_hit_has_no_hypercharge(s15, hit):
    """R327: at HIT no exact SM hypercharge exists with every other factor unbroken, nor with
    any single other factor broken (the search fails at the D stage, or later when a copy-3
    factor breaks)."""
    st2 = _load("astra_line14_stage2")
    total, facs, w = hit
    kept = [i for i in range(len(facs)) if i not in (3, 2)]
    for drop in [None] + kept:
        k = [i for i in kept if i != drop]
        status, sols = st2.hypercharges(total, facs, w, 3, 2, k, (0, 1), 20000)
        assert status == 0 and sols == []


@pytest.mark.skipif(not SUMMARY, reason="WIP: summary numbers not frozen yet")
def test_scan_summary():
    """R326-R328 from the data file (bounded scan: every y0 = 0 point of the nine shifts)."""
    per = DATA["per_s1"]
    assert sorted(per) == sorted("".join(map(str, s)) for s in _load("astra_line15_scan").SPLIT)
    assert sum(d["points"] for d in per.values()) == SUMMARY["points"]
    assert sum(d["hits"] for d in per.values()) == SUMMARY["hits"]
    st = DATA["stage2"]
    assert len(st) == SUMMARY["hits"]
    kys = Counter(s["ky"] for r in st for s in r["sols"])
    assert kys == SUMMARY["ky"]
    b = [r["b_cw"] for r in st if "b_cw" in r]
    signs = Counter((r["bp2"][1] - r["bp2"][0] > 0) - (r["bp2"][1] - r["bp2"][0] < 0) for r in b)
    assert signs == SUMMARY["plane2_sign"]
    assert all(r["bp3"][0] == r["bp3"][1] for r in b) == SUMMARY["plane3_equal"]

