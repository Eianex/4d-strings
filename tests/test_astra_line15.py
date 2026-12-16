"""R325-R328: other copy-1 (visible) shifts, with colour and weak split under <g^3> (astra's line,
#130; opus-5.5-high, 2026-12-16).

Note: notes/astra-line15.md. Scripts: scripts/astra_line15_scan.py (classification of the copy-1
Kac points, level matching, pair scan) and scripts/astra_line15_stage2.py (hypercharge search,
b' of both planes, unification screen). Data: tests/data/astra_line15.json.

Six of the nine copy-1 shifts are not in the E6 root lattice, so the left momenta have 18 p
integral: the fixtures set three_family_point.SCALE = 18 and restore it afterwards.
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
# The k_Y = 5/3 solution of the scan (a copy-3 factor broken): s1, s0, s2, s3.
HIT5 = ((1, 0, 0, 1, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0, 1, 3), (0, 0, 1, 0, 0, 3))
HIT = ((1, 0, 0, 1, 0, 0), ((0, 0, 0, 0), (0, 0, 0, 0, 0, 2), (0, 0, 1, 0, 1, 1)))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def _s15_module():
    return _load("astra_line15_scan")


@pytest.fixture
def s15(_s15_module, monkeypatch):
    # per test, not per module: under pytest-xdist's default load distribution, tests of other
    # modules run between ours on the same worker and must see the default SCALE
    import strings4d.three_family_point as tfp
    monkeypatch.setattr(tfp, "SCALE", _s15_module.FINE_SCALE)
    return _s15_module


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
def hit(_s15_module):
    import strings4d.three_family_point as tfp
    old = tfp.SCALE
    tfp.SCALE = _s15_module.FINE_SCALE
    try:
        return _hit(_s15_module)
    finally:
        tfp.SCALE = old


def _hit(s15):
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


def test_scan_summary():
    """R326-R328 from the data file. Bounded scan: every y0 = 0 point of the nine shifts (3030),
    660 three-family split pairs in 636 points (100 / 60 per shift); stage 2 (hypercharge search
    with every other factor kept and with each one broken in turn) on the first 31 pairs:
    6 admit an exact SM hypercharge, k_Y in {5/3, 19/9, 8/3}, always with a hidden factor
    broken; the b' sample (24 pairs) has plane-2 b'_3 - b'_2 < 0 (-8 or -24) and plane-3
    b'_3 = b'_2 everywhere."""
    per = DATA["per_s1"]
    assert sorted(per) == sorted("".join(map(str, s)) for s in _load("astra_line15_scan").SPLIT)
    assert sum(d["points"] for d in per.values()) == 3030
    assert all(d["y0zero"] == d["points"] for d in per.values())
    assert sum(d["hits"] for d in per.values()) == 660
    assert sum(d["hit_points"] for d in per.values()) == 636
    assert sorted(d["hits"] for d in per.values()) == [60] * 6 + [100] * 3
    st = DATA["stage2"]
    assert len(st) == 31 and all(r["status"] == 0 for r in st)
    assert sum(1 for r in st if r["sols"]) == 6
    assert Counter(s["ky"] for r in st for s in r["sols"]) == {"19/9": 36, "8/3": 8, "5/3": 4}
    assert all(s["broken"] is not None for r in st for s in r["sols"])
    b = [r["b_cw"] for r in st if "b_cw" in r]
    assert len(b) == 24
    assert Counter(r["bp2"][1] - r["bp2"][0] for r in b) == {-8: 18, -24: 6}
    assert all(r["bp3"][0] == r["bp3"][1] for r in b)


def test_unified_copy1_hypercharges_are_five_thirds(s15):
    """R329 (exact, rational): for every split pair of the nine shifts, the hypercharges inside
    the copy-1 Cartan that give one 27 of E6 a full SM family all have k_Y = 5/3 and lie in the
    <g^3> SU(6) that holds colour; in the six SU(5) x SU(2) shifts one of them also lies in the
    <g^2> SU(5) (Georgi-Glashow type), in the three SU(3)^3 shifts none does. So a colour/weak
    split under <g^3> does not force k_Y > 5/3 at the level of group theory."""
    for s1 in s15.SPLIT:
        r = s15.classify(s1)
        for ci, wi in r["split"]:
            u = s15.unified_hypercharges(s1, ci, wi)
            assert u and {x["ky"] for x in u} == {"5/3"}
            assert all(x["in_g3_colour_factor"] for x in u)
            gg = {x["in_g2_colour_factor"] for x in u}
            assert gg == ({False, True} if r["g2"] == ["24/4", "3/1"] else {False})


@pytest.mark.parametrize("label", ["P2", "LINE15"])
def test_five_thirds_is_mixed_not_unified(s15, label):
    """R330: the two k_Y = 5/3 hypercharges (P2 of R116, visible pair, old copy-1 shift; and the
    line-15 solution at HIT5) are spread over three E6 copies, 2|y_c|^2 = (0, 1/3, 2/3, 2/3);
    5/3 is already the rational minimum k_min = 2 q^T (Q G^-1 Q^T)^+ q forced by the observed
    states (with the kept factors and with every hidden factor broken), and no hypercharge
    inside copy 1 alone gives the observed charges."""
    km = _load("astra_line15_kmin")
    from strings4d.three_family_point import dot
    from test_copy0_shift_scan import total_shift
    st2 = _load("astra_line14_stage2")
    if label == "P2":
        ts = total_shift((0, 0, 0, 0), (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1))
        total, facs, w = km.setup(ts)
        c, wk, n = km.visible_pair(facs, w)
        broken = None
    else:
        ts = s15.total_shift1(*HIT5)
        total, facs, w = km.setup(ts)
        c, wk, n, broken = 3, 2, -3, 6
    c3 = (1, 0) if n > 0 else (0, 1)
    kept = [i for i in range(len(facs)) if i not in (c, wk, broken)]
    _, sols = st2.hypercharges(total, facs, w, c, wk, kept, c3, 20000, subspaces=True)
    y = next(y for y, det in sols if det and 2 * dot(y, y) == Fraction(5, 3))
    r = km.analyse(ts, c, wk, kept, c3, y, label)
    assert r["copy_split"] == ["0", "1/3", "2/3", "2/3"]
    assert r["kmin_kept"] == r["kmin_all_broken"] == "5/3"
    assert r["kmin_copy1_only"] is None


def test_threshold_structure_obstruction():
    """R331 (exact algebra, assuming the per-plane form Delta_a = b'_a X_plane): if Y and colour
    share their <g^3> factor (b'_Y = b'_3 in plane 2) and colour and weak share their <g^2>
    factor (b'_3 = b'_2 in plane 3), then x + y = (b'_2 - b'_Y)^(3) X_3 / 4 pi, so plane 2 drops
    out of x + y; the data need x + y = 4.97 > 0 at k_Y = 5/3. With Y also in that <g^2> factor
    the right side vanishes: impossible for any X. The line-15 k_Y = 5/3 solution has plane-2
    (b'_Y, b'_2, b'_3) = (4, 12, 4) and plane-3 (17.1, 9, 9): it needs X_3 < 0 (and X_2 < 0)."""
    import strings4d.gauge_running as G
    x, y = G.ky_needed(5 / 3)
    assert x > 0 and y > 0 and abs(x + y - 4.97) < 0.02
    sol = next(s for r in DATA["stage2"] for s in r["sols"] if s["ky"] == "5/3")
    p2, p3 = sol["bp2"], sol["bp3"]                       # (Y, SU(2), SU(3))
    assert p2[0] == p2[2] and p3[1] == p3[2]
    assert p3[1] - p3[0] < 0 and p2[2] - p2[1] < 0
    assert sol["fit"][2] < 0 and sol["fit"][3] < 0


def test_kmin_summary():
    """R330 from tests/data/astra_line15_kmin.json (scripts/astra_line15_kmin.py): for the 43
    embeddings with an exact hypercharge (P2 of R116, the 36 pairs of R247, 6 of line 15),
    the rational minimum k_min over the observed-state constraints (plus Y orthogonal to the
    anomalous U(1)) never drops when every hidden factor may break, equals the found k_Y in 38
    and is below it in 5; its least value is 5/3 (P2 and the line-15 solution); a hypercharge
    inside copy 1 alone is impossible in all 43; 34 have fractionally charged states.
    R328: the plane-3 b' of colour and weak are equal (15, 15) at all 18 sampled pairs of the
    three SU(3)^3 shifts, where colour and weak sit in different <g^2> factors."""
    d = json.loads((ROOT / "tests" / "data" / "astra_line15_kmin.json").read_text())
    k = d["kmin"]
    assert len(k) == 43
    assert Counter(r["label"].split()[0] for r in k) == {"P2": 1, "R247": 36, "line15": 6}
    assert all(r["kmin_kept"] == r["kmin_all_broken"] for r in k)
    assert all(r["kmin_copy1_only"] is None for r in k)
    assert sum(Fraction(r["ky"]) == Fraction(r["kmin_kept"]) for r in k) == 38
    assert all(Fraction(r["ky"]) >= Fraction(r["kmin_kept"]) for r in k)
    assert min(Fraction(r["kmin_kept"]) for r in k) == Fraction(5, 3)
    assert sorted(r["label"].split()[0] for r in k if r["kmin_kept"] == "5/3") == ["P2", "line15"]
    assert sum(1 for r in k if r["em_charges"].get("fractional")) == 34
    b = d["bprime_root_lattice"]
    assert len(b) == 18 and all(r["bp3"] == [15.0, 15.0] for r in b)
    assert Counter(r["bp2"][1] - r["bp2"][0] for r in b) == {-8: 12, -24: 6}
