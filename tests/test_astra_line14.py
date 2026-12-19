"""R245-R248: three families with colour and weak SU(2) outside the visible SO(10) (astra's line,
#130; opus-5.5-high, 2026-12-16).

Note: notes/astra-line14.md. Scripts: scripts/astra_line14_pairs.py (pair scan),
scripts/astra_line14_stage2.py (hypercharge search and N = 2 screen). Data:
tests/data/astra_line14_pairs.json (scanned points; every new three-family pair with its
stage-2 record).
"""

import importlib.util
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests" / "data" / "astra_line14_pairs.json").read_text())
P2 = ((0, 0, 0, 0), (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1))
TRI = ((0, 0, 0, 0), (0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 0))      # copies 2, 3: SU(3)^2 x SU(2)
BEST = ((0, 3, 0, 0), (0, 0, 0, 1, 0, 3), (2, 1, 0, 0, 1, 0))     # plane-2 b'_3 - b'_2 = +8
ZERO = [Fraction(0)] * 24


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def tools():
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.niemeier_e6_shift import unbroken_factors
    from strings4d.three_family_point import Factor
    from test_copy0_shift_scan import model, total_shift
    mo = model()
    m, b1, g1, _ = mo
    unt, wm = UntwistedData(mo), weight_matrix(g1, b1)
    cache = {}

    def point(p):
        if p not in cache:
            total = net_spectrum_fast(mo, shift_coordinates(mo, total_shift(*p)), unt)
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*p) / 6)]
            cache[p] = (total, facs, chiral_weights_fast(total, wm))
        return cache[p]
    return {"m": m, "point": point, "total_shift": total_shift}


def test_visible_pair_always_in_one_so10(tools):
    """R245: the copy-1 shift is the same at every point of the scan (000123), so the copy-1 roots
    of the <g^3> N = 2 theory (3 V.alpha integral) are the same 40 roots everywhere: one SO(10)
    containing SU(3)_c, SU(2)_s and SU(2)_t. Checked here at P2, at a trinification-like point
    and at a point with copy 0 shifted; with it, plane 2 gives Delta_3 - Delta_2 = 0 for every
    visible reading of the scan, whatever the hypercharge."""
    import strings4d.string_thresholds as T
    for p in (P2, TRI, BEST):
        _, facs, _ = tools["point"](p)
        vis = {i for i, f in enumerate(facs) if f.copy == 1}
        comps = T.n2_gauge_components(tools["m"], tools["total_shift"](*p) / 6, 3, facs, ZERO)
        so10 = [c for c in comps if vis & set(c["contains"])]
        assert len(so10) == 1 and so10[0]["dim"] == 45 and set(so10[0]["contains"]) == vis


def test_pair_counts_reproduce_visible_families(tools):
    """Validation: the pair count (SU(3)_c x SU(2)_w highest weights, other charges as
    multiplicity) gives the R116 visible families at P2, (s, t) = (-3, 0), and the stage-2
    search finds its two hypercharges k_Y = 5/3 and 17/3 (R116, R240)."""
    pairs = _load("astra_line14_pairs")
    st2 = _load("astra_line14_stage2")
    from strings4d.three_family_point import dot
    total, facs, w = tools["point"](P2)
    pc = pairs.pair_counts(w, facs)
    assert [(c, s, n) for c, s, n, _ in pc] == [(2, 1, -3), (2, 3, 0), (2, 4, 0)]
    kept = [0, 3, 4, 5, 6]
    status, sols = st2.hypercharges(total, facs, w, 2, 1, kept, (0, 1), 20000)
    assert status == 2 and sorted(str(2 * dot(y, y)) for y in sols) == ["17/3", "5/3"]


def test_hidden_three_family_pairs(tools):
    """R246: at the point with Kac 000100 in copies 2 and 3 (each SU(3) x SU(3) x SU(2) x U(1)),
    the visible pair has (s, t) = (-1, -1), but colour from the second SU(3) of copy 2 (or 3)
    gives exactly 3 net quark doublets with every SU(2): the visible ones and the SU(2) of copy
    2 or 3. The colour SU(3) sits in an SU(6) (dim 35) of <g^3>, the weak SU(2) of copy 2 in a
    separate SU(2) (dim 3): they are not in one N = 2 factor."""
    pairs = _load("astra_line14_pairs")
    st2 = _load("astra_line14_stage2")
    total, facs, w = tools["point"](TRI)
    pc = {(c, s): n for c, s, n, _ in pairs.pair_counts(w, facs)}
    assert pc[2, 1] == pc[2, 3] == -1
    assert {k: v for k, v in pc.items() if abs(v) == 3} == {
        (6, 1): 3, (6, 3): 3, (6, 4): 3, (6, 7): 3, (8, 1): -3, (8, 3): -3, (8, 4): -3,
        (8, 7): -3}
    scr = st2.n2_screen(tools["m"], TRI, facs, 6, 4, ZERO)
    assert scr["g3"] == {"colour": [35, 5], "weak": [3, 1], "same": False}
    assert scr["g2"]["same"] is False


def test_hidden_pair_has_no_kept_hypercharge(tools):
    """R247: for the pair (copy-2 colour, copy-2 SU(2)) of TRI, with every other factor unbroken,
    the staged search ends at the D stage with no subspace: the 3 quark doublets and 3 d^c are
    fixed, but the colour triplets that must pair up come in hidden multiplets (blocks of 3 and
    6 with one Y each) and a 2-dimensional U(1) space cannot pair them. No hypercharge either
    when the second SU(3) of copy 2 is allowed to break."""
    st2 = _load("astra_line14_stage2")
    total, facs, w = tools["point"](TRI)
    others = [i for i in range(len(facs)) if i not in (6, 4)]
    assert st2.hypercharges(total, facs, w, 6, 4, others, (1, 0), 20000) == (0, [])
    kept = [i for i in others if i != 5]
    assert st2.hypercharges(total, facs, w, 6, 4, kept, (1, 0), 20000) == (0, [])


def test_scan_summary():
    """R246, R247 on the data file: all 389 points with y0 = 0 and a random sample of 2478
    copy-0 shifted ones were scanned; 1202 new three-family pairs (colour or weak outside copy
    1) in 551 points; 572 went through stage 2. With every other factor unbroken, 36 pairs in 27
    points admit an SM hypercharge (none with y0 = 0); colour and weak share a <g^3> factor in
    14 of the 572 pairs and in none of the 36."""
    sc = DATA["scanned"]
    assert len(sc) == 2867 and sum(1 for p in sc if p.startswith("0000/")) == 389
    pts = DATA["points"]
    rows = [(k, r) for k, v in pts.items() for r in v["pairs"]]
    assert len(pts) == 551 and len(rows) == 1202
    assert all(abs(r[4]) == 3 and not r[5] for _, r in rows)
    kinds = Counter((r[2], r[3]) for _, r in rows)
    assert {k for k in kinds if 1 not in k} >= {(2, 2), (3, 3), (2, 3), (3, 2)}
    done = [(k, r) for k, r in rows if len(r) > 6]
    assert len(done) == 572
    assert all(r[6] == 0 for k, r in done if k.startswith("0000/"))
    hits = [(k, r) for k, r in done if r[7]]
    assert len(hits) == 36 and len({k for k, _ in hits}) == 27
    assert sum(1 for _, r in done if r[10]) == 14 and not any(r[10] for _, r in hits)
    assert Counter((r[2], r[3]) for _, r in hits) == {(3, 1): 11, (2, 2): 10, (2, 1): 8,
                                                      (3, 3): 6, (1, 2): 1}
    kys = {Fraction(x) for _, r in hits for x in r[7]}
    assert min(kys) == Fraction(23, 12) and Fraction(5, 3) not in kys


def test_new_hypercharge_live(tools):
    """R247, recomputed: at 1011/000200/000103 colour from an SU(3) of copy 3 and weak from the
    SU(2) of copy 3 give 3 families and two SM hypercharges with every other factor unbroken,
    both with k_Y = 2; colour sits in an SU(6) of <g^3>, weak in a separate SU(2)."""
    pairs = _load("astra_line14_pairs")
    st2 = _load("astra_line14_stage2")
    from strings4d.three_family_point import dot
    p = ((1, 0, 1, 1), (0, 0, 0, 2, 0, 0), (0, 0, 0, 1, 0, 3))
    total, facs, w = tools["point"](p)
    pc = {(c, s): n for c, s, n, _ in pairs.pair_counts(w, facs)}
    assert pc[7, 8] == -3 and pc[9, 8] == 3
    kept = [i for i in range(len(facs)) if i not in (7, 8)]
    status, sols = st2.hypercharges(total, facs, w, 7, 8, kept, (0, 1), 20000,
                                    subspaces=True)
    assert status == 2 and all(det for _, det in sols)
    assert [2 * dot(y, y) for y, _ in sols] == [2, 2]
    scr = st2.n2_screen(tools["m"], p, facs, 7, 8, sols[0][0])
    assert scr["g3"] == {"colour": [35, 5], "weak": [3, 1], "same": False}


def test_unification_screen():
    """R248: the 58 distinct (pair, Y) of the 36 pairs, with the exact b' of both planes for
    (Y / sqrt(k_Y), SU(2), SU(3)). Three patterns, none passes:
    * colour in SU(6), weak in SU(2) (32): b'_3 = b'_2 in plane 3, and in plane 2 too or -32;
    * colour in SU(6), weak in SO(10) (24): plane 2 b'_3 - b'_2 = +8 (+4 once), the sign alpha_s
      needs, but plane 3 gives -6 and b'_2 - b'_Y < 0 in plane 2;
    * colour and weak in two SO(10) (2): plane 3 gives +6, but b'_2 - b'_Y < 0 in both planes.
    For no row is there X_2, X_3 >= 2.07 in the geometric analogue Delta = b'_2 X_2 + b'_3 X_3
    giving the needed (x, y) of its k_Y (gauge_running.ky_needed). k_Y >= 23/12 > 5/3: without
    thresholds sin^2 theta_W <= 0.1997 and alpha_s >= 0.37."""
    rows = json.loads((ROOT / "tests" / "data" / "astra_line14_screen.json").read_text())
    assert len(rows) == 58 and all(r["determined"] for r in rows)
    pat = Counter()
    for r in rows:
        d2 = round(r["bp2"][2] - r["bp2"][1], 6)
        d3 = round(r["bp3"][2] - r["bp3"][1], 6)
        pat[tuple(r["g3"][:2]), d2, d3] += 1
        fit = r["fit"]
        assert fit is None or fit[2] is None or min(fit[2], fit[3]) < 2.07
        if tuple(r["g3"][:2]) != (35, 3):
            assert r["bp2"][1] - r["bp2"][0] < 0
        if Fraction(r["ky"]) <= 2:
            assert r["no_thresholds"][0] < 0.2 and r["no_thresholds"][1] > 0.37
    assert pat == {((35, 3), 0.0, 0.0): 28, ((35, 3), -32.0, 0.0): 4,
                   ((35, 45), 8.0, -6.0): 23, ((35, 45), 4.0, -6.0): 1,
                   ((45, 45), 0.0, 6.0): 2}


def test_needed_thresholds_grow_with_ky():
    """R248: the string thresholds (alpha^-1 at M_string, unit-normalised Y) that MSSM running at
    one loop needs: (x, y) = (3.24, 1.73) at k_Y = 5/3 (R241), (6.18, 1.77) at 23/12, (7.00,
    1.79) at 2, (11.7, 1.88) at 8/3: x grows fast with k_Y, y stays near 1.7-2.3. And
    ky_prediction with thresholds reproduces R233 at k_Y = 5/3."""
    import strings4d.gauge_running as G
    import strings4d.string_thresholds as T
    want = {Fraction(5, 3): (3.24, 1.725), Fraction(23, 12): (6.182, 1.771),
            Fraction(2): (6.998, 1.785), Fraction(8, 3): (11.665, 1.879)}
    for k, (x, y) in want.items():
        gx, gy = G.ky_needed(float(k))
        assert abs(gx - x) < 2e-3 and abs(gy - y) < 2e-3
    d = T.dkl_delta([9.6, 0.0, 0.0], [15.0, 15.0, 15.0], 2.07, 2.07)
    r = G.ky_prediction(5 / 3, delta=tuple(d))
    assert abs(r["sin2"] - 0.2074) < 1e-3 and abs(r["alpha_s"] - 0.272) < 3e-3


def test_best_plane2_split(tools):
    """R248: at BEST the colour SU(3) of copy 2 sits in an SU(6) of <g^3> with b' = 16/3 and the
    weak SU(2) of copy 3 in an SO(10) with b' = -8/3 (the visible SO(10) also has -8/3 here: b'
    of a <g^3> factor depends on the hidden shifts). Plane 2 gives b'_3 - b'_2 = +8, the sign
    that alpha_s needs; plane 3 gives 15 - 15 = 0. At TRI the same colour with the copy-2 SU(2)
    gives 4 - 12 = -8, and with a visible SU(2) 4 - 0 = +4."""
    import strings4d.string_thresholds as T
    from strings4d.hidden_shift_scan import shift_coordinates
    from test_copy0_shift_scan import model
    _, facs, _ = tools["point"](BEST)
    a = shift_coordinates(model(), tools["total_shift"](*BEST))
    pc = T.plane_coefficients(T.sector_betas(tools["m"], a, facs, ZERO))
    bp2 = [round(float(x) * 3) for x in pc["plane2"][:-1]]
    bp3 = [round(float(x)) for x in pc["plane3"][:-1]]
    assert bp2 == [16, 16, 16, 16, -8, -8, -8, 16, 16, 16, -8, -8, -8]       # 3 b'
    assert bp3 == [-6, -6, -6, -6] + [15] * 9
    assert (bp2[7] - bp2[12]) / 3 == 8 and bp3[7] - bp3[12] == 0
