"""R350-R356: plane-3 universality of colour and weak at the SU(3)^3 copy-1 shifts, the rigid
plane-2 constant of the k_Y = 5/3 candidate and its running (astra's line, #130; opus-5.5-high,
2026-12-16). Note: notes/astra-line16.md. Scripts: scripts/astra_line16_plane3.py,
scripts/astra_line16_thresholds.py, scripts/astra_line16_nonuniversal.py. Module:
strings4d.plane_threshold. Data: tests/data/astra_line16.json. About 3-4 min.
"""

import importlib.util
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests" / "data" / "astra_line16.json").read_text())
SU3CUBED = [(0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 3), (3, 0, 0, 1, 0, 0)]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def _p16_modules():
    return _load("astra_line16_plane3"), _load("astra_line15_scan")


@pytest.fixture
def p16(_p16_modules, monkeypatch):
    # per test, not per module: under pytest-xdist's load distribution, tests of other modules
    # run between ours on the same worker and must see the default SCALE
    import strings4d.three_family_point as tfp
    monkeypatch.setattr(tfp, "SCALE", _p16_modules[1].FINE_SCALE)
    return _p16_modules


def test_phase_tables_and_links(p16):
    """R350: for the 139 Kac points, the character-preserving isometries of E6 move the glue
    class omega_1 + E6 by a phase in {0} or in Z3 (W part) and the -W part gives {}, {0},
    {1/3}, {2/3} or Z3; at the three SU(3)^3 shifts the elements taking the colour root to the
    weak root (the trinification Z3, up to Weyl(A2)^3) all carry glue phase +-1/3, never 0."""
    p, s15 = p16
    tabs = {s: p.phase_table(s) for s in s15.KAC}
    got = Counter((tuple(t["+"]), tuple(t["-"])) for t in tabs.values())
    assert got == {((0,), ()): 90, ((0, 3, 6), (0, 3, 6)): 19, ((0,), (0,)): 10,
                   ((0,), (6,)): 10, ((0,), (3,)): 10}
    for s1 in SU3CUBED:
        for su3 in (0, 1):
            lk = p.link_phases(s1, su3, 0)
            assert lk["+"] in ([3], [6])


def test_glue_structure(p16):
    """R350: Lambda = Gamma^{g^2} and its cosets do not depend on the shift: Lambda / M has 12
    cosets (Z2^2 on copy 0 and the plane, times a Z3 glue on copies 1, 2, 3 with classes
    -omega_1, -omega_1, +omega_1); copies 1-3 are full E6 lattices."""
    p, _ = p16
    import sympy as sp

    from strings4d.niemeier_e6 import E6_CARTAN
    mo, a, facs, _ = p.point_setup((0, 0, 0, 1, 0, 0), ((0, 0, 0, 0), (0, 0, 0, 0, 1, 1),
                                                          (1, 0, 0, 0, 1, 2)))
    lat, bds, cos = p.plane3_blocks(mo, a, facs, 3, 1)
    assert len(cos) == 12 and all(int(round(np.linalg.det(b["G"]))) == 3 for b in bds)
    om = E6_CARTAN.inv()[0, :]
    from fractions import Fraction as Fr
    third = Fr(1, 3)
    g = next(c for c in cos if tuple(c[1]) == (third, 0, 0, 0, 0, 0))
    for j, sign in zip((1, 2, 3), p.GLUE_SIGNS, strict=True):
        blk = list(range(6 * j, 6 * j + 6))
        k = sp.Matrix(np.rint(lat["comp"][j][:, blk]).astype(int).tolist())
        d = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in g[j]]]) * k
        assert all(x.q == 1 for x in d - sign * om)
    zs = [c for c in cos if not any(c[1])]
    assert len(zs) == 4 and all(not any(c[2]) and not any(c[3]) for c in zs)


def test_three_family_hits_are_universal(p16):
    """R350 (data + criterion recomputed): at all 300 three-family split pairs of the SU(3)^3
    shifts the trinification Z3 is completed by isometries of copies 2 and 3 with the opposite
    glue phase, so the plane-3 colour and weak thresholds are equal at every mass level; the
    criterion fails at 12 + 12 + 12 of the 362 y0 = 0 points of each shift (both copies 2 and
    3 with g^2 acting trivially), none of them a three-family pair."""
    p, s15 = p16
    tabs = {s: p.phase_table(s) for s in s15.KAC}
    n = 0
    for s1 in SU3CUBED:
        d = DATA["plane3"]["su3cubed"]["".join(map(str, s1))]
        links = [p.link_phases(s1, 0, 0), p.link_phases(s1, 1, 0)]
        assert len(d["hits"]) == 100
        for h in d["hits"]:
            assert all(p.criterion(lk, tabs[tuple(h["p"][1])], tabs[tuple(h["p"][2])])
                       for lk in links)
            n += 1
        assert d["scan_y0"] == {"[True, True]": 326, "[False, True]": 12,
                                "[True, False]": 12, "[False, False]": 12}
        assert len(d["fails_y0"]) == 36
        assert all(all(x % 3 == 0 for x in f["p"][1] + f["p"][2]) for f in d["fails_y0"])
        assert all(abs(x) != 3 for f in d["fails_y0"] for x in f["nets"])
    assert n == 300


def test_symmetry_found_and_failure_is_real(p16):
    """R350-R351: the vectorised global search finds an order-3 automorphism (the trinification
    Z3 on copy 1 with partners on copies 2, 3) at a three-family hit, and the float series
    confirm colour = weak there; at s2 = 030000, s3 = 0 (criterion fails, 12 families) the
    colour and weak plane-3 series differ (relative 0.5) and the exact plane-3 b' are
    weak 6, colours 33 and 33: the first non-universal plane-3 point, with b'_3 - b'_2 = +27."""
    from fractions import Fraction

    import strings4d.string_thresholds as T
    p, _ = p16
    mo, a, facs, _ = p.point_setup((0, 0, 0, 1, 0, 0), ((0, 0, 0, 0), (0, 0, 0, 0, 1, 1),
                                                          (1, 0, 0, 0, 1, 2)))
    lat, bds, cos = p.plane3_blocks(mo, a, facs, 3, 1)
    res = p.global_link(bds, cos)
    assert res["found"]
    s1 = res["s"][0]
    assert (np.linalg.matrix_power(s1, 3) == np.eye(6, dtype=np.int64)).all()
    n = p.numeric_check(lat, bds, 1.5)
    assert n["max_diff"] < 1e-9 * n["max_colour"]
    pt = ((0, 0, 0, 0), (0, 3, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0))
    mo, a, facs, _ = p.point_setup((0, 0, 0, 1, 0, 0), pt)
    lat, bds, cos = p.plane3_blocks(mo, a, facs, 3, 1)
    n = p.numeric_check(lat, bds, 1.5)
    assert n["max_diff"] > 0.3 * n["max_colour"]
    pb = T.plane_betas(mo[0], a, facs, [Fraction(0)] * 24)
    assert [round(float(pb["plane3"][i])) for i in (1, 2, 3)] == [6, 33, 33]


def test_class_table(p16):
    """R351: the 42 copy-1 (SU(3), SU(2)) pairs of the 139 Kac points: 18 share their <g^2>
    factor (universal by its Weyl group), 12 sit in two SU(3)'s of an SU(3)^3 (linked only by
    the trinification Z3 with a glue phase: point dependent), 12 have colour in an SU(5) and
    the SU(2) in the separate SU(2) of <g^2> (no lattice symmetry can link them)."""
    rows = DATA["plane3"]["classes"]
    assert len(rows) == 42
    got = Counter((r["same_g2"], r["linked_plus"], r["linked_with_minus"]) for r in rows)
    assert got == {(True, True, True): 18, (False, False, True): 12, (False, False, False): 12}


def test_candidate_rigid_thresholds():
    """R352-R353 (data, lmax = 3; the code is run at lmax = 2 in the slow test below): at the
    k_Y = 5/3 candidate the rigid plane-2 threshold of colour minus weak is
    (b'_3 - b'_2) X with X = 2.0670 = -log(|eta(rho)|^4 Im rho)^2, the value of a geometric torus
    at T = U = rho = e^{2 pi i/3}; Y and colour have the same plane-2 integrand; in plane 3
    colour = weak. Total y = (Delta_3 - Delta_2)/4 pi = -1.32 (needed +1.73), x = -0.06 (needed
    +3.24); two-loop MSSM running gives sin^2 = 0.217 and alpha_s = 0.37."""
    t = DATA["thresholds"]
    p2, p3 = t["plane2"], t["plane3"]
    assert p2["bprime"] == [4.0, 12.0, 4.0] and p3["bprime"] == [17.1, 9.0, 9.0]
    assert p2["delta_kap"][0] == p2["delta_kap"][2]
    x2 = (p2["delta_kap"][2] - p2["delta_kap"][1]) / (p2["bprime"][2] - p2["bprime"][1])
    from strings4d.string_thresholds import eta_x
    rho = complex(-0.5, 3 ** 0.5 / 2)
    assert abs(x2 - 2 * eta_x(rho)) < 2e-3
    assert p3["delta_kap"][1] == p3["delta_kap"][2]
    r = t["running"]
    assert r["y"] < 0 < r["needed_xy"][1]
    assert r["two_loop"]["alpha_s"] > 0.3 and r["two_loop"]["sin2"] < 0.22


def test_candidate_plane2_code(p16):
    """R352: strings4d.plane_threshold reproduces the stored plane-2 numbers at lmax = 2
    (kappa = 2 = |c_3| / sqrt(det 4), c_3 = -4; 9 and 36 cosets)."""
    import strings4d.plane_threshold as PT
    th = _load("astra_line16_thresholds")
    p, _ = p16
    mo, a, facs, _ = p.point_setup(*th.HIT5)
    y = th.candidate_y()
    forms = th.forms_of(facs, y, th.COLOUR, th.WEAK)
    r = PT.plane_threshold(mo[0], a, 3, forms, [5 / 3, 4.0, 4.0], [4.0, 12.0, 4.0], lmax=2.0)
    assert abs(r["kappa"] - 2) < 1e-9 and abs(r["c"] + 4) < 1e-9 and r["det"] == 4
    assert (r["n_untwisted"], r["n_twisted"]) == (9, 36)
    d = r["delta_kap"]
    assert abs(d[0] - d[2]) < 1e-9
    assert abs((d[2] - d[1]) / -8 - 2.0670) < 2e-3


def test_validation_data():
    """R350 (data, scripts/astra_line16_plane3.py global_link + numeric_check): at 12 pairs
    (2 shifts x 3 points x 2 pairs, y0 = 0 and s0 != 0) the root-coordinate criterion agrees
    with the direct search on the lattice; where it holds the float series of colour and weak
    agree to < 1e-14 (relative), where it fails they differ by more than 5 %."""
    v = DATA["plane3"] and DATA["validation"]
    assert len(v) == 12
    assert all(r["criterion"] == r["global"] for r in v)
    assert all(r["rel_diff"] < 1e-14 for r in v if r["criterion"])
    assert all(r["rel_diff"] > 0.05 for r in v if not r["criterion"])
    assert {r["criterion"] for r in v} == {True, False}


def test_mirror_class_wrong_sign():
    """R351 (data): the three-family pairs with colour in the <g^2> SU(5) and the other copy-1
    SU(2) (one sample per SU(5) x SU(2) shift): plane 2 universal, b' (4, 4); plane 3
    (weak, colour) = (18, 9): b'_3 - b'_2 = -9."""
    m = DATA["mirror"]
    assert len(m) == 6 and len({tuple(r["s1"]) for r in m}) == 6
    assert all(r["bp2"] == [4.0, 4.0] and r["bp3"] == [18.0, 9.0] for r in m)


def test_nonuniversal_sample():
    """R354 (data, bounded random run of scripts/astra_line16_nonuniversal.py): three-family
    pairs exist at SU(3)^3 points (s0 != 0) without the protecting symmetry; there the plane-3
    b'_3 - b'_2 takes the values -6, -3, -1, +1, +6, and plane 2 gives -32, -16, -8 or 0;
    plane 2 = 0 with plane 3 > 0 happens, with plane 3 = +6 only at 300100; 4100 / 101003 /
    010003."""
    nu = DATA["nonuniversal"]
    rows = nu["pairs"]
    assert rows and all(abs(r["net"]) == 3 for r in rows)
    d3 = {r["bp3"][1] - r["bp3"][0] for r in rows}
    d2 = {round(r["bp2"][1] - r["bp2"][0], 6) for r in rows}
    assert {6.0, -6.0, 1.0, -1.0} <= d3
    assert d2 <= {-32.0, -16.0, -8.0, 0.0}
    both = [r for r in rows if r["bp2"][1] >= r["bp2"][0] - 1e-9 and r["bp3"][1] > r["bp3"][0]]
    best = [r for r in both if r["bp3"][1] - r["bp3"][0] == 6]
    assert {(tuple(r["s1"]), tuple(map(tuple, r["p"]))) for r in best} == \
        {((3, 0, 0, 1, 0, 0), ((4, 1, 0, 0), (1, 0, 1, 0, 0, 3), (0, 1, 0, 0, 0, 3)))}


def test_r256_factor_two():
    """R355 (data, strings4d.plane_threshold on P2): the plane-3 constant of P2 in the DKL
    regularisation is -7.351 at truncation 3, twice the R256 value -3.676 (r235_constant
    omitted the g^4 sectors in the integral: its integrand tends to b'/2, not b'); plane 2 of
    P2 again follows b' X(rho, rho): Delta_2 - Delta_Y = -9.6 x 2.067."""
    c = DATA["p2_check"]
    assert abs(c["plane3_dkl"] - 2 * c["plane3_r256_lmax3"]) < 1e-3
    k = c["plane2_kap"]
    assert abs((k[1] - k[0]) / (0 - 9.6) - 2.0670) < 2e-3 and k[1] == k[2]


def test_positive_y_pair():
    """R356 (data; scripts/astra_line16_thresholds.py pair_thresholds, positive_y_point): at
    300100; 4100 / 101003 / 010003 (pairs (5, 3) and (4, 3), three families) the plane-2
    integrands of colour and weak coincide (b' 16/3) and plane 3 adds +6 x 2.53: y = +1.21, the
    first three-family pair with y > 0. Its only hypercharge (stage 2, a copy-3 factor broken)
    has k_Y = 17/3, which needs x = 19.0, y = 2.12; the rigid thresholds give x = 0.75: one-loop
    sin^2 = 0.11 and alpha_s with a Landau pole. At 000103; 2200 / 101000 / 001002, y = -0.11."""
    pt = {(tuple(r["s1"]), tuple(r["p"][0]), tuple(r["pair"])): r
          for r in DATA["pair_thresholds"]}
    r = pt[((3, 0, 0, 1, 0, 0), (4, 1, 0, 0), (5, 3))]
    assert r["plane2"]["delta_kap"][0] == r["plane2"]["delta_kap"][1]
    assert abs(r["y"] - 1.2078) < 1e-3
    assert abs(pt[((0, 0, 0, 1, 0, 3), (2, 2, 0, 0), (5, 4))]["y"] + 0.1077) < 1e-3
    py = DATA["positive_y"]
    assert py["ky"] == "17/3" and abs(py["y"] - 1.2078) < 1e-3
    assert py["x"] < 1 < 18 < py["needed_xy"][0]
    assert py["one_loop"]["sin2"] < 0.12 and py["one_loop"]["alpha_s"] != py["one_loop"]["alpha_s"]
    st = {tuple(r["pair"]): r for r in DATA["stage2_new"] if r["s1"] == [3, 0, 0, 1, 0, 0]}
    assert {s["ky"] for s in st[(5, 3)]["sols"]} == {"17/3"} and st[(4, 3)]["sols"] == []
