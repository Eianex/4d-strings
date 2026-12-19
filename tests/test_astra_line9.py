"""R118, R119 and R175-. Astra's line (#130), continued by opus-5.5-high (2026-12-15).

R118: the R116 counts (276 points with an exact SM hypercharge and every hidden group unbroken,
312 readings, 48 points with k_Y = 5/3, 12 of them with copy 0 unshifted) are pinned to the
stage-2 records in tests/data/r116_candidates.txt, and recomputed here with the stage-2 search of
scripts/hidden_neutral_stage2.py: a fast subset by default, every candidate with STRINGS4D_SLOW=1
(about 1 h on two shared CPUs).

Note: notes/astra-line9.md.
"""

import importlib.util
import os
from collections import Counter
from pathlib import Path

import pytest

from strings4d.hidden_neutral_scan import (
    UntwistedData,
    chiral_weights_fast,
    families_fast,
    net_spectrum_fast,
    vis_matrix,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates
from strings4d.niemeier_e6_shift import unbroken_factors
from strings4d.three_family_point import Factor
from test_copy0_shift_scan import total_shift
from test_hidden_neutral_scan import WHOLE_SCAN
from test_left_completion import PERM
from test_orbit_twist import G
from test_other_completions import ORDER_SIX, rows_for
from test_three_family_shift import model

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "r116_candidates.txt"


def _stage2():
    spec = importlib.util.spec_from_file_location(
        "hidden_neutral_stage2", ROOT / "scripts" / "hidden_neutral_stage2.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def records():
    """[(point, (s, t), {weak name: sorted k_Y strings})] from the data file."""
    out = []
    for line in DATA.read_text().splitlines():
        if line.startswith("#"):
            continue
        y0, y2, y3, s, t, *rest = line.split()
        pt = tuple(tuple(int(c) for c in x) for x in (y0, y2, y3))
        sols = {}
        for item in rest:
            name, ks = item.split("=")
            sols[name] = [] if ks == "-" else ks.split(",")
        out.append((pt, (int(s), int(t)), sols))
    return out


def summary(recs):
    hits = [r for r in recs if any(r[2].values())]
    readings = [ks for r in recs for ks in r[2].values() if ks]
    k53 = [r for r in hits if any("5/3" in ks for ks in r[2].values())]
    return {"candidates": len(recs), "points": len(hits), "readings": len(readings),
            "per_reading": Counter(len(ks) for ks in readings),
            "k_Y": Counter(tuple(ks) for ks in readings),
            "k53": len(k53), "k53_y0_zero": sum(1 for r in k53 if not any(r[0][0])),
            "by_st": Counter(r[1] for r in hits)}


R116 = {"candidates": 2436, "points": 276, "readings": 312,
        "per_reading": Counter({1: 264, 2: 48}),
        "k_Y": Counter({("35/3",): 144, ("2",): 72, ("3",): 48, ("17/3", "5/3"): 48}),
        "k53": 48, "k53_y0_zero": 12,
        "by_st": Counter({(-3, -3): 36, (-3, -1): 72, (-1, -3): 72, (-3, 0): 48, (0, -3): 48})}


def test_r116_counts_from_records():
    """R118: the stage-2 records give exactly R116's counts, and the candidate (s, t) values are
    exactly those of the whole-scan table with |s| = 3 or |t| = 3."""
    recs = records()
    assert summary(recs) == R116
    assert Counter(r[1] for r in recs) == Counter(
        {st: n for st, n in WHOLE_SCAN.items() if 3 in (abs(st[0]), abs(st[1]))})
    assert len({r[0] for r in recs}) == len(recs)


def stage2_record(pt):
    """Recompute one record with the stage-2 search of scripts/hidden_neutral_stage2.py."""
    st2 = _stage2()
    mo = model()
    m, b1, g1, _ = mo
    total = net_spectrum_fast(mo, shift_coordinates(mo, total_shift(*pt)), UntwistedData(mo))
    s, t = families_fast(total, vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX)))
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*pt) / 6)]
    vis = [i for i, f in enumerate(facs) if f.copy == 1]
    colour = next(i for i in vis if len(facs[i].pos) == 3)
    sw, tw = [i for i in vis if len(facs[i].pos) == 1]
    hidden = [i for i, f in enumerate(facs) if f.copy != 1]
    w = chiral_weights_fast(total, weight_matrix(g1, b1))
    sols = {}
    for name, weak, fam in (("s", sw, s), ("t", tw, t)):
        if abs(fam) != 3:
            continue
        n, _, info = st2.search(total, facs, w, colour, weak, tuple(hidden), 20000,
                                tw if weak == sw else sw)
        assert isinstance(n, int)
        assert not any(brk for _, brk, _ in info)
        sols[name] = sorted(k for k, _, _ in info)
    return (s, t), sols


FAST = [((0, 0, 0, 0), (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1)),     # P2: 5/3 and 17/3
        ((0, 0, 0, 0), (0, 0, 0, 1, 1, 1), (1, 1, 0, 0, 0, 1)),     # k_Y = 3
        ((0, 0, 0, 0), (0, 0, 0, 0, 1, 1), (1, 0, 1, 0, 1, 1))]     # (-3, -3), no hypercharge


@pytest.mark.parametrize("pt", FAST)
def test_r116_records_recomputed(pt):
    """R118: a fast subset of the stage-2 records, recomputed from scratch."""
    rec = {r[0]: r for r in records()}[pt]
    assert stage2_record(pt) == (rec[1], rec[2])


@pytest.mark.skipif(not SLOW, reason="all 2436 candidates, about 1 h on two shared CPUs")
def test_r116_counts_recomputed():
    """R118: every stage-2 record recomputed; the counts are R116's."""
    recs = records()
    new = []
    for pt, st, sols in recs:
        got = stage2_record(pt)
        assert got == (st, sols), pt
        new.append((pt, *got))
    assert summary(new) == R116


def test_k53_points_at_y0_zero():
    """The 12 k_Y = 5/3 points with copy 0 unshifted (P2 among them)."""
    recs = records()
    pts = sorted(r[0] for r in recs if not any(r[0][0])
                 and any("5/3" in ks for ks in r[2].values()))
    assert len(pts) == 12
    assert FAST[0] in pts


# ------------------------------------------------------------------ R119, R175-: exotics at P2

P2 = FAST[0]
VACUUM = ROOT / "tests" / "data" / "astra_line9_p2_vacuum.json"


def _script():
    spec = importlib.util.spec_from_file_location(
        "astra_line9_vacua", ROOT / "scripts" / "astra_line9_vacua.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_P2: dict = {}


def p2():
    """Spectrum, factors, k_Y = 5/3 hypercharge and the fields of the full group at P2."""
    if not _P2:
        import strings4d.exotic_masses as E
        v = _script()
        m, sec, facs, colour, weak, other, hidden, y, an = v.setup(P2, "s")
        _P2.update(v=v, m=m, sec=sec, facs=facs, colour=colour, weak=weak, other=other,
                   hidden=hidden, y=y, an=an, fa=E.fields_of(sec, m, facs, y))
    return _P2


def test_p2_index_obstruction():
    """R119: with every group kept, SM-charged states that no mass term can lift are 3 families
    plus states chiral under SU(2)_t, the hidden SU(2) and the two hidden SU(4)'s. The light
    content can be exactly 3 SM families only if all four are broken: the only minimal choice;
    the hidden SO(8) may stay. Same answer from the branching shortcut and from the spectrum
    decomposed under the subgroup directly."""
    import strings4d.exotic_masses as E
    d = p2()
    facs = d["facs"]
    assert [(f.copy, len(f.pos), f.rank) for f in facs] == [
        (0, 12, 4), (1, 1, 1), (1, 3, 2), (1, 1, 1), (2, 1, 1), (2, 6, 3), (3, 6, 3)]
    assert (d["colour"], d["weak"], d["other"]) == (2, 1, 3)
    idx = d["v"].index_test(d["fa"], facs, d["colour"], d["weak"], d["other"], d["hidden"])
    ok = sorted(b for b, x in idx.items() if x)
    assert ok == [(3, 0, 4, 5, 6), (3, 4, 5, 6)]
    kept = [0, 1, 2]
    kf = [facs[i] for i in kept]
    fs = E.fields_of(d["sec"], d["m"], kf, d["y"])
    assert E.excess_with_kept(d["fa"], facs, 2, 1, kept) == E.net_sm_excess(fs, kf, 2, 1)


def test_p2_families_and_cubic_yukawas():
    """R119/R177: with every group kept the three families are Q = 1 + 2 of SU(2)_t,
    u^c = 1 + 2 and e^c = 1 + 2 of the hidden SU(2) (copy 2); d^c and L mix both SU(2)'s with
    opposite-sign pieces. No cubic up-type Yukawa Q u^c H_u is allowed (not even by charge);
    the down-type one Q d^c H_d is (untwisted U1 U2 U3 and a T3 T3 U2 coupling)."""
    d = p2()
    v = d["v"]
    fc = v.family_content(d["fa"], d["facs"], d["colour"], d["weak"])
    single = "((0, 0, 0, 0), (0,), (0,), (0, 0, 0), (0, 0, 0))"
    t_dbl = "((0, 0, 0, 0), (1,), (0,), (0, 0, 0), (0, 0, 0))"
    h_dbl = "((0, 0, 0, 0), (0,), (1,), (0, 0, 0), (0, 0, 0))"
    rows = {(r[0], r[1], r[2], r[3]): r[4] for r in fc}
    assert rows[("(0, 1)", 2, "1/6", single)] == 1 and rows[("(0, 1)", 2, "1/6", t_dbl)] == 2
    assert rows[("(1, 0)", 1, "-2/3", single)] == 1 and rows[("(1, 0)", 1, "-2/3", h_dbl)] == 2
    assert rows[("(0, 0)", 1, "1", single)] == 1 and rows[("(0, 0)", 1, "1", h_dbl)] == 2
    assert rows[("(1, 0)", 1, "1/3", t_dbl)] == 4 and rows[("(1, 0)", 1, "1/3", h_dbl)] == -2
    assert rows[("(0, 0)", 2, "-1/2", h_dbl)] == 4 and rows[("(0, 0)", 2, "-1/2", t_dbl)] == -2
    yk = v.yukawas(d["fa"], d["facs"], d["colour"], d["weak"], [], 3)
    assert yk["up"] is None and yk["down"] == 3


def _vacuum():
    """(fields of SO(8) x SU(2)_s x SU(3), candidates, vev fields, stored record)."""
    import json

    import strings4d.exotic_masses as E
    d = p2()
    rec = json.loads(VACUUM.read_text())
    kept = [0, 1, 2]
    kf = [d["facs"][i] for i in kept]
    fs = E.fields_of(d["sec"], d["m"], kf, d["y"])
    cand = [f for f in fs if f.nonabelian_singlet() and f.y == 0]
    ids = [d["v"].field_id(f) for f in cand]
    S = [cand[ids.index(v)] for v in rec["vevs"]]
    return fs, kf, cand, S, rec


def test_p2_vacuum_flat():
    """R175: the stored P2 vacuum: SM singlets with Y = 0 that are also SO(8) singlets (so the
    SM and SO(8) stay unbroken), exactly D-flat for every U(1) and broken Cartan with the FI term
    of the anomalous U(1) cancelled (positive |vev|^2, checked exactly), no two vevs in one
    multiplet of a broken group, and no rule-passing F-term source up to degree 4."""
    import strings4d.exotic_masses as E
    d = p2()
    fs, kf, cand, S, rec = _vacuum()
    assert len(cand) == 123 and len(S) == len(rec["vevs"])
    w = rec["weights"]
    assert len(w) == len(S) + 1 and all(x > 0 for x in w)
    for j in range(24):
        assert sum(wi * f.u1[j] for wi, f in zip(w, S, strict=False)) + w[-1] * d["an"][j] == 0
    brk = [d["facs"][i] for i in (3, 4, 5, 6)]
    assert E.conflict_free(S, brk)
    assert E.f_sources(fs, S, rec["d0"]) == []


@pytest.mark.skipif(not SLOW, reason="mass matrices up to degree 8, a few minutes")
def test_p2_vacuum_masses():
    """R175: in that vacuum every fractionally charged exotic pairs up (full generic rank up to
    degree 8); what stays light besides the 3 families is recorded in the data file."""
    d = p2()
    fs, kf, cand, S, rec = _vacuum()
    mr = d["v"].mass_report(fs, kf, 2, 1, S, rec["dmass"])
    keys = ("class", "fractional", "n", "nbar", "rank", "full")
    # "degrees" lists only the edges the lazy matching evaluated: order dependent, not compared
    assert [{k: x[k] for k in keys} for x in mr] == [{k: x[k] for k in keys} for x in rec["mass"]]
    assert all(x["full"] for x in mr if x["fractional"])


def test_right_symmetry_scalars_on_this_lattice():
    """The H-momentum rules of exotic_masses.rules_ok: on the N(E6^4) shift model the Z3
    rotation of plane 2 (theta on A2) acts as a scalar on every twisted fibre (on the 6A models
    only on g^3), theta^2 on the D4 block on g and g^2, theta^3 on D4 on g and g^3."""
    import sympy as sp

    from strings4d.z6ii_flat import fibre_scalar
    m = model()[0]
    th = m.theta
    rho_b = sp.diag(th[:2, :2], sp.eye(4))
    rho_a2 = sp.diag(sp.eye(2), th[2:, 2:] ** 2)
    rho_a3 = sp.diag(sp.eye(2), th[2:, 2:] ** 3)
    assert [fibre_scalar(m, rho_b, k) for k in (1, 2, 3)] == [True, True, True]
    assert [fibre_scalar(m, rho_a2, k) for k in (1, 2, 3)] == [True, True, False]
    assert [fibre_scalar(m, rho_a3, k) for k in (1, 2, 3)] == [True, False, True]


def test_rules_calibration():
    """rules_ok on the standard couplings: U1 U2 U3, T1 T2 T3, T4 T1 T1 and T3 T3 U2 pass;
    T3 T3 U1 and U1 U1 U3 fail; twist sums must vanish mod 6."""
    from fractions import Fraction as Fr

    from strings4d.exotic_masses import rules_ok
    h, t, o, one = Fr(1, 2), Fr(1, 3), Fr(0), Fr(1)
    u1, u2, u3 = (0, (one, o, o)), (0, (o, one, o)), (0, (o, o, one))
    t1, t2 = (1, (t / 2, t, h)), (2, (t, 2 * t, o))
    t3, t4 = (3, (h, o, h)), (4, (2 * t, t, o))
    ok = lambda *fs: rules_ok([(1, a, r) for a, r in fs])  # noqa: E731
    assert ok(u1, u2, u3) == ok(t1, t2, t3) == ok(t4, t1, t1) == ok(t3, t3, u2) == "pass"
    assert ok(t3, t3, u1) == "H3" and ok(u1, u1, u3) == "H3"
    assert ok(t1, t1, u1) == "twist"


K53_Y0_ZERO = [("002001", "010011", "s"), ("002001", "111000", "t"), ("010011", "002001", "s"),
               ("010011", "100020", "t"), ("100020", "101011", "t"), ("100020", "111000", "s"),
               ("101011", "002001", "t"), ("101011", "120001", "s"), ("111000", "100020", "s"),
               ("111000", "120001", "t"), ("120001", "010011", "t"), ("120001", "101011", "s")]


@pytest.mark.skipif(not SLOW, reason="12 full spectra, about 20 min")
def test_k53_y0_zero_same_pattern():
    """R176: at the 12 k_Y = 5/3 points with copy 0 unshifted the only minimal breaking for
    exactly 3 light families is (other visible SU(2), hidden SU(2), both SU(4)), the families
    have P2's pattern, and there is no cubic up-type Yukawa (down and lepton cubic exist)."""
    import strings4d.exotic_masses as E
    v = _script()
    recs = {r[0]: r for r in records()}
    pattern = None
    for y2, y3, weak in K53_Y0_ZERO:
        pt = ((0, 0, 0, 0), tuple(int(c) for c in y2), tuple(int(c) for c in y3))
        assert "5/3" in recs[pt][2][weak]
        m, sec, facs, colour, wk, other, hidden, y, an = v.setup(pt, weak)
        assert sorted((f.copy, len(f.pos)) for i, f in enumerate(facs) if i in hidden) in (
            [(0, 12), (2, 1), (2, 6), (3, 6)], [(0, 12), (2, 6), (3, 1), (3, 6)])
        fa = E.fields_of(sec, m, facs, y)
        idx = v.index_test(fa, facs, colour, wk, other, hidden)
        sm_h = next(i for i in hidden if len(facs[i].pos) == 1)
        su4 = sorted(i for i in hidden if len(facs[i].pos) == 6)
        minimal = [b for b in idx if idx[b] and not any(idx[c] and set(c) < set(b) for c in idx)]
        assert [sorted(b) for b in minimal] == [sorted([other, sm_h] + su4)]
        allk = list(range(len(facs)))
        pr = E.sm_projection(E.excess_with_kept(fa, facs, colour, wk, allk), facs, colour, wk)
        rest = [i for i in allk if i not in (colour, wk)]
        name = {other: "2o", sm_h: "2h"}
        rows = sorted((k[0], k[1], str(k[2]),
                       "+".join(name.get(i, "x") for i, lab in zip(rest, k[3], strict=True)
                                if any(lab)) or "1", n)
                      for k, n in pr.items() if (k[0], k[1], k[2]) in E.SM_FAMILY)
        pattern = pattern or rows
        assert rows == pattern
        assert v.yukawas(fa, facs, colour, wk, [], 3) == {"up": None, "down": 3, "lepton": 3}


def test_p2_light_higgs_top_coupling():
    """R175/R177: in the stored vacuum exactly one H_u (a (1,2) at Y = 1/2, from the g^4
    sector) has no mass term with any (1,2) at -1/2 up to degree 8; its lowest top-type coupling
    Q u^c H_u prod phi^n has degree 4."""
    import strings4d.exotic_masses as E
    d = p2()
    v = d["v"]
    fs, kf, cand, S, rec = _vacuum()
    tab = E.VevTable(S, 6)
    hu, hd = v.of_kind(fs, kf, 2, 1, "Hu"), v.of_kind(fs, kf, 2, 1, "L")
    light = [h for h in hu
             if all(E.coupling_degree([x, h], kf, S, tab, 8, 2) is None for x in hd)]
    assert len(light) == 1 and light[0].t == 4
    q, u = v.of_kind(fs, kf, 2, 1, "Q"), v.of_kind(fs, kf, 2, 1, "u")
    degs = [E.coupling_degree([a, b, light[0]], kf, S, E.VevTable(S, 6), 9, 2)
            for a in q for b in u]
    assert min(x for x in degs if x is not None) == 4
    assert rec["yukawa_vacuum"] == {"up": 4, "down": 3, "lepton": 3}
