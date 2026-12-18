"""Tests for notes/front-a-16.md (R1550-R1557). The fast ones take about two minutes with one CPU
(one exact-engine run of N(E8^3)(a), about 25 s). STRINGS4D_SLOW=1 repeats the exact checks on
six more chiral lifts and scans the genuine SU(2) factors of every lift (about an hour)."""
import itertools
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a14 as h
from strings4d import front_a16 as F

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

# net chiral content under SU(3)_C x SU(3)_L x SU(3)_F (block 0) x SU(6) x SU(3)' (block 1) x
# SU(2)^3 (block 2), multiplets summed over U(1) charges (R1550)
NET_E8A = Counter({
    ("3", "3b", "3", "1", "1", "1", "1", "1"): 1,
    ("3b", "1", "1", "1", "3", "1", "1", "1"): 3,
    ("1", "3", "1", "1", "3", "1", "1", "1"): 3,
    ("1", "1", "3b", "1", "3", "1", "1", "1"): 3,
    ("1", "1", "1", "15", "3b", "1", "1", "1"): 1,
    ("1", "1", "1", "20", "1", "1", "1", "1"): 2,
    ("1", "1", "1", "6b", "3b", "1", "1", "1"): 2,
    ("1", "1", "1", "1", "1", "1", "1", "1"): 11,
    ("1", "1", "1", "1", "1", "1", "1", "2"): 2,
    ("1", "1", "1", "1", "1", "1", "2", "1"): 2,
    ("1", "1", "1", "1", "1", "1", "2", "2"): 1,
    ("1", "1", "1", "1", "1", "2", "1", "1"): 2,
    ("1", "1", "1", "1", "1", "2", "1", "2"): 1,
    ("1", "1", "1", "1", "1", "2", "2", "1"): 1,
    ("1", "1", "1", "1", "1", "2", "2", "2"): 2,
})
SIXTH = {("3b", "1", "1", "1", "3", "1", "1", "1"), ("1", "3", "1", "1", "3", "1", "1", "1"),
         ("1", "1", "3b", "1", "3", "1", "1", "1")}


def _names(dec):
    out = Counter()
    for (names, _q), n in dec.items():
        out[names] += n
    return out


def _bar(x):
    return x[:-1] if x.endswith("b") else (x if x in ("1", "20") else x + "b")


def _canon(c):
    """The content up to conjugating any factor (3 <-> 3b is a convention of the root order)."""
    best = None
    for flips in itertools.product((0, 1), repeat=8):
        cc = sorted((tuple(_bar(x) if f else x for x, f in zip(k, flips, strict=True)), v)
                    for k, v in c.items())
        best = cc if best is None or cc < best else best
    return best


def _setup(e, a):
    m = F.exact_model(e, a)
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    # canonical factor order: by block, larger rank first (stable within a block)
    grp = F.Group(sorted(grp.factors, key=lambda f: (F.block_of(e, f[1]), -len(f[1]))), grp.u1)
    assert [t for t, _s, _p in grp.factors] == ["A2", "A2", "A2", "A5", "A2", "A1", "A1", "A1"]
    assert [F.block_of(e, simp) for _t, simp, _p in grp.factors] == [0, 0, 0, 1, 1, 2, 2, 2]
    return m, s, grp


@pytest.fixture(scope="module")
def e8a():
    return F.engine("E8^3/a")


@pytest.fixture(scope="module")
def model(e8a):
    a = F.chiral_lifts(e8a, 1)[0]
    return (e8a, a, *_setup(e8a, a))


def _exact_checks(e, a, m, s, grp):
    assert m.orb.closure_defect() < 1e-6
    from strings4d import front_a3 as fa
    assert fa.supersymmetries(m.orb, m.spec) == 1
    assert not m.spec[2] and not m.spec[4]                   # the 1/3 sectors are empty
    en = F.exact_net(m)
    for k in range(4):
        assert en[k] == s.net[k]
    tot = F.exact_total_net(m)
    assert tot == h.total_net(s)
    vec = F.exact_vectors(m)
    assert sum(vec.values()) == len(s.roots) + 22
    assert _canon(_names(F.decompose(tot, grp, s.roots))) == _canon(NET_E8A)
    per = {k: _names(F.decompose(n, grp, s.roots)) for k, n in en.items()}
    assert _canon(per[1]) == _canon(Counter({k: 3 for k in SIXTH}))
    assert sum(v for k, v in per[0].items() if k[0] != "1") == 1
    return tot


def test_r1550_exact_engine_sector_by_sector(model):
    e, a, m, s, grp = model
    from strings4d import front_a3 as fa
    assert fa.tachyons(m.orb) == 0
    _exact_checks(e, a, m, s, grp)


def test_r1551_anomalies_and_green_schwarz(model):
    e, a, m, s, grp = model
    tot = F.exact_total_net(m)
    an = F.anomalies(tot, grp, s.roots)
    assert np.allclose(an["cubic"], 0, atol=1e-6)
    gs = an["gs"]
    assert gs is not None
    ref = gs["trQ/24"]
    assert abs(ref - 1.5) < 1e-6 and abs(gs["trQ3/3k"] - ref) < 1e-6
    assert np.allclose(gs["mixed"], ref, atol=1e-6) and np.allclose(gs["mixed_u1"], ref, atol=1e-6)
    assert gs["off"] < 1e-6
    # u_A has no component along any non-abelian factor
    assert all(np.linalg.norm(pr @ gs["u_A"]) < 1e-9 for _t, _s, pr in grp.factors)


def test_r1552_hypercharges_family_groups_and_charges(model):
    e, a, m, s, grp = model
    fac = grp.factors
    colour = (fac[0][1][0], fac[0][1][1])
    b = fac[1][1][0]
    good = F.good_hypercharges(e, s, colour, b)
    assert Counter(x["kY"] for x in good) == Counter({Fr(11, 3): 3, Fr(17, 3): 3, Fr(35, 3): 3})
    tot = F.exact_total_net(m)
    sf = F.chiral_superfields(m)
    allst = Counter()
    for (_k, lab), n in sf.items():
        allst[lab] += n
    u_a = F.anomalies(tot, grp, s.roots)["gs"]["u_A"]
    hidden = [p for _t, _s, p in fac[2:]]
    frac = Counter()
    for x in good:
        y = x["y"]
        comp = F.factor_components(y, grp)
        assert abs(comp[1] ** 2 - 1 / 6) < 1e-6 and all(c < 1e-9 for i, c in enumerate(comp)
                                                       if i != 1)
        assert abs(float(y @ u_a)) < 1e-9
        assert h.sm_net_families(x["charges"]) == {"Q": 3, "uc": 3, "dc": 3, "L": 3, "ec": 3}
        n_net, by = F.fractional_colourless(tot, y, fac[0][2], b, hidden)
        n_all, _ = F.fractional_colourless(allst, y, fac[0][2], b, hidden)
        # every fractionally charged colourless state is a doublet of a block-2 SU(2)
        assert all(set(k) & {3, 4, 5} for k in by)
        frac[(x["kY"], n_net, n_all, F.charge_quantisation_ok(allst, y, colour, b, 1))] += 1
    assert frac == Counter({(Fr(11, 3), 16, 32, False): 3, (Fr(17, 3), 0, 0, True): 3,
                            (Fr(35, 3), 16, 32, False): 3})
    # families: Q is a triplet of the unbroken SU(3)_F, u^c of SU(3)'
    best = good[0]
    roots2 = s.roots[np.abs(s.roots @ best["y"]) < 1e-9]
    g2 = F.Group.of(e, roots2)
    assert [t for t, _s, _p in g2.factors] == ["A2", "A1", "A2", "A5", "A2", "A1", "A1", "A1"]
    rows = Counter()
    yc = g2.u1 @ best["y"]
    for (names, q), n in F.decompose(tot, g2, roots2).items():
        rows[(names[:5], Fr(float(np.dot(q, yc))).limit_denominator(36))] += n
    assert rows[(("3", "2", "3", "1", "1"), Fr(1, 6))] == 1
    assert rows[(("3b", "1", "1", "1", "3"), Fr(-2, 3))] == 1
    assert rows[(("3b", "1", "1", "1", "3"), Fr(1, 3))] == 2


def test_r1553_no_dflat_su3l_breaking(model):
    e, a, m, s, grp = model
    fac = grp.factors
    sf = F.chiral_superfields(m)
    assert sum(sf.values()) == 382
    reps_l = F.colourless_reps(sf, grp, s.roots, 0, 1)
    reps_f = F.colourless_reps(sf, grp, s.roots, 0, 2)
    assert reps_l == Counter({"3": 3}) and reps_f == Counter({"3b": 3})
    assert F.su2_breaking_obstructed(reps_l) and F.su2_breaking_obstructed(reps_f)
    assert not F.su2_breaking_obstructed(Counter({"3": 1, "3b": 1}))
    tot = F.exact_total_net(m)
    u_a = F.anomalies(tot, grp, s.roots)["gs"]["u_A"]
    for x in F.good_hypercharges(e, s, (fac[0][1][0], fac[0][1][1]), fac[1][1][0]):
        r = F.dflat_su3_breaking_lp(sf, grp, fac[0][2], fac[1][1], x["y"], u_a)
        assert r["breaking"] == 6 and r["opt"] < 1e-9


def test_r1553_lemma_numerically():
    """The lemma: sum_i phi_i phi_i^dag = c 1 is impossible for nonzero triplets that are all
    along one direction e (a random check of the linear algebra)."""
    rng = np.random.default_rng(0)
    e3 = np.array([0, 0, 1.0])
    phis = [rng.normal() * e3 for _ in range(5)]
    m = sum(np.outer(p, p) for p in phis)
    assert np.linalg.matrix_rank(m) == 1
    assert np.linalg.norm(m - np.trace(m) / 3 * np.eye(3)) > 1e-3
    # three orthogonal triplets are D-flat but break the SU(3) completely
    m3 = sum(np.outer(v, v) for v in np.eye(3))
    assert np.allclose(m3 - np.eye(3), 0, atol=1e-12)


def test_r1554_lifts_give_two_groups_only(e8a):
    groups = F.lift_groups(e8a)
    assert {k: len(v) for k, v in groups.items()} == {
        (("A1", 3), ("A2", 4), ("A5", 1)): 13824, (("A2", 5), ("A6", 1)): 1728}
    for lifts in groups.values():
        for a in lifts[:3]:
            assert F.genuine_su2_quark_doublets(e8a, a) == 0


def test_r1555_running_windows():
    w = F.ky_windows()
    assert w["MSSM + own VL"][1] < 1.6 and w["SM + own VL"][1] < 1.4
    assert w["SM + generic VL"][1] < 11 / 3 and 17 / 3 < w["MSSM + generic VL"][1] < 35 / 3


def test_r1556_three_copies_not_a_translation(model):
    e, a, m, s, grp = model
    c = F.sixth_sector_copies(s, grp)
    assert c["groups"] == 9 and c["sizes"] == [(9, 9)] and c["copies"] == 3
    assert np.allclose(c["diff_norms"], [5 / 3] * 3, atol=1e-6)
    x0, x1, x2 = c["same"]
    lb = h.lattice_basis(e, 0)
    ls = h.lattice_basis(e, 1)
    assert not F.in_lattice(x1 - x0, lb) and F.in_lattice(x1 - x0, ls)
    assert not F.in_lattice(3 * (x1 - x0), lb)
    assert not any(F.in_lattice(p - 2 * q + r, lb) for p, q, r in
                   ((x0, x1, x2), (x1, x2, x0), (x2, x0, x1)))


@SLOW
def test_r1550_r1553_more_chiral_lifts(e8a):
    for a in F.chiral_lifts(e8a, 6, seed=11, pool=80):
        m, s, grp = _setup(e8a, a)
        _exact_checks(e8a, a, m, s, grp)
        sf = F.chiral_superfields(m)
        assert F.su2_breaking_obstructed(F.colourless_reps(sf, grp, s.roots, 0, 1))
        fac = grp.factors
        good = F.good_hypercharges(e8a, s, (fac[0][1][0], fac[0][1][1]), fac[1][1][0])
        assert Counter(x["kY"] for x in good) == Counter({Fr(11, 3): 3, Fr(17, 3): 3,
                                                          Fr(35, 3): 3})


@SLOW
def test_r1554_no_genuine_su2_quark_doublets_any_lift(e8a):
    for lifts in F.lift_groups(e8a).values():
        for a in lifts:
            assert F.genuine_su2_quark_doublets(e8a, a) == 0
