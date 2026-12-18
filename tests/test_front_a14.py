"""Tests for notes/front-a-14.md (R1530-R1536). The fast ones take a few minutes with one CPU.
The wider sample of lifts (STRINGS4D_SLOW=1) takes about half an hour."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a9 as f
from strings4d import front_a12 as g
from strings4d import front_a14 as h

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


def _chiral(e, n=1, seed=3, pool=40):
    lifts = g.sample(e, pool, seed=seed)
    out = [tuple(int(t) for t in a) for a in lifts if g.lift_profile(e, a) == (81, ())]
    assert len(out) >= n
    return out[:n]


def _block(e, simp) -> int:
    sup = np.nonzero(np.abs(simp).sum(axis=0) > 1e-9)[0]
    blk = {i for i, (lo, hi) in enumerate(e.blocks) if any(lo <= j < hi for j in sup)}
    assert len(blk) == 1
    return blk.pop()


def _a2_factors(s):
    return [simp for typ, simp in h.simple_factors(s.roots) if typ == "A2"]


@pytest.fixture(scope="module")
def e8b():
    return g.leech_recipe_engine("E8^3/b")


@pytest.fixture(scope="module")
def e8a():
    return g.leech_recipe_engine("E8^3/a")


@pytest.fixture(scope="module")
def d10():
    return g.leech_recipe_engine("D10E7^2/a")


def _orientation_rows(e, lifts, need_witness=False):
    """Counter over the A2 factors of the lifts of (coloured?, lowest perp class g, witness g or
    None, witness isometry ok, the two other classes isospectral up to |x_perp|^2 = 2)."""
    rows = Counter()
    for a in lifts:
        s = e.spectrum(a, sectors=((1, -1),))
        x = h.coset_vectors(e, a, 3.4)
        for simp in _a2_factors(s):
            a1, a2 = simp[0], simp[1]
            assert h.su3_is_glued(h.lattice_basis(e, 0), a1, a2)
            cl = h.triality_classes(x, a1, a2, 2.7)
            mins = h.class_minima(cl)
            low = [i for i, m in enumerate(mins) if m == min(mins)]
            assert len(low) == 1
            gg = low[0]
            series = h.class_series(cl, 2.0)
            same = series[(gg + 1) % 3] == series[(gg + 2) % 3]
            w = h.reality_witness(e, a, a1, a2)
            assert w is not None or not need_witness
            wg = None if w is None else w["g"]
            ok = None if w is None else h.check_isometry(w["u"], cl, w["c"], a1, a2)
            c = f.su3_content(s.net[1], a1, a2)
            col = bool(c.get("3") or c.get("3b"))
            if col:
                assert set(c) - {"1"} == {{1: "3", 2: "3b"}[gg]}   # colour on the side g
            rows[(col, gg, wg, ok, same)] += 1
    return rows


def _check_rows(rows):
    assert rows
    for (_col, gg, wg, ok, same), _ in rows.items():
        assert gg in (1, 2) and same
        assert wg is None or (wg == gg and ok)


def test_r1530_triality_classes_and_isospectral_pair(e8b):
    """The perp parts of the three triality classes: the two classes other than g have the same
    norm counts (here up to |x_perp|^2 = 2), g is the lowest and never 0."""
    rows = _orientation_rows(e8b, _chiral(e8b, 2), need_witness=True)
    _check_rows(rows)
    assert any(k[0] for k in rows)


def test_r1531_reality_witness_e8_3_a_and_d10e7_2(e8a, d10):
    """Same pairing in E8^3 (a) and D10E7^2; the product-form witness is found for part of the
    A2 factors only (the others would need an isometry that permutes components of M)."""
    found = Counter()
    for e in (e8a, d10):
        rows = _orientation_rows(e, _chiral(e, 1, seed=5))
        _check_rows(rows)
        found.update({k[2] is not None: v for k, v in rows.items()})
    assert found[True] > 0


def test_r1532_witness_d4_6_singlet_families():
    """N(D4^6): the A2 factors also carry a reality witness with g != 0; the chiral families are
    colour singlets (the lowest class g sits 1/3 below the singlet class, not 2/3)."""
    e = f.d46_engine()
    rows = _orientation_rows(e, _chiral(e, 1, seed=5), need_witness=True)
    _check_rows(rows)
    assert not any(k[0] for k in rows)


def _e8a_trinification(e8a, a):
    s = e8a.spectrum(a)
    blk0 = [simp for simp in _a2_factors(s) if _block(e8a, simp) == 0]
    assert len(blk0) == 3
    return s, blk0


def test_r1533_sector_split_e8_3_a(e8a):
    """Colour = one SU(3) of the 3A2 block, weak SU(2) inside another one: the quark doublets
    (3 of them) come from the untwisted sector, the 9 antitriplets from the 1/6 sector, and the
    1/3 sector has no net chiral state."""
    a = _chiral(e8a, 1)[0]
    s, blk0 = _e8a_trinification(e8a, a)
    assert sum(s.net[2].values()) == 0
    for i, c in enumerate(blk0):
        for j, w in enumerate(blk0):
            if i == j:
                continue
            per = {k: h.sm_table(n, (c[0], c[1]), w[0]) for k, n in s.net.items()}
            tot = h.sm_table(h.total_net(s), (c[0], c[1]), w[0])
            col = {k: v for k, v in tot.items() if k[0] != "1"}
            q = "3" if col.get(("3", "d")) else "3b"
            qb = "3b" if q == "3" else "3"
            assert col == {(q, "d"): 3, (q, "s"): 3, (qb, "s"): 9}
            assert tot[("1", "d")] == 9
            assert per[0][(q, "d")] == 3 and per[1][(qb, "s")] == 9
            assert not any(k[0] != "1" for k in per[2]) and not any(k[0] != "1" for k in per[3])


def test_r1534_hypercharge_three_families_e8_3_a(e8a):
    a = _chiral(e8a, 1)[0]
    s, blk0 = _e8a_trinification(e8a, a)
    c, w = blk0[0], blk0[1]
    r = h.hypercharge_search(e8a, s, (c[0], c[1]), w[0])
    assert r["counts"] == (3, 3, 9, 9)
    good = [x for x in r["solutions"] if not any(x["anom"])]
    assert len(r["solutions"]) == 15 and len(good) == 9
    assert Counter(x["kY"] for x in good) == Counter({Fr(11, 3): 3, Fr(17, 3): 3, Fr(35, 3): 3})
    for x in good:
        fam = h.sm_net_families(x["charges"])
        assert fam == {"Q": 3, "uc": 3, "dc": 3, "L": 3, "ec": 3}
        ys = {k[2] for k in x["charges"]}
        assert all((6 * y).denominator == 1 for y in ys)       # no fractional exotics
    best = min(good, key=lambda x: x["kY"])
    assert best["kY"] == Fr(11, 3)
    assert max(abs(k[2]) for k in best["charges"]) == 1


def test_r1534_the_27_triplet_su3_has_no_sm_reading(e8a):
    """With colour = the SU(3) that sees all 81 families as 27 triplets, no SU(2) inside the
    3A2 block gives a Standard-Model hypercharge."""
    a = _chiral(e8a, 1)[0]
    s, blk0 = _e8a_trinification(e8a, a)
    big = [simp for simp in _a2_factors(s) if _block(e8a, simp) == 1]
    assert len(big) == 1
    c = big[0]
    assert h.sm_table(s.net[1], (c[0], c[1]), blk0[0][0])
    for w in blk0:
        r = h.hypercharge_search(e8a, s, (c[0], c[1]), w[0])
        assert r["counts"][0] == 3 and r["solutions"] == []


def test_r1535_d10e7_2_genuine_su2(d10):
    """N(D10E7^2): with a genuine SU(2) factor the quark doublets do appear, but the net count
    under the A1 that sees the most of them is 4 (3 from the 1/6 sector, 1 from the 1/3 sector)."""
    a = _chiral(d10, 1)[0]
    s = d10.spectrum(a)
    fac = h.simple_factors(s.roots)
    net = h.total_net(s)
    best = Counter()
    for c in (simp for typ, simp in fac if typ == "A2"):
        for w in (simp for typ, simp in fac if typ == "A1"):
            tab = h.sm_table(net, (c[0], c[1]), w[0])
            nq = abs(tab.get(("3", "d"), 0) - tab.get(("3b", "d"), 0))
            best[nq] += 1
    assert max(best) == 4
    assert sum(s.net[2].values()) > 0
    kys = Counter()
    for c in (simp for typ, simp in fac if typ == "A2"):
        for typ, w in fac:
            if typ not in ("A1", "A2") or w is c:
                continue
            tab = h.sm_table(net, (c[0], c[1]), w[0])
            nq = abs(tab.get(("3", "d"), 0) - tab.get(("3b", "d"), 0))
            if nq not in (3, 4):
                continue
            r = h.hypercharge_search(d10, s, (c[0], c[1]), w[0], max_solutions=2000)
            for x in r["solutions"]:
                if any(x["anom"]):
                    continue
                fam = h.sm_net_families(x["charges"])
                assert fam["Q"] == fam["uc"] == fam["dc"] == fam["L"] == nq
                if fam["ec"] == nq:
                    kys[(typ, nq)] = min(kys.get((typ, nq), 99), x["kY"])
    assert kys == {("A1", 4): Fr(25, 3), ("A2", 3): Fr(14, 3)}


@SLOW
def test_r1532_orientation_sample_of_lifts(e8a, e8b, d10):
    for e in (e8a, e8b, d10):
        _check_rows(_orientation_rows(e, _chiral(e, 6, seed=11, pool=80)))


@SLOW
def test_r1534_three_families_on_more_lifts(e8a):
    for a in _chiral(e8a, 6, seed=11, pool=80):
        s, blk0 = _e8a_trinification(e8a, a)
        r = h.hypercharge_search(e8a, s, (blk0[0][0], blk0[0][1]), blk0[1][0])
        good = [x for x in r["solutions"] if not any(x["anom"])]
        assert good and min(x["kY"] for x in good) == Fr(11, 3)
        for x in good:
            assert h.sm_net_families(x["charges"]) == {"Q": 3, "uc": 3, "dc": 3, "L": 3,
                                                        "ec": 3}
