"""Tests for notes/front-a-15.md (R1540-R1546). The fast ones take a few minutes with one CPU.
The scans of every distinct unbroken root set of the two N(E8^3) elements need
STRINGS4D_SLOW=1 (about 20 min each)."""
import os
from collections import Counter

import numpy as np
import pytest

from strings4d import front_a7 as a7
from strings4d import front_a9 as f
from strings4d import front_a12 as g
from strings4d import front_a15 as h

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

CHIRAL = {"E8^3/a": (("A1", 3), ("A2", 4), ("A5", 1)), "E8^3/b": (("A2", 3), ("A5", 2))}
NONCHIRAL = {"E8^3/a": (("A2", 5), ("A6", 1)), "E8^3/b": (("A1", 3), ("A6", 2))}


@pytest.fixture(scope="module")
def e8():
    return {k: g.leech_recipe_engine(k) for k in CHIRAL}


def _lift(e, group):
    return tuple(int(x) for x in h.gauge_profile(e)[group][1])


def _flip(c: Counter) -> Counter:
    return Counter({(k if k == "20" else k[:-1] if k.endswith("b") else k + "b"): v
                    for k, v in c.items()})


def _canon(per: dict) -> dict:
    """The SU(6) content of every sector up to one overall conjugation of the factor (a
    relabelling), fixed by the untwisted sector: the orientation in which it has a '15'."""
    return per if "15" in per[0] else {k: _flip(v) for k, v in per.items()}


# ---------------------------------------------------------------- group theory (R1540)


def test_r1540_dynkin_order_and_minuscule_names():
    from strings4d.niemeier_completion import component_roots
    from strings4d.rigid_wilson_lines import cartan
    for kind, n in (("A", 5), ("D", 5), ("E", 6), ("E", 7)):
        rs = np.array(component_roots(kind, n), dtype=float)
        # in root coordinates the inner product is the Cartan matrix: use an orthonormal frame
        c = np.array(cartan(kind, n).tolist(), dtype=float)
        lo = np.linalg.cholesky(c)
        typ, simp = h.dynkin_simple_roots(rs @ lo)
        assert typ == f"{kind}{n}"
        cc = np.rint(simp @ simp.T).astype(int)
        assert (cc == np.array(cartan(kind, n).tolist())).all()
    assert h.irrep_name("A5", (0, 1, 0, 0, 0)) == "15"
    assert h.irrep_name("A5", (0, 0, 0, 0, 1)) == "6b"
    assert h.irrep_name("A5", (0, 0, 1, 0, 0)) == "20"
    assert h.irrep_name("D5", (0, 0, 0, 1, 0)) == "s"
    assert h.irrep_name("E6", (1, 0, 0, 0, 0, 0)) == "27"
    # an SU(6) family 15 + 6b + 6b is one SU(5) family 10 + 5b plus a vector-like 5 + 5b
    assert h.su5_families("A5", Counter({"15": 1, "6b": 2})) == (1, 1)
    assert h.su5_families("A4", Counter({"10": 3, "5b": 3})) == (3, 3)
    assert h.su5_families("A6", Counter({"21": 1, "7b": 3})) == (1, 1)
    assert h.so10_families("D5", Counter({"s": 3, "c": 1})) == 2
    assert h.so10_families("D6", Counter({"s": 3})) == 0


# ---------------------------------------------------------------- R1541: D_1 = 3, H1 elements


def test_r1541_ad_and_d10e7_leech_recipes_have_no_gut_factor_in_any_lift():
    engines = {"D4^6": f.d46_engine(), "D8^3": f.d83_engine(),
               "D10E7^2/a": g.leech_recipe_engine("D10E7^2/a")}
    prof = {k: {gr: n for gr, (n, _) in h.gauge_profile(e).items()} for k, e in engines.items()}
    assert prof == {
        "D4^6": {(("A1", 9),): 1728, (("A2", 3),): 13824},
        "D8^3": {(("A1", 3), ("A2", 2), ("A3", 2)): 1728, (("A1", 4), ("A2", 1), ("A3", 2)): 13824},
        "D10E7^2/a": {(("A1", 2), ("A2", 4), ("A3", 1)): 1728,
                      (("A1", 3), ("A2", 3), ("A3", 1)): 13824},
    }
    for p in prof.values():
        assert not any(h.gut_factors(gr) for gr in p)


def test_r1541_e8_3_leech_recipes_keep_su6_or_su7_in_every_lift(e8):
    for k, e in e8.items():
        p = {gr: n for gr, (n, _) in h.gauge_profile(e).items()}
        assert p == {CHIRAL[k]: 13824, NONCHIRAL[k]: 1728}


# ---------------------------------------------------------------- R1542: three SU(5) families


@pytest.mark.parametrize("key", sorted(CHIRAL))
def test_r1542_e8_3_chiral_lift_three_su5_families_outside_the_sixth_sector(e8, key):
    e = e8[key]
    a = _lift(e, CHIRAL[key])
    c = h.sector_content(e, a)
    assert c["group"] == CHIRAL[key]
    assert c["states"][1] == 81 and c["states"][2] == 0
    su6 = [(t, per) for t, per in c["factors"] if t == "A5"]
    assert len(su6) == (2 if key == "E8^3/b" else 1)
    for _, per in su6:
        assert per[1] == Counter() and per[2] == Counter()         # 1/6 and 1/3: SU(6) singlets
        cp = _canon(per)
        assert cp[0] == Counter({"15": 3, "6b": 3, "20": 1})
        assert cp[3] == Counter({"6b": 3, "20": 1})
        tot = [h.su5_families("A5", per[k]) for k in (0, 3)]
        ten, fb = tot[0][0] + tot[1][0], tot[0][1] + tot[1][1]
        assert abs(ten) == abs(fb) == 3 and ten == fb               # 3 x (10 + 5b), one sign
        assert tot[0][1] == 0 and tot[1][0] == 0                    # 10s untwisted, 5b from theta^3


@pytest.mark.parametrize("key", sorted(NONCHIRAL))
def test_r1542_e8_3_nonchiral_lift_su7_also_three_su5_families(e8, key):
    e = e8[key]
    c = h.sector_content(e, _lift(e, NONCHIRAL[key]))
    assert c["states"][1] == 60
    for t, per in c["factors"]:
        if t != "A6":
            continue
        ten = sum(h.su5_families("A6", per[k])[0] for k in per)
        fb = sum(h.su5_families("A6", per[k])[1] for k in per)
        assert abs(ten) == abs(fb) == 3 and ten == fb


# ---------------------------------------------------------------- R1543: the 3 is a flavour triplet


@pytest.mark.parametrize("key", sorted(CHIRAL))
def test_r1543_families_are_a_triplet_of_a_gauge_su3_cancelled_by_the_sixth_sector(e8, key):
    e = e8[key]
    s = e.spectrum(_lift(e, CHIRAL[key]))
    comps = f.components(s.roots)
    types = [f.component_type(c) for c in comps]
    tot: Counter = Counter()
    for k in (0, 3):
        tot.update(h.joint_counts(s.net[k], comps))
    for i in [j for j, t in enumerate(types) if t == "A5"]:
        fam = Counter()
        for key, n in tot.items():
            if key[i] in ("15", "15b", "6", "6b"):
                others = [(j, x) for j, x in enumerate(key) if j != i and x != "1"]
                assert len(others) == 1 and types[others[0][0]] == "A2"
                fam[(key[i], others[0])] += n
        # one SU(3) carries every family multiplet, always as the same one of 3 / 3b
        partners = {p for _, p in fam}
        assert len({j for j, _ in partners}) == 1 and len(partners) == 1
        j = next(iter(partners))[0]
        assert sorted(fam.values()) == [1, 2]                       # (15b, 3b) + 2 (6, 3b)
        # SU(3)_F anomaly: families give -27 (or +27), the 1/6 sector cancels it
        anom = Counter()
        for k in s.net:
            _, cnt, _ = h.irrep_counts(s.net[k], comps[j])
            anom[k] = cnt.get("3", 0) - cnt.get("3b", 0)
        sixth = h.joint_counts(s.net[1], comps)
        assert all(types[m] in ("A1", "A2") for k in sixth for m, x in enumerate(k) if x != "1")
        assert abs(anom[1]) == 27 and sum(anom.values()) == 0
        # SU(6) and SU(3)_F live in the same E8 block (E8 > SU(3) x SU(6) x SU(2))
        blk = [{b for b, (lo, hi) in enumerate(e.blocks) if np.abs(comps[m][:, lo:hi]).max() > 0}
               for m in (i, j)]
        assert blk[0] == blk[1] and len(blk[0]) == 1


def test_r1543_fixed_point_copies_are_not_the_flavour_triplet(e8):
    e = e8["E8^3/b"]
    s = e.spectrum(_lift(e, CHIRAL["E8^3/b"]))
    fx, _ = a7.fixed_sublattice(e.name, e.w)
    fo = f._f(fx) @ f._f(g.r2o_matrix(e.name))
    q, _ = np.linalg.qr(fo.T)
    x = np.array([np.array(lab, dtype=float) / h.SCALE for lab in s.net[1]])
    inv = np.rint(x @ q @ q.T * 720).astype(int)
    fib: dict = {}
    for i, k in enumerate(map(tuple, inv)):
        fib.setdefault(k, []).append(i)
    assert len(x) == 81 and sorted(Counter(len(v) for v in fib.values()).items()) == [(3, 27)]
    for c in f.components(s.roots):
        _, simp = h.dynkin_simple_roots(c)
        for idx in fib.values():
            w = {tuple(np.rint(x[i] @ simp.T).astype(int)) for i in idx}
            assert len(w) == 1                                       # same weight on every copy


# ---------------------------------------------------------------- R1544: no Pati-Salam families


def test_r1544_no_pati_salam_family_in_d8_3_and_d10e7_2():
    for e in (f.d83_engine(), g.leech_recipe_engine("D10E7^2/a")):
        for _gr, (_, a) in h.gauge_profile(e).items():
            s = e.spectrum(tuple(int(x) for x in a))
            idx = h.ps_families(s.net, s.roots)
            assert all(x * y == 0 for x, y in idx.values())


# ---------------------------------------------------------------- slow: every root set


@SLOW
@pytest.mark.parametrize("key", sorted(CHIRAL))
def test_r1542_every_root_set_of_the_e8_3_elements(e8, key):
    e = e8[key]
    seen = Counter()
    for a, n in h.distinct_root_sets(e):
        c = h.sector_content(e, a)
        fam = []
        for row in h.gut_families(c):
            ten = sum(v[0] for k, v in row.items() if k != "type")
            fb = sum(v[1] for k, v in row.items() if k != "type")
            fam.append((row["type"], abs(ten), ten == fb))
        seen[(c["group"], c["states"][1], tuple(sorted(fam)))] += n
    gut = {CHIRAL[key]: 81, NONCHIRAL[key]: 60}
    for (gr, st, fam), _ in seen.items():
        assert st == gut[gr]
        assert fam and all(x[1] == 3 and x[2] for x in fam)
    assert sum(seen.values()) == 15552


# ---------------------------------------------------------------- R1545: SO(10) and SU(9), D_1 = 36


def test_r1545_so10_three_sixteens_and_su9_84_plus_nine_9bar():
    e, ge = h.so10_engine()
    assert int(abs(ge.gk.det())) == 12                               # D_1 = sqrt(15552/12) = 36
    prof = h.gauge_profile(ge)
    gr = (("A1", 1), ("A8", 1), ("D5", 1))
    c = h.sector_content(e, prof[gr][1])
    assert c["group"] == gr and c["states"][1] == 108
    fac = dict(c["factors"])
    d5, a8 = fac["D5"], fac["A8"]
    # SO(10): 16s from the 1/2 sector (4) and the untwisted sector (16 + 2 x 16b); 1/6 singlet
    n16 = {k: h.so10_families("D5", v) for k, v in d5.items()}
    assert sorted(abs(x) for x in n16.values()) == [0, 0, 1, 4] and abs(sum(n16.values())) == 3
    assert n16[1] == n16[2] == 0 and n16[3] * sum(n16.values()) > 0
    # SU(9): 84 untwisted, 9bars from the 1/6 sector (12) and the 1/3 sector: 84 + 9 x 9bar
    assert {k: dict(v) for k, v in a8.items() if v} in (
        {0: {"84": 1}, 1: {"9b": 12}, 2: {"9": 6, "9b": 3}},
        {0: {"84b": 1}, 1: {"9": 12}, 2: {"9b": 6, "9": 3}})
    ten, fb = (sum(h.su5_families("A8", v)[i] for v in a8.values()) for i in (0, 1))
    assert abs(ten) == abs(fb) == 3 and ten == fb


def test_r1545_e6_three_27s_all_untwisted_at_d1_twelve():
    e, ge, a = h.gut_engine(h.E6_ELEMENT, 108, ("E6", 1))           # D_1 = sqrt(15552/108) = 12
    c = h.sector_content(e, a)
    assert ("E6", 1) in c["group"]
    e6 = dict(c["factors"])["E6"]
    n27 = {k: v.get("27", 0) - v.get("27b", 0) for k, v in e6.items()}
    assert abs(n27[0]) == 3 and n27[1] == n27[2] == n27[3] == 0
