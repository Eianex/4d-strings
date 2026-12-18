"""Tests for notes/front-a-17.md (R1780-R1785). The fast ones take about three minutes with one
CPU (two exact-engine runs: N(D10E7^2)(a) and N(E8^3)(a)). STRINGS4D_SLOW=1 adds the exact
readings of E8^3(b) and D4^6, three more chiral lifts of D10E7^2, and the chirality of every
lift of the small lift group (about half an hour)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a12 as a12
from strings4d import front_a14 as h
from strings4d import front_a16 as F
from strings4d import front_a17 as G

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


# ---------------------------------------------------------------- R1780: the criterion


def _su3_weights(p, q):
    """Weights (in the orthonormal basis e1, e2, e3 mod (1,1,1)) of the SU(3) irrep
    Sym^p(3) x Sym^q(3bar), traceless part, as a Counter; enough for p + q <= 2."""
    e = np.eye(3)
    import itertools
    w = Counter()
    for a in itertools.combinations_with_replacement(range(3), p):
        for b in itertools.combinations_with_replacement(range(3), q):
            v = sum((e[i] for i in a), np.zeros(3)) - sum((e[j] for j in b), np.zeros(3))
            w[tuple(np.round(v - v.mean(), 6))] += 1
    if p and q:                                     # remove the trace: one copy of (p-1, q-1)
        for k, n in _su3_weights(p - 1, q - 1).items():
            w[k] -= n
    return +w


def _singlet_charges(w):
    """H = SU(2) on (e1, e2): H-singlet T-charges (T = diag(1, 1, -2)) as N_0(T) - N_2(T)."""
    n0, n2 = Counter(), Counter()
    for v, n in w.items():
        xb = round(v[0] - v[1])
        t = round(3 * (v[0] + v[1] - 2 * v[2]) / 3)
        if xb == 0:
            n0[t] += n
        elif xb == 2:
            n2[t] += n
    return +Counter({t: n0[t] - n2.get(t, 0) for t in n0})


def test_r1780_singlet_charges_of_small_irreps():
    # 3: one singlet with T < 0; 3bar: T > 0; 6 = Sym^2 3: T < 0 (like the 3, although its
    # triality is that of a 3bar); 8: one singlet with T = 0 (the adjoint vev)
    assert _singlet_charges(_su3_weights(1, 0)) == Counter({-2: 1})
    assert _singlet_charges(_su3_weights(0, 1)) == Counter({2: 1})
    assert _singlet_charges(_su3_weights(2, 0)) == Counter({-4: 1})
    assert _singlet_charges(_su3_weights(0, 2)) == Counter({4: 1})
    assert _singlet_charges(_su3_weights(1, 1)) == Counter({0: 1})


def test_r1780_moment_map_lemma():
    """mu(phi) of H-fixed vevs lies along T: sum q |v|^2. Same-sign charges => vevs vanish;
    a 3 + 3bar pair with equal moduli is D-flat and breaks SU(3) to SU(2) x U(1)."""
    rng = np.random.default_rng(1)
    gm = [np.zeros((3, 3), complex) for _ in range(8)]       # Gell-Mann / 2
    pairs = [(0, 1), (0, 2), (1, 2)]
    k = 0
    for i, j in pairs:
        gm[k][i, j] = gm[k][j, i] = 0.5
        gm[k + 1][i, j], gm[k + 1][j, i] = -0.5j, 0.5j
        k += 2
    gm[6] = np.diag([0.5, -0.5, 0])
    gm[7] = np.diag([1, 1, -2]) / (2 * np.sqrt(3))
    e3 = np.array([0, 0, 1.0])

    def d_terms(trip, anti):
        return np.array([sum(np.vdot(p, t @ p) for p in trip) - sum(np.vdot(q, t.T @ q)
                         for q in anti) for t in gm]).real
    v = rng.normal(size=4)
    d = d_terms([x * e3 for x in v], [])
    assert np.allclose(d[:7], 0) and d[7] < -1e-3          # only T survives, one sign
    d2 = d_terms([1.3 * e3], [1.3 * e3])
    assert np.allclose(d2, 0)                                # 3 + 3bar: D-flat
    assert F.su2_breaking_obstructed(Counter({"3": 4}))
    assert G.weak_breaking_allowed(Counter({"3": 1, "3b": 1}))
    assert G.weak_breaking_allowed(Counter({"8": 1}))
    assert not G.weak_breaking_allowed(Counter({"3": 7}))


# ---------------------------------------------------------------- R1781: the readings (shift frame)


@pytest.mark.parametrize("key,absq", [
    ("D4^6", {0}), ("D8^3", {0}), ("E8^3/b", {0, 6, 9}),
    ("D10E7^2/a", {0, 1, 2, 3, 4}), ("E8^3/a", {0, 3, 6})])
def test_r1781_quark_doublet_sweep(key, absq):
    e = G.make_engine(key)
    a = F.chiral_lifts(e, 1)[0]
    sw = G.quark_doublet_sweep(e, a)
    assert {abs(v) for v in sw.values()} == absq
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    # |net Q| = 3 only with colour and SU(2) in two A2 factors of the same 3A2 block
    for (ci, wi, _j), v in sw.items():
        if abs(v) == 3:
            assert grp.factors[wi][0] == "A2"
            if key == "D10E7^2/a":
                assert F.block_of(e, grp.factors[ci][1]) == F.block_of(e, grp.factors[wi][1]) == 1


# ---------------------------------------------------------------- R1782: D10E7^2 escapes


@pytest.fixture(scope="module")
def d10():
    e = G.make_engine("D10E7^2/a")
    a = F.chiral_lifts(e, 1)[0]
    return e, a, G.readings(e, a)


def test_r1782_d10_readings(d10):
    e, a, rs = d10
    assert len(rs) == 6
    for r in rs:
        assert r["blocks"] == (1, 1) and abs(r["netQ"]) == 3
        assert r["allowed"] and r["signs"] == {-1, 1}
        bs = r["by_sector"]
        assert sum(bs.values()) == 8
        # the opposite orientation is the 1/3 sector: one 3 + 3bar pair between theta^2 and
        # theta^4, six multiplets of the theta^5 class
        maj = next(rep for (k, rep) in bs if k == 5)
        mino = "3b" if maj == "3" else "3"
        assert bs == Counter({(5, maj): 6, (2, maj): 1, (4, mino): 1})
        assert r["families3"]
        assert min(x["kY"] for x in r["families3"]) == Fr(14, 3)


def test_r1782_d10_clean_dflat(d10):
    e, a, _ = d10
    for ci, wi in ((3, 4), (4, 5)):
        prof = G.clean_profile(e, a, ci, wi)
        assert all(p["y_perp_A"] for p in prof)
        ok = [p for p in prof if p["charge_ok"] and p["lp"] > 1e-9]
        assert ok and min(p["kY"] for p in ok) == Fr(17, 3)
        assert all(p["frac"] == 0 for p in ok)
        # every D-flat direction uses a 1/3-sector field
        for p in prof:
            if p["lp"] > 1e-9:
                assert {k for k, _t in p["sectors"]} & {2, 4}
        # charge-clean readings below 17/3 do not exist; 14/3 has fractional colourless states
        assert all(p["frac"] > 0 for p in prof if p["kY"] < Fr(17, 3))
        best = min(ok, key=lambda p: p["kY"])
        vl = G.vector_like_content(best["charges"])
        assert all(k[2] in (Fr(-1, 3), Fr(1, 3), Fr(1, 2), Fr(-1, 2), Fr(1), Fr(-1)) for k in vl)


# ---------------------------------------------------------------- R1783: the Z3 sector grading


def test_r1783_grading_d10(d10):
    e, a, _ = d10
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    m = F.exact_model(e, a)
    sf = F.chiral_superfields(m)
    for _t, sw, _p in (f for f in grp.factors if f[0] == "A2" and F.block_of(e, f[1]) == 1):
        tab = G.sector_trialities(sf, sw)
        g = G.grading_class(tab)
        assert g is not None
        assert {k for k, _ in tab} == {0, 2, 4, 5}
        assert tab[(2, (2 * g) % 3)] == tab[(4, (4 * g) % 3)] > 0


def test_r1783_grading_e8a():
    e = G.make_engine("E8^3/a")
    a = F.chiral_lifts(e, 1)[0]
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    m = F.exact_model(e, a)
    sf = F.chiral_superfields(m)
    for _t, sw, _p in (f for f in grp.factors if f[0] == "A2"):
        tab = G.sector_trialities(sf, sw)
        assert G.grading_class(tab) is not None
        assert not any(k in (2, 4) for k, _ in tab)            # the 1/3 sector is empty
        if F.block_of(e, sw) == 1:
            w = h.reality_witness(e, a, sw[0], sw[1])
            assert w is not None and G.grading_class(tab) == (-w["g"]) % 3
    assert G.isometry_class_in_sector(1, 2) == 2 and G.isometry_class_in_sector(2, 4) == 2


# ---------------------------------------------------------------- R1784: the k_Y wall


def test_r1784_ky_wall():
    w = G.ky_wall()
    assert w["SM + own VL"][1] < 1.4 and w["MSSM + own VL"][1] < 1.6
    assert w["SM + generic VL"][1] < 14 / 3 and 17 / 3 < w["MSSM + generic VL"][1]


# ---------------------------------------------------------------- slow


@SLOW
@pytest.mark.parametrize("key", ["E8^3/b", "D4^6"])
def test_r1781_exact_readings_no_three(key):
    e = G.make_engine(key)
    a = F.chiral_lifts(e, 1)[0]
    for r in G.readings(e, a):
        assert abs(r["netQ"]) != 3 and r["allowed"]


@SLOW
def test_r1782_more_d10_lifts():
    e = G.make_engine("D10E7^2/a")
    for a in F.chiral_lifts(e, 4, seed=11, pool=80)[1:]:
        for r in G.readings(e, a, hypercharges=False):
            assert abs(r["netQ"]) == 3 and r["allowed"]
            assert {k for k, _ in r["by_sector"]} == {2, 4, 5}


@SLOW
@pytest.mark.parametrize("key", ["D4^6", "D8^3", "E8^3/b", "D10E7^2/a", "E8^3/a"])
def test_r1781_small_lift_group_is_not_chiral(key):
    e = G.make_engine(key)
    groups = F.lift_groups(e)
    assert sorted(len(v) for v in groups.values()) == [1728, 13824]
    small = min(groups.values(), key=len)
    assert {a12.lift_profile(e, a)[0] for a in small} == {60}
