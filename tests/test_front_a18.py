"""Tests for notes/front-a-18.md (R1820-R1829): the SU(6) reading of N(E8^3)(a). The fast ones take
about two minutes with one CPU (one exact-engine run, about 35 s, and a few small MILPs).
STRINGS4D_SLOW=1 repeats the hypercharge scan on the finer grid (steps of 1/12 in [-2, 2]^3)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a14 as h
from strings4d import front_a16 as F
from strings4d import front_a18 as G

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")
P1, P2, P3 = (Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(1))
T3 = (Fr(1, 2), Fr(0), Fr(1, 2))
T5 = (Fr(1, 6), Fr(1, 3), Fr(1, 2))
GG, FLIP_A, FLIP_B = (0, 0, 0), (0.5, -0.5, 0.5), (0.5, 0.5, -0.5)


@pytest.fixture(scope="module")
def md():
    return G.model()


@pytest.fixture(scope="module")
def frame(md):
    fr = G.su6_frame(md.grp)
    q, p = G.u1_charges(md, fr)
    u_a = F.anomalies(h.total_net(md.s), md.grp, md.s.roots)["gs"]["u_A"]
    return fr, q, p, u_a


def _y(md, frame, t):
    fr, q, p, _ = frame
    return G.hypercharge(fr, md.grp, q, p, *t)


def test_r1820_same_model_two_embeddings(md, frame):
    fr = frame[0]
    # the engine of front_a15 (leech_recipe_engine("E8^3/a")) and its chiral gauge group
    assert md.e.name == F.engine("E8^3/a").name
    assert [t for t, _s, _p in md.grp.factors] == ["A2", "A2", "A2", "A5", "A2", "A1", "A1", "A1"]
    # SU(6) and SU(3)' sit in the A2 + D4 block (block 1), the 3A2 block is block 0
    assert [F.block_of(md.e, s) for _t, s, _p in md.grp.factors] == [0, 0, 0, 1, 1, 2, 2, 2]
    # front_a15 R1542: 3 x (15 + 6bar + 6bar) + 2 x 20, the 3 = the SU(3)' (front_a16 notation)
    net = Counter()
    for (names, _q), n in F.decompose(h.total_net(md.s), md.grp, md.s.roots).items():
        if names[3] != "1":
            net[(names[3], names[4])] += n
    assert net == Counter({("15", "3b"): 1, ("6b", "3b"): 2, ("20", "1"): 2})
    # the trinification hypercharges of front_a16 do not touch SU(6); the SU(6) ones touch only
    # SU(6) (and U(1)s): the two readings embed the Standard Model in different blocks
    fac = md.grp.factors
    for x in F.good_hypercharges(md.e, md.s, (fac[0][1][0], fac[0][1][1]), fac[1][1][0]):
        assert np.linalg.norm(fac[3][2] @ x["y"]) < 1e-9
    for t in (GG, FLIP_A, FLIP_B):
        comp = F.factor_components(_y(md, frame, t), md.grp)
        assert comp[3] > 0.1 and all(c < 1e-9 for i, c in enumerate(comp) if i != 3)
    assert np.allclose(fr.E @ fr.E.T, np.eye(6) - 1 / 6, atol=1e-9)


def test_r1821_full_su6_spectrum(md, frame):
    fr, q, p, _ = frame
    got = Counter()
    for (k, qb, names, _u), n in G.su6_content(md).items():
        if names[3] != "1":
            got[(k, qb, names[3], names[4])] += n
    assert got == Counter({(0, P1, "20", "1"): 1, (0, P1, "6b", "3b"): 1, (0, P2, "15", "3b"): 1,
                           (0, P3, "6", "3"): 1, (0, P3, "6b", "3b"): 1, (3, T3, "20", "1"): 1,
                           (3, T3, "6", "3"): 1, (3, T3, "6b", "3b"): 2})
    sixth = Counter(names for (k, _qb, names, _u), n in G.su6_content(md).items() if k == 5
                    for _ in range(n))
    assert all(nm[3] == "1" for nm in sixth) and sum(sixth.values()) == 9
    assert abs(q @ q - 0.5) < 1e-9 and abs(p @ p - 0.5) < 1e-9 and abs(q @ p) < 1e-9
    # the 15 carries no U(1) charge; every 6, 6bar, 20 carries +-q (untwisted) or +-p (theta^3)
    for (k, _qb, names, u), _n in G.su6_content(md).items():
        if names[3] == "15":
            assert np.allclose(u, 0, atol=1e-3)
        elif names[3] != "1":
            ref = q if k == 0 else p
            assert min(np.linalg.norm(np.array(u) - s * ref) for s in (1, -1)) < 1e-3


def test_r1822_hypercharges_su6_reading(md, frame):
    fr = frame[0]
    sols = G.scan_hypercharges(md, fr, [Fr(i, 6) for i in range(-6, 7)])
    assert sols == [(Fr(0), Fr(0), Fr(0), Fr(5, 3)), (Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(8, 3)),
                    (Fr(1, 2), Fr(1, 2), Fr(-1, 2), Fr(8, 3))]


@SLOW
def test_r1822_hypercharges_finer_grid(md, frame):
    sols = G.scan_hypercharges(md, frame[0], [Fr(i, 12) for i in range(-24, 25)])
    assert [s[:3] for s in sols] == [(0, 0, 0), (Fr(1, 2), Fr(-1, 2), Fr(1, 2)),
                                     (Fr(1, 2), Fr(1, 2), Fr(-1, 2))]


def test_r1823_georgi_glashow_reading_cannot_break_su5(md, frame):
    fr, _q, _p, u_a = frame
    y = _y(md, frame, GG)
    allst = Counter(tuple(np.rint(x * G.SCALE).astype(int)) for _k, _qb, x in md.fields)
    assert F.charge_quantisation_ok(allst, y, fr.colour, fr.b, 1)
    cand = G.singlet_candidates(md, fr, y)
    b5, _b6 = G.breaking_classes(md, fr, cand)
    assert len(cand) == 207 and not b5.any()
    for sign in (1, -1):
        assert G.breaking_milp(md, fr, y, u_a, sign, f_flat=False)[0].status == 2


def test_r1824_flipped_fractional_charges_are_hidden_doublets(md, frame):
    fr = frame[0]
    allst = Counter(tuple(np.rint(x * G.SCALE).astype(int)) for _k, _qb, x in md.fields)
    hidden = [pr for _t, _s, pr in md.grp.factors]
    pc = h._span_projector(np.array(fr.colour))
    for t in (FLIP_A, FLIP_B):
        y = _y(md, frame, t)
        assert not F.charge_quantisation_ok(allst, y, fr.colour, fr.b, 1)
        n, by = F.fractional_colourless(allst, y, pc, fr.b, hidden)
        assert n == 52 and all(set(k) <= {5, 6, 7} and k for k in by)
        assert G.sm_net(h.total_net(md.s), y, fr) == G.FAMILIES


def test_r1825_flipped_dflat_breaking_is_its_own_superpotential_term(md, frame):
    fr, _q, _p, u_a = frame
    for t, sec in ((FLIP_A, {(0, P2), (3, T3)}), (FLIP_B, {(0, P2), (0, P1), (0, P3)})):
        y = _y(md, frame, t)
        for sign in (1, -1):
            res, cand = G.breaking_milp(md, fr, y, u_a, sign, f_flat=False)
            assert res.status == 0
            sup = [cand[i] for i in range(len(cand)) if res.x[len(cand) + i] > 0.5]
            assert G.unbroken(md, fr, sup)[1] == 8          # SU(3) x SU(2) inside SU(6)
            if sign == 1:
                # the minimal direction: one weight each of 15, 20, 6 = the cubic term 15.20.6
                assert len(sup) == 3
                assert {G.su6_irrep(G.occupation(fr, md.fields[i][2])) for i in sup} == {
                    "15", "20", "6"}
                assert {(md.fields[i][0], md.fields[i][1]) for i in sup} <= sec
                f1, f2, f3 = (md.fields[i] for i in sup)
                assert G.cubic_allowed(f1, f2, f3)
            assert G.breaking_milp(md, fr, y, u_a, sign, f_flat=True)[0].status == 2


def test_r1826_cone_obstruction(md, frame):
    fr = frame[0]
    rows = G.cone_obstruction(md, fr, _y(md, frame, FLIP_A))
    # (sector, plane, Y5, X, in a cubic F-term pair): count of weights
    assert rows == {(0, P1, Fr(1), Fr(-3), False): 1, (0, P2, Fr(1), Fr(2), True): 3,
                    (0, P1, Fr(0), Fr(5), False): 3, (3, T3, Fr(0), Fr(-5), True): 3,
                    (3, T3, Fr(-1), Fr(3), True): 1, (3, T3, Fr(0), Fr(5), False): 3}
    free = np.array([(float(a), float(b)) for (_k, _q, a, b, bad) in rows if not bad])
    assert not G.cone_contains_zero(free)              # Y5 >= 0 and X > 0 where Y5 = 0
    assert G.cone_contains_zero(np.array([(1, -3), (-1, 3)]))
    # R1553 as an instance: SU(2)-singlet components of triplets only (T8 = -1/sqrt3 each)
    assert not G.cone_contains_zero(np.array([[-1.0], [-1.0], [-1.0]]))
    assert G.cone_contains_zero(np.array([[-1.0], [1.0]]))   # a triplet and an antitriplet


def test_r1827_cubic_superpotential_and_yukawas(md):
    terms = G.cubic_terms_su6(md)
    shapes = Counter(frozenset(Counter((k, qb, r) for k, qb, r, _u in t).items()) for t in terms)
    want = [((0, P1, "20"), (0, P2, "15"), (0, P3, "6")),
            ((0, P1, "6b"), (0, P2, "15"), (0, P3, "6b")),
            ((0, P2, "15"), (3, T3, "20"), (3, T3, "6")),
            ((0, P2, "15"), (3, T3, "6b"), (3, T3, "6b"))]
    assert shapes == Counter(frozenset(Counter(w).items()) for w in want)
    # no cubic term with two 15s (down-type Yukawa of the flipped reading, up-type of GG)
    assert not any(sum(r == "15" for _k, _q, r, _u in t) >= 2 for t in terms)
    # each term has U(1) charges adding to zero
    for t in terms:
        assert np.allclose(sum(np.array(u) for *_x, u in t), 0, atol=1e-2)
    rng = np.random.default_rng(0)
    for _ in range(5):
        hh = rng.normal(size=3)
        sv = G.epsilon_yukawa(hh)
        assert np.allclose(sv, [np.linalg.norm(hh)] * 2 + [0], atol=1e-12)


def test_r1828_running(md, frame):
    from strings4d import core_sixtyfour as c64
    fr = frame[0]
    vl = G.vector_like_sm(md, fr, _y(md, frame, FLIP_A))
    assert vl == Counter({("3", "2", Fr(1, 6)): 1, ("3", "1", Fr(2, 3)): 4,
                          ("3", "1", Fr(1, 3)): 7, ("1", "2", Fr(1, 2)): 9, ("1", "1", Fr(1)): 8,
                          ("3", "2", Fr(5, 6)): 1, ("1", "1", Fr(1, 2)): 26})
    menu = {"Q": (3, 2, Fr(1, 6)), "U": (3, 1, Fr(2, 3)), "D": (3, 1, Fr(1, 3)),
            "L": (1, 2, Fr(1, 2)), "E": (1, 1, Fr(1)), "X": (3, 2, Fr(5, 6))}
    cnt = {"Q": 1, "U": 4, "D": 7, "L": 9, "E": 8, "X": 1}
    sm = c64.ky_interval({k: (*v, "vl") for k, v in menu.items()}, cnt, susy=False)
    ss = c64.ky_interval({k: (*v, "chiral_pair") for k, v in menu.items()}, cnt, susy=True)
    assert sm[1] < 8 / 3 < ss[1]
    assert 1.5 < sm[1] < 1.6 and 5.5 < ss[1] < 5.6
