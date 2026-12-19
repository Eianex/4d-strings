"""Tests for R500- (notes/core-25.md): the su(4)_1 point of 6A x Z6-I -- light spectrum of the
R445 vacuum, the true SM index, a Pati-Salam-breaking D/F-flat vacuum, its light spectrum and
Yukawas, the running with k_Y = 11/3, and the su(7)_1 point.

Fast (about 2 min in total): everything on the frozen spectrum core_twentytwo_point_e7.json.
Slow (STRINGS4D_SLOW=1): the su(7)_1 point from scratch."""

import math
import os
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_twentyfive as m
from strings4d import core_twentytwo as c22

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


@pytest.fixture(scope="module")
def e7():
    m.load_e7()
    yield
    c22.use_point(None)


def test_r500_light_spectrum_r445(e7):
    """At the R445 vacuum (three g0-singlets), with the order-independent conjugation: 81 g0
    irreps, mass terms only of degree 3 and 4 up to the all-orders bound 11; 25 irreps become
    massive, all of them self-conjugate (none carries su(4) fundamentals): every 4 and 4bar of
    su(4) stays light. 56 light irreps, 252 light states."""
    types = [(f["type"], f["level"]) for f in m._facs()]
    assert types == [("sp(6)", 1), ("su(4)", 1), ("su(2)", 1), ("su(2)", 3), ("su(2)", 1),
                     ("su(2)", 3)]
    r = m.light_r445()
    assert r["n_irreps"] == 81
    assert set(r["edges"].values()) == {3, 4}
    assert r["massless_irreps"] == 56 and r["massless_states"] == 252
    assert all(kind == "self" for (_, kind) in r["massive"])
    four = sum(k for (d, _), k in r["light"].items() if d[1] == 4)
    assert four == 12  # every su(4) fundamental irrep of the spectrum


def test_r501_true_sm_index(e7):
    """Under su(3)_c x su(2)_L x u(1)_Y alone (Y = T3_R + (B - L)/2): n_Q, n_u, n_d, n_L, n_e =
    3, 1, 1, 3, 1 (one family), plus 4 (3bar, 1)_{-1/6} and 4 (1, 1)_{1/2}; SU(3)^3 cancels.
    core_twentytwo's 4, 1, 7, 10, 2 summed only positive classes (an upper bound); the signed
    count at its point-B example gives e = 1, not 2."""
    r = m.sm_index()
    assert r["counts"] == {"Q": 3, "u": 1, "d": 1, "L": 3, "e": 1} and r["families"] == 1
    assert r["other"] == {((0, 1), 1, F(-1, 6)): 4, ((0, 0), 1, F(1, 2)): 4}
    c = r["counts"]
    assert 2 * c["Q"] - c["u"] - c["d"] - r["other"][((0, 1), 1, F(-1, 6))] == 0


def test_r501_signed_counts_point_b():
    c22.use_point(None)
    s3 = c22.su3_embeddings()[0]
    s2 = c22.su2_embeddings(s3)[2]
    net = c22.sm_net(s3, s2)["net"]
    r = c22.max_families(net, depth=0)
    assert r["counts"] == {"Q": 2, "u": 2, "d": 2, "L": 2, "e": 2}
    assert m.signed_counts(net, c22._targets(r["flip"]), r["y"]) == {
        "Q": 2, "u": 2, "d": 2, "L": 2, "e": 1}
    m.load_e7()


def test_r502_pati_salam_breaking_vacuum(e7):
    """R445 singlets + a theta^3 state (B - L = +1, T3_R = -1/2) + a theta^2 state (B - L = -1,
    T3_R = +1/2), weights 50, 22, 47, 2, 2 (lambda = 2): exact D-flatness; no psi phi^n with
    n >= 2 is gauge invariant (pointed cone, LP bound), so F-flat to all orders; su(3)_c x
    su(2)_L x u(1)_Y unbroken with sp(6) + 2 su(2) + u(1)_X (dim 40), anomaly-free u(1)s."""
    c = m.ct()
    cl = c.classes()
    S = list(m.VACUUM_PS)
    assert c.exact_weights(S) == [50, 22, 47, 2, 2, 2]
    assert [m.sm_charges(cl[i][0][0])[3:] for i in (178, 243)] == [(F(-1), 1), (F(1), -1)]
    assert all(m.sm_charges(cl[i][0][0])[:3] == ((0, 0), 0, 0) for i in S)
    b = m.all_orders_lp(S)
    assert b["pointed"] and b["degree"] == 2
    assert not c.conflicts(S)
    ub = c.unbroken(S)
    assert ub["dim"] == 40 and ub["u1"] == 2
    assert sorted(ub["types"]) == ["sp(6)", "su(2)", "su(2)", "su(2)", "su(3)"]
    assert set(m.sm_root_set()) <= set(ub["roots"])
    an = c.u1_anomalies_after(S)
    assert an["trQ"] == [0, 0] and an["trQ3"] == [0, 0]
    assert m.all_orders_lp([34, 36, 161]) == {"pointed": True, "degree": 1}


def test_r503_light_sm_spectrum_and_yukawas(e7):
    """Weight-level mass matrix at that vacuum (all orders: n <= 5): 176 of 374 states
    massive, 198 light. Light SM content: 4 Q + 1 Qbar, 2 u^c + 1 ubar, 1 d^c, 7 (1,2)_{-1/2}
    + 4 (1,2)_{1/2}, 4 e^c + 3 ebar; the index 3, 1, 1, 3, 1 is unchanged. Exotics: 8 (1,2)_0,
    6 (3bar,1)_{-1/6} + 2 (3,1)_{1/6}, 14 (1,1)_{1/2} + 10 (1,1)_{-1/2}. Cubic Yukawas (no vev
    needed) of up, down and lepton type are allowed by the rules."""
    r = m.light_weights()
    assert r["nmax"] == 5 and r["rank"] == 176
    tot = Counter({w: k for w, k in r["light_by_sector"].items() if k})
    assert sum(tot.values()) == 198
    sm = m.sm_decompose(tot)
    assert sm[((1, 0), 2, F(1, 6))] == 4 and sm[((0, 1), 2, F(-1, 6))] == 1
    assert sm[((0, 1), 1, F(-2, 3))] == 2 and sm[((1, 0), 1, F(2, 3))] == 1
    assert sm[((0, 1), 1, F(1, 3))] == 1 and sm[((1, 0), 1, F(-1, 3))] == 0
    assert sm[((0, 0), 2, F(-1, 2))] == 7 and sm[((0, 0), 2, F(1, 2))] == 4
    assert sm[((0, 0), 1, F(1))] == 4 and sm[((0, 0), 1, F(-1))] == 3
    assert sm[((0, 0), 2, F(0))] == 8
    assert m.sm_index(tot)["counts"] == {"Q": 3, "u": 1, "d": 1, "L": 3, "e": 1}
    y = m.yukawas(nmax=2)
    assert {k: v["degree"] for k, v in y.items()} == {"up": 3, "down": 3, "lepton": 3}


def test_r504_running(e7):
    """k_Y = 11/3 with su(2)_L and su(3) at level 1: R402 gives sin^2 = 0.137 (MSSM, one loop)
    and alpha_s non-perturbative. With a Pati-Salam stage (su(2)_R at level 3, R445 light
    spectrum above M_PS, MSSM below) sin^2 reaches 0.23 only for M_PS ~ 10^12 GeV, and alpha_3
    is non-perturbative before M_Z in every case."""
    from strings4d import ky_running as k

    r = k.prediction(11 / 3, 1.0e3, two_loop=False)
    assert abs(r["sin2"] - 0.13663) < 1e-4 and math.isnan(r["alpha_s"])
    bp = m.ps_betas(m.light_r445()["light"], True)
    assert bp == {"4": 1, "L": 11, "R": 18}
    seg = [(1e3, m.MSSM_B), (91.1876, m.SM_B)]
    for mp in (3.9e16, 1e14, 1e12):
        rr = m.run_ps(bp, seg, mp)
        assert rr["a3_inv"] < 0
    assert abs(m.run_ps(bp, seg, 1e12)["sin2"] - 0.2409) < 1e-3


def test_r505_su7_point():
    """su(7)_1 point (frozen, frame (0, 0)): 410 chirals (136 + 32 + 122 + 120), t_A central with
    |t_A|^2 = 5152; net 35 + 21 + 7 of su(7); the 3 g0-singlets all have Q_A > 0 (FI forces
    su(7) breaking); a 4-vev D-flat vacuum leaves su(5)_1 + su(2)_3 + sp(4)_3 + u(1), F-flat to
    all orders (LP bound 1), and the spectrum is vector-like under it (no SU(5) family)."""
    m.load_point(m.SU7_DATA)
    try:
        c = m.ct()
        st = c.point_b()["states"]
        assert len(st) == 410
        assert Counter(t for _, t, _ in st) == Counter({0: 136, 1: 32, 2: 122, 3: 120})
        a = c.anomalous()
        assert a["central"] and a["norm"] == 5152
        assert [(f["type"], f["level"]) for f in m._facs()] == [("su(7)", 1), ("su(2)", 3),
                                                                 ("sp(4)", 3)]
        net = m.net_unbroken([])["net"]
        assert sorted(d[0] for d, _, _ in net) == [7, 21, 35] and set(net.values()) == {1}
        nf = len(c.point_b()["factors"])
        sing = [i for i in range(len(c.classes())) if c.singlet_of(i, tuple(range(nf)))]
        assert len(sing) == 3 and all(c.q_anomalous(c.classes()[i][0][0]) > 0 for i in sing)
        S = [3, 64, 162, 274]
        assert c.exact_weights(S) == [24, 24, 24, 24, 1] and not c.conflicts(S)
        assert m.all_orders_lp(S) == {"pointed": True, "degree": 1}
        r = m.net_unbroken(S)
        assert r["types"][0] == "su(5)" and r["levels"][0] == 1 and not r["net"]
        r = m.net_unbroken([40, 150, 276])
        assert r["types"][0] == "su(6)" and not r["net"]
    finally:
        m.load_e7()


def test_r506_su7_representative_two_families():
    """su(7)_1 point, su(3)_c and su(2)_L inside su(7) (all such embeddings are Weyl-equivalent):
    the sign-blind bound is 3, the signed search finds 2 families (Y orthogonal to t_A), not 3
    (the long run of core-25, 700 s, also stops at 2)."""
    m.load_point(m.SU7_DATA)
    old = c22._counts
    c22._counts = m.signed_counts
    try:
        c = m.ct()
        fac = {r: i for i, rs in enumerate(c.factor_roots()) for r in rs}
        s3 = [s for s in c22.su3_embeddings() if s[2] == 0][0]
        s2 = [s for s in c22.su2_embeddings(s3) if len(s) == 1 and fac[s[0]] == 0][0]
        net = c22.sm_net(s3, s2)["net"]
        assert c22.family_bound(net) == 3
        r = c22.max_families(net, depth=0, seconds=20)
        assert r["k"] == 2 and r["counts"] == {"Q": 2, "u": 2, "d": 2, "L": 2, "e": 2}
    finally:
        c22._counts = old
        m.load_e7()


@pytest.mark.skipif(not SLOW, reason="slow: set STRINGS4D_SLOW=1 (about 10 min)")
def test_r506_e7_landscape():
    """su(4)_1 point, all 380 regular embeddings with su(3) inside one factor (4 s each): the
    signed search never finds 3 families; the best is 2."""
    m.load_e7()
    h = m.family_landscape(seconds=4.0, depth=1)
    assert sum(h.values()) == 380
    assert max(k[4] for k in h) == 2
