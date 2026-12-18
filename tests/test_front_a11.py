"""Tests for front A-11 (notes/front-a-11.md, R1180-R1186). Fast ones (seconds): the exact L1
minimisation of LatticeOrders against brute force, the F3 count of anomaly-preserving phase
shifts from the recorded sensitivity table, the SU(3) flavour counting, the hidden scales and the
one-loop fits with the R-lifted extras tied to the SUSY-breaking scale. The model-B checks need
the full spectrum (about 40 s to build, a few minutes in all) and run with STRINGS4D_SLOW=1."""
import itertools
import math
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_a11 as fb

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def _toy(weights, sectors, phases):
    st = [(a, tuple(Fr(x) for x in w) + (Fr(0),) * (28 - len(w)), ()) for a, w in
          zip(sectors, weights, strict=True)]
    return st, [Fr(p) for p in phases]


def test_lattice_orders_l1_minimum_matches_brute_force():
    """Three vevs in 2D with a one-dimensional integer kernel, sectors and R phases: the least
    sum |m| over integer m (any sign) with gauge, sector mod 6 and R mod 1 conditions, compared
    with brute force in a box."""
    w = [(1, 0), (0, 1), (2, 3)]
    sect = [1, 2, 2]
    phs = ["1/3", "0", "2/3"]
    fixed_w = [(-3, -1), (5, -2), (0, 0)]
    st, ph = _toy(w + fixed_w, sect + [1, 4, 0], phs + ["0", "1/3", "2/3"])
    lat = fb.LatticeOrders([0, 1, 2], st, ph)
    assert lat.kernel_dim() == 1
    for f, tgt in itertools.product((3, 4, 5), (Fr(0), Fr(1, 3), Fr(2, 3))):
        got = lat.order((f,), tgt)
        best = None
        for m in itertools.product(range(-25, 26), repeat=3):
            if any(sum(m[i] * w[i][c] for i in range(3)) != -fixed_w[f - 3][c] for c in range(2)):
                continue
            if (sum(m[i] * sect[i] for i in range(3)) + st[f][0]) % 6:
                continue
            if (sum(m[i] * ph[i] for i in range(3)) + ph[f] - tgt) % 1:
                continue
            s = sum(abs(x) for x in m)
            best = s if best is None or s < best else best
        assert (got[0] if got else None) == best


SENS = {(0, 0): (0, 2, 0, 0, 0, 0), (2, 0): (0, 0, 0, 0, 0, 0), (2, 1): (2, 0, 0, 0, 0, 1),
        (2, 2): (0, 1, 0, 0, 0, 0), (3, 0): (2, 2, 0, 0, 0, 0), (4, 0): (0, 0, 0, 0, 0, 0),
        (4, 1): (0, 2, 0, 0, 0, 0), (4, 2): (1, 0, 0, 0, 0, 2), (5, 0): (0, 0, 0, 0, 0, 0),
        (5, 1): (2, 0, 0, 0, 0, 1), (5, 2): (0, 1, 0, 0, 0, 0)}
"""Sum of 2T mod 3 per (sector, A2 class) for the factors (c, L, A5@b2, A2@b3, A2@b4, A2@D4) of
model B (test_r1180_r_anomalies checks it)."""
FREE = [(2, 0), (2, 1), (2, 2), (5, 0), (5, 1), (5, 2)]
CPT = {(2, 0): ((4, 0), -1), (2, 1): ((4, 2), -1), (2, 2): ((4, 1), -1)}


def _delta(shifts):
    d = [0] * 6
    for key, t in shifts.items():
        for n in range(6):
            d[n] += int(3 * t) * SENS[key][n]
    return tuple(x % 3 for x in d)


def test_r1180_anomaly_power():
    """Of the 729 CPT-consistent shifts (in thirds) of the twisted ground phases of sectors 2, 4,
    5, exactly 81 keep every A_G: a random wrong assignment passes with probability 1/9. The
    2/9 <-> 8/9 exchange in sectors 2 and 4 alone breaks SU(3)_c, SU(2)_L and SU(3)_D4; the same
    exchange in sectors 2, 4 and 5 together passes (a blind direction)."""
    assert fb.shift_solutions(SENS, FREE, CPT) == (81, 729)
    assert _delta(fb.SWAP_24) == (2, 1, 0, 0, 0, 1)
    assert _delta({**fb.SWAP_24, **fb.SWAP_5}) == (0, 0, 0, 0, 0, 0)
    assert _delta(fb.SWAP_5) != (0,) * 6


def test_su3_flavour_count():
    c = Counter({((1, 0), Fr(-1, 3)): 3, ((-1, 1), Fr(-1, 3)): 3, ((0, -1), Fr(-1, 3)): 3,
                 ((0, 1), Fr(1, 3)): 3, ((1, -1), Fr(1, 3)): 3, ((-1, 0), Fr(1, 3)): 3})
    n3, n3b, rest = fb.su3_flavours(c)
    assert (n3, n3b, sum(rest.values())) == (3, 3, 0)


def test_r1182_hidden_scales():
    """b0 = 3 N_c - N_f: SU(3) with 3 flavours (SU(3)_b3) b0 = 6, with 6 flavours b0 = 3 (in the
    conformal window 3 N_c / 2 < N_f < 3 N_c). Lambda_b3 = M_s exp(-2 pi alpha^-1 / 6): about
    1e16 GeV at alpha^-1 = 4 and below 1e10 GeV at alpha^-1 = 20; even then the meson-induced
    scale Lambda^2 / M_s stays below 3e14 GeV."""
    assert fb.b0_sqcd(3, 3) == 6 and fb.b0_sqcd(3, 6) == 3
    assert 1.5 * 3 < 6 < 3 * 3
    lam4 = fb.lambda_scale(fb.m_string(4.0), 4.0, 6)
    assert 1e16 < lam4 < 2e16
    assert lam4 ** 2 / fb.m_string(4.0) < 3e14
    assert fb.lambda_scale(fb.m_string(20.0), 20.0, 6) < 1e10


def test_r1183_gravitino_requirement():
    """An R-protected mass of 3e14 GeV from one unit of <W> = m_3/2 M_P^2 needs m_3/2 above
    about 1e13 GeV (the most favourable factor (M_P / M_s)^2 is below 50 for alpha^-1 >= 4)."""
    for a_inv in (4.0, 10.0, 25.0):
        ms = fb.m_string(a_inv)
        assert (fb.M_PLANCK_RED / ms) ** 2 < 50
        assert fb.gravitino_mass_needed(3e14, ms) > 6e12


SPLIT = {"u": ((3, 1, Fr(2, 3)), 4, "R"), "Q": ((3, 2, Fr(1, 6)), 1, "R"),
         "d": ((3, 1, Fr(1, 3)), 8, "R"), "eR": ((1, 1, Fr(1)), 5, "R"),
         "eU": ((1, 1, Fr(1)), 3, "U"), "hR": ((1, 2, Fr(1, 2)), 1, "R"),
         "hU": ((1, 2, Fr(1, 2)), 3, "U"), "f13": ((1, 1, Fr(1, 3)), 18, "H"),
         "f23": ((1, 1, Fr(2, 3)), 9, "H")}
"""The vector-like pairs of V_B beyond the MSSM Higgs pair (R1174), split by what lifts them
(test_r1181_protection checks it): R = lifted by one unit of <W> (Giudice-Masiero); U = chiral
under the two extra U(1)s (lifted only when they break); H = hidden-SU(3) quarks with fractional
charge."""


def _fit(m_susy, r_hi, free_r=()):
    menu = {k: spec + ("chiral_pair",) for k, (spec, n, _) in SPLIT.items()}
    cnt = {k: n for k, (spec, n, _) in SPLIT.items()}
    win = {k: ((2e3, r_hi) if t == "R" and k not in free_r else (2e3, 1e19))
           for k, (spec, n, t) in SPLIT.items()}
    return fb.ky_scan(menu, cnt, m_susy, win, grid=100)


def test_r1183_running_with_r_breaking_tied_to_susy_breaking():
    """k_Y = 3 with superpartners at 2 TeV and every R-lifted pair below r_hi (the others free up
    to M_string): no fit for r_hi = 1e16 GeV, a fit only near the string scale (r_hi = 1e17, at
    alpha^-1 between 4 and 8); if the R-lifted states weigh at most 50 m_3/2 and m_3/2 = m_susy,
    no fit at any SUSY scale from 2 TeV to 1e15 GeV."""
    assert _fit(2e3, 1e16) == []
    r = _fit(2e3, 1e17)
    assert r and 4.0 <= r[0][0] and r[-1][0] < 9.0
    assert _fit(2e3, 1e15, free_r=("eR",))                   # the e-type pairs are what costs most
    for ms in (2e3, 1e6, 1e9, 1e12, 1e13, 1e14, 1e15):
        assert _fit(ms, 50 * ms) == []


# ----------------------------------------------------------------------- model B (slow)

@pytest.fixture(scope="module")
def b():
    from strings4d import front_a6 as f6
    from strings4d import front_a8 as f8
    st, s, ph = f8.model_b()
    t, d = f6.MODEL_B
    facs = f6.gauge_factors(f8.PLANE, f6.a5_of(t), d)
    return st, s, ph, facs


@pytest.fixture(scope="module")
def sec(b):
    st, s, ph, _ = b
    return fb.Sector(fb.V_B, st, ph)


@SLOW
def test_r1180_r_anomalies(b):
    """With the R1160 phases every non-abelian Z3 R anomaly vanishes mod 3 (fermions at boson
    phase - 1/3, gauginos at +1/3). Phases without the ground-state term are not even in thirds;
    moving theta by one unit breaks SU(3)_c, SU(2)_L and SU(3)_D4. The sensitivity table is SENS;
    the partial 2/9 <-> 8/9 exchange fails, the global one passes."""
    from strings4d import front_a8 as f8
    st, s, ph, facs = b
    assert set(fb.r_anomalies(st, ph, facs).values()) == {0}
    naive = [None if p is None else f8.naive_phase(st[i][0], st[i][2], s)
             for i, p in enumerate(ph)]
    assert any(x != 0 for x in fb.r_anomalies(st, naive, facs).values())
    idx = fb.index_sums(st, ph, facs)
    assert {k: int(v) % 3 for k, v in idx.items()} == {"c": 1, "L": 2, "A5@b2": 0, "A2@b3": 0,
                                                       "A2@b4": 0, "A2@D4": 1}
    cl = fb.glue_classes(st, ph)
    assert fb.anomaly_sensitivity(st, ph, facs, cl) == SENS
    bad = fb.r_anomalies(st, fb.phases_with_shifts(ph, cl, fb.SWAP_24), facs)
    assert any(x != 0 for x in bad.values())
    good = fb.r_anomalies(st, fb.phases_with_shifts(ph, cl, {**fb.SWAP_24, **fb.SWAP_5}), facs)
    assert set(good.values()) == {0}


@SLOW
def test_r1181_protection(b, sec):
    """V_B: ranks (supersymmetric, without the R rule, with one unit of <W>) of the light
    vector-like blocks: u (0, 3, 4), Q (0, 1, 1), doublets (2, 4, 4), d (6, 13, 14), e (3, 4, 8);
    the six sector-5 doublets are charged under the two extra unbroken U(1)s, every Dbar is
    neutral; no meson of either hidden SU(3) gives a u-type or (3,2,1/6) mass term at any order;
    with all 75 neutral singlets as vevs every u-type pair is lattice-allowed."""
    from strings4d import front_a8 as f8
    from strings4d import front_a10 as fa
    st, s, ph, facs = b
    c = sec.va.comps
    want = {"u": (0, 3, 4), "Q": (0, 1, 1), "D": (2, 4, 4), "d": (6, 13, 14), "e": (3, 4, 8)}
    for name, r in want.items():
        rows, cols = sec.block(name, c["D_h"] if name == "D" else c[name])
        p = fb.pair_protection(rows, cols, sec.va.comp, sec.lat, st, ph)
        assert (p["susy"], p["no_r"], p["gm"]) == r
    # the R-forbidden u-type mass terms all have R phase 0 (one unit of <W> lifts them)
    rows, cols = sec.block("u", c["u"])
    for i in rows:
        for j in cols:
            for _, mi in fa.terms((i, j), sec.va.comp, st, ph, r_rule=False):
                tot = ph[i] + ph[j] + sum(x * ph[v] for x, v in zip(mi, fb.V_B, strict=True))
                assert tot % 1 == 0
    for lab in ("A2@b3", "A5@b2"):
        ub = f8.unbroken_roots(list(fb.V_B), st)[lab]
        sr = fb.simple_roots(ub)
        dl = [tuple(int(f8.dot(st[i][1], a)) for a in sr) for i in range(len(st))]
        q = [i for i in range(len(st)) if ph[i] is not None and dl[i] == (1, 0)]
        qb = [i for i in range(len(st)) if ph[i] is not None and dl[i] == (-1, 0)]
        for name in ("u", "Q"):
            rows, cols = sec.block(name, c[name])
            assert not any(fa.lowest((i, j, x, y), sec.va.comp, st, ph) for i in rows
                           for j in cols for x in q for y in qb)
    pool = f8.neutral_singlets(st, s)
    lat75 = fb.LatticeOrders(pool, st, ph)
    rows, cols = sec.block("u", c["u"])
    assert all(lat75.particular((i, j), f8.PHI_W) is not None for i in rows for j in cols)


@SLOW
def test_r1182_hidden_content(b):
    """The unbroken hidden SU(3)s of V_B: SU(3)_b3 with 3 flavours (3, Y = -1/3) + (3bar, 1/3)
    and the SU(3) left from SU(6) with 6 flavours (Y = -1/3, 2/3 and conjugates); every hidden
    quark has fractional charge."""
    st, s, ph, _ = b
    for lab, nf in (("A2@b3", 3), ("A5@b2", 6)):
        cont = fb.hidden_flavours(list(fb.V_B), st, ph, lab)
        n3, n3b, rest = fb.su3_flavours(cont)
        assert (n3, n3b, sum(rest.values())) == (nf, nf, 0)
        assert all(y.denominator == 3 for (_, y) in cont)


@SLOW
def test_r1184_down_yukawa_rank_one(b, sec):
    """The three sector-4 d^c of the (3,3,3) pattern (271, 283, 290) and 286 have supersymmetric
    masses of rank 3 with 231, 253, 255: one light combination. For every H_d candidate the down
    Yukawa among genuinely light fields has rank at most 1 (R-symmetric vacuum)."""
    from strings4d import front_a10 as fa
    st, s, ph, _ = b
    rows = [271, 283, 286, 290]
    cols = [231, 253, 255]
    pat = fa.mass_pattern(rows, cols, sec.va.comp, st, ph)
    assert len(fa.max_matching(pat, rows, cols)) == 3
    drows, dcols = sec.block("D", sec.va.comps["D_h"])
    hu = fa.iso_partner(dcols[0], st, ph)
    for h in drows:
        r = fb.family_orders(sec, {hu: 1}, {h: 1}, eps=0.1, delta=0.0, seed=3)
        assert r["d"][1] is None
    r = fb.family_orders(sec, {hu: 1}, {4: 1}, eps=0.1, delta=0.0, seed=3)
    assert r["d"][0] is not None and abs(r["d"][0] - 3) < 0.7      # one family, cubic


@SLOW
def test_r1185_physical_higgs(b, sec):
    """After R breaking by one unit of <W> (delta = m_3/2 / M_s = 1e-15, eps = 0.1): mu singular
    values at eps^1, eps^6 (supersymmetric), delta eps^0 and delta eps^8; the lightest pair is
    H_d = the untwisted doublet (state 4) with H_u on the sector-4 Dbar 273, 275, 291; three Dbar
    stay exactly massless. Up Yukawa with that H_u: (3, 6, 6) while R is unbroken, order >= 12
    for all three families once the R-protected pairs are integrated out; the sector-2 H_u gives
    (5, 5, 5) in both regimes. Leptons with H_d = 4: six doublets at order 5."""
    st, s, ph, _ = b
    r = fb.higgs_analysis(sec, eps=0.1, delta=1e-15, seed=1)
    mu = r["mu_log_eps"]
    assert r["mu_zero"] == 3 and len(mu) == 4
    assert [round(x) for x in mu] == [1, 6, 15, 23]
    assert r["Hd"][4] > 0.99
    assert sum(v for k, v in r["Hu"].items() if k in (273, 275, 291)) > 0.99
    assert all(abs(x - 2) < 0.7 for x in r["e"])
    from strings4d import front_a10 as fa
    h4 = fa.iso_partner(273, st, ph)
    h2 = fa.iso_partner(112, st, ph)
    sym = fb.family_orders(sec, {h4: 1}, {4: 1}, delta=0.0, seed=3)
    brk = fb.family_orders(sec, {h4: 1}, {4: 1}, delta=1e-8, seed=3)
    assert [round(x) for x in sym["u"]] == [3, 6, 6]
    assert all(x is None or x >= 12 for x in brk["u"])
    for dl in (0.0, 1e-8):
        u2 = fb.family_orders(sec, {h2: 1}, {4: 1}, delta=dl, seed=3)["u"]
        assert [round(x) for x in u2] == [5, 5, 5]
    assert all(math.isfinite(x) for x in sym["e"] if x is not None)
