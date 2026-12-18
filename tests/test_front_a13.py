"""Tests for front A-13 (notes/front-a-13.md, R1190-...). Fast ones (seconds): the R-breaking
criterion (Smith normal form with sectors and R phases) on toy vev sets, the pointed-cone test and
the union argument (two D-flat points give a mixed-sign gauge kernel). The model-B checks need
the full spectrum (about 40 s to build, minutes in all) and run with STRINGS4D_SLOW=1."""
import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_a13 as f13

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def _toy(weights, sectors, phases):
    st = [(a, tuple(Fr(x) for x in w) + (Fr(0),) * (28 - len(w)), ()) for a, w in
          zip(sectors, weights, strict=True)]
    return st, [Fr(p) for p in phases]


def test_r_breaking_criterion_toy():
    """Two vevs of opposite charge: the invariant phi_1 phi_2 (Laurent or not) breaks R iff its
    sectors add to 0 mod 6 and its R phase is nonzero; with sector sum 1 the power that is
    sector-allowed is the sixth, of phase 6 x 1/3 = 0, so rho g^4 survives."""
    st, ph = _toy([(1, 0), (-1, 0)], [0, 0], ["0", "1/3"])
    m = f13.r_breaking([0, 1], st, ph)
    assert m is not None and f13.holds_r(m, [0, 1], st, ph)
    st, ph = _toy([(1, 0), (-1, 0)], [1, 0], ["0", "1/3"])
    assert f13.r_breaking([0, 1], st, ph) is None
    st, ph = _toy([(1, 0), (-1, 0)], [0, 0], ["1/3", "2/3"])
    assert f13.r_breaking([0, 1], st, ph) is None
    # independent weights: no gauge kernel, R always survives (a vertex of the D-flat polytope)
    st, ph = _toy([(1, 0), (0, 1)], [0, 0], ["0", "1/3"])
    assert f13.r_breaking([0, 1], st, ph) is None


def test_pointed_cone_and_union_kernel():
    """phi_1 phi_2 with opposite charges is a non-negative invariant (not pointed); two D-flat
    points n_1, n_2 of sum n w = -t give the mixed-sign kernel vector n_1 - n_2."""
    st, _ = _toy([(1, 0), (-1, 0)], [0, 0], ["0", "0"])
    assert not f13.pointed([0, 1], st)
    # t = (1, 1): vertex A = {(-1, 0), (0, -1)}, vertex B = {(-1, -1)}; union kernel (1, 1, -1)
    st, ph = _toy([(-1, 0), (0, -1), (-1, -1)], [0, 0, 0], ["0", "0", "1/3"])
    assert f13.pointed([0, 1, 2], st)
    assert f13.gauge_kernel_dim([0, 1], st) == 0
    assert f13.gauge_kernel_dim([0, 1, 2], st) == 1
    m = f13.r_breaking([0, 1, 2], st, ph)
    assert m is not None and sorted(abs(x) for x in m) == [1, 1, 1]
    assert f13.holds_r(m, [0, 1, 2], st, ph)


def test_mass_scale():
    """An order-n mass term gives eps^(n - 2) M_s: order 4 with eps = 0.1 is 1e-2 M_s."""
    assert abs(f13.mass_scale(4, 0.1, 2e17) - 2e15) < 1e3


def test_term_finder_matches_brute_force():
    """TermFinder (LP screen, Smith screen, integer programme minimising sum m) against brute
    force over m in a box: three vevs in 2D with a one-dimensional kernel (mixed signs, so the
    cone is pointed), sectors and R phases; existence and lowest order for every fixed field and
    with or without the R rule."""
    import itertools

    from strings4d import front_a8 as f8
    w = [(1, 0), (0, 1), (-1, -1)]
    fixed_w = [(-2, -1), (-1, -1), (-3, -2), (0, 0), (1, 1)]
    sect = [1, 2, 3]
    fsec = [3, 4, 0, 0, 2]
    phs = ["1/3", "0", "2/3"]
    fph = ["0", "1/3", "2/3", "0", "1/3"]
    st, ph = _toy(w + fixed_w, sect + fsec, phs + fph)
    tf = f13.TermFinder([0, 1, 2], st, ph)
    for f in range(3, 8):
        for r_rule in (True, False):
            best = None
            for m in itertools.product(range(13), repeat=3):
                if any(sum(m[i] * w[i][c] for i in range(3)) != -fixed_w[f - 3][c]
                       for c in range(2)):
                    continue
                if (fsec[f - 3] + sum(m[i] * sect[i] for i in range(3))) % 6:
                    continue
                tot = ph[f] + sum(m[i] * ph[i] for i in range(3))
                if r_rule and tot % 1 != f8.PHI_W:
                    continue
                if best is None or sum(m) < best:
                    best = sum(m)
            got = tf.order((f,), r_rule)
            assert got == (None if best is None else 1 + best), (f, r_rule)
    assert tf.timeouts == 0


def test_offdiag_fast_matches_reference():
    """OffDiag (pairs listed once per pool) agrees with offdiag_class: no root-separated pair
    (colourable), one pair for a root (single: D_alpha != 0), two pairs for the same root (open),
    and a weight with two copies (colourable by sharing the vevs between the copies)."""
    root = (1, -1)
    w = [(1, 0), (0, 1), (2, 0), (1, 1), (3, 0), (2, 1), (2, 1), (3, 0)]
    st, _ = _toy(w, [0] * 8, ["0"] * 8)
    st = [(a, x, (Fr(0),)) for a, x, _ in st]
    roots = [tuple(Fr(x) for x in root) + (Fr(0),) * 26]
    off = f13.OffDiag(range(8), st, roots)
    for vevs, want in (((0, 2), "colourable"), ((0, 1), "single"), ((0, 1, 2, 3), "open"),
                       ((4, 5), "colourable")):
        assert off(vevs) == want == f13.offdiag_class(vevs, st, roots), vevs


# ======================================================================= model B (slow)

@pytest.fixture(scope="module")
def b():
    from strings4d import front_a8 as f8
    from strings4d import front_a10 as fa
    st, s, ph = f8.model_b()
    return st, s, ph, fa.all_roots()


@SLOW
def test_r1190_r_broken_flat_vacua_keep_u_and_q_massless(b):
    """The six R-breaking flat vacua with the R1160 phases: exact D-flat point with the FI term,
    pointed cone, off-diagonal D-terms (four colourable, two open), a verified R-breaking witness,
    F-flat to all orders with the R rule (no time-outs) and NOT F-flat without it; yet the u-type
    and (3,2,1/6) blocks have rank 0 at all orders: every u mass term is blocked by the cone
    (needs negative vev powers) or by a residual discrete gauge x Z6 symmetry, not by R. Light
    d / e conjugates 6 / (7 or 6); extra U(1)s 0, 0, 2, 2, 1, 2."""
    from strings4d import front_a8 as f8
    st, s, ph, roots = b
    ta = f8.anomalous_direction(st, s)
    want_u1 = (0, 0, 2, 2, 1, 2)
    want_oc = ("colourable", "open", "colourable", "colourable", "open", "colourable")
    rk = f13.weight_rank(st)
    for v, u1, oc in zip(f13.R_BROKEN_R1160, want_u1, want_oc, strict=True):
        assert f8.d_flat_point(list(v), st, ta) is not None
        assert f13.pointed(v, st)
        assert f13.offdiag_class(v, st, roots) == oc
        m = f13.r_breaking(v, st, ph)
        assert m is not None and f13.holds_r(m, v, st, ph)
        tf = f13.TermFinder(v, st, ph)
        assert tf.first_f_term() is None and tf.timeouts == 0
        assert tf.first_f_term(r_rule=False) is not None
        va = f13._Va(v, st, ph)
        rep = {n: f13.block_report(va, n, tf) for n in f13.BLOCKS}
        assert rep["u"]["rank"] == 0 and rep["u"]["light_cols"] == 4
        assert rep["Q"]["rank"] == 0 and rep["Q"]["light_cols"] == 1
        assert rep["d"]["light_cols"] == 6 and rep["e"]["light_cols"] in (6, 7)
        assert not f13.passes_a(rep, 8)
        assert f13.extra_u1(v, st, rk) == u1
        rows, cols = f13.block_rows_cols(va, "u")
        for i in rows:
            for j in cols:
                assert tf.exists((i, j)) is None
    # the first one: one up family (top cubic), no down and no lepton Yukawa at all
    y = f13.yukawa_orders(f13.R_BROKEN_R1160[0], st, ph)
    assert round(y["u"][0]) == 3 and y["u"][1] is None
    assert y["d"] == [None] * 3 and y["e"] == [None] * 3


@SLOW
def test_r1190_term_finder_agrees_with_completer(b):
    """On V_B (front A-10/11) the integer programme and front_a10's exact enumeration agree:
    F-flat with the R rule, not without it, and not with the swapped phases; V_B keeps R."""
    from strings4d import front_a10 as fa
    from strings4d import front_a11 as f11
    st, s, ph, _ = b
    phs = f13.swapped_phases(st, ph)
    comp = fa.Completer(f11.V_B, st)
    for p, r_rule in ((ph, True), (ph, False), (phs, True)):
        tf = f13.TermFinder(f11.V_B, st, p)
        assert (tf.first_f_term(r_rule) is None) == (not fa.f_flat(comp, st, p, r_rule))
    assert not fa.f_flat(comp, st, ph) and fa.f_flat(comp, st, phs)
    assert f13.r_breaking(f11.V_B, st, ph) is None


@SLOW
def test_r1191_swapped_phases(b):
    """With 2/9 <-> 8/9 swapped in sectors 2, 4, 5: the five R-breaking flat vacua break every
    extra U(1), but at most one u-type pair and at most one e-type pair get a mass (three or four
    u pairs and ten or eleven e pairs stay massless at all orders); up Yukawa at order 5 or
    absent, no down or lepton Yukawa."""
    from strings4d import front_a8 as f8
    st, s, ph, roots = b
    phs = f13.swapped_phases(st, ph)
    ta = f8.anomalous_direction(st, s)
    rk = f13.weight_rank(st)
    for v in f13.R_BROKEN_SWAP:
        assert f8.d_flat_point(list(v), st, ta) is not None
        assert f13.offdiag_class(v, st, roots) == "colourable"
        m = f13.r_breaking(v, st, phs)
        assert m is not None and f13.holds_r(m, v, st, phs)
        tf = f13.TermFinder(v, st, phs)
        assert tf.first_f_term() is None and tf.timeouts == 0
        va = f13._Va(v, st, phs)
        rep = {n: f13.block_report(va, n, tf) for n in f13.BLOCKS}
        assert rep["u"]["rank"] <= 1 and rep["e"]["rank"] <= 1
        assert not f13.passes_a(rep, 8)
        assert f13.extra_u1(v, st, rk) == 0
    y = f13.yukawa_orders(f13.R_BROKEN_SWAP[0], st, phs)
    assert round(y["u"][0]) == 5
    assert y["d"] == [None] * 3 and y["e"] == [None] * 3
