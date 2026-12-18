"""Tests for front A-10 (notes/front-a-10.md, R1170-...). Fast ones (a few seconds): the exact
completion enumerator against brute force, the Dulmage-Mendelsohn light sets, the tropical
singular values, and the one-loop fits with the light content recorded from the slow runs. The
model-B checks need the full spectrum (about 40 s, plus a few minutes for the engine traces) and
run with STRINGS4D_SLOW=1."""
import itertools
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_a10 as fa

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def _toy_states(weights):
    return [(0, tuple(Fr(x) for x in w), ()) for w in weights]


def test_completer_matches_brute_force_kernel_dim_two():
    """Four vev weights in 2D with a two-dimensional kernel of mixed signs (pointed cone): every
    non-negative integer solution of sum m_i w_i = t, compared with brute force."""
    w = [(1, 0) + (0,) * 26, (0, 1) + (0,) * 26, (-1, 2) + (0,) * 26, (2, -1) + (0,) * 26]
    # 1 + 1 + ... : the vectors (1,0),(0,1),(-1,2),(2,-1): kernel e.g. (1,-2,1,0), (-2,1,0,1)
    st = _toy_states(w)
    comp = fa.Completer(range(4), st)
    assert comp.kernel_dim() == 2
    for tgt in [(3, 3), (5, 1), (0, 4), (2, 7)]:
        t = tuple(Fr(x) for x in tgt) + (Fr(0),) * 26
        got = sorted(comp(t))
        brute = sorted(m for m in itertools.product(range(12), repeat=4)
                       if all(sum(m[i] * w[i][c] for i in range(4)) == t[c] for c in range(2)))
        assert got == brute


def test_completer_rejects_unbounded_cone():
    w = [(1,) + (0,) * 27, (-1,) + (0,) * 27, (0, 1) + (0,) * 26]
    with pytest.raises(fa.PointedConeError):
        fa.Completer(range(3), _toy_states(w))


def test_light_sets_dulmage_mendelsohn():
    """3 rows x 2 columns, edges r0-c0, r1-c0, r2-c1: rank 2; r0 and r1 can each be left
    unmatched (both light), r2 is always matched (heavy); no light column."""
    edges = {("r0", "c0"): 1, ("r1", "c0"): 1, ("r2", "c1"): 1}
    lr, lc, rk = fa.light_sets(edges, ["r0", "r1", "r2"], ["c0", "c1"])
    assert rk == 2 and lr == ["r0", "r1"] and lc == []


def test_tropical_singular_values():
    """eps-power matrix [[3, 5], [5, 9]] (orders): T1 = 3, T2 = min(3 + 9, 5 + 5) = 10, so the
    families come at orders 3 and 7; a zero row lowers the rank."""
    m = {(0, 0): 3, (0, 1): 5, (1, 0): 5, (1, 1): 9}
    assert fa.tropical_orders(m, [0, 1], [0, 1], kmax=2) == [3, 7]
    assert fa.tropical_orders({(0, 0): 3}, [0, 1], [0, 1], kmax=2) == [3, None]


def test_extras_menu_pairs_conjugates():
    c = Counter({(3, 1, Fr(1, 3), 1): 5, (3, 1, Fr(-1, 3), -1): 2, (1, 2, Fr(1, 2), 0): 4,
                 (1, 2, Fr(-1, 2), 0): 1})
    pairs, net = fa.extras_menu(c)
    assert pairs == Counter({(3, 1, Fr(1, 3)): 2, (1, 2, Fr(1, 2)): 1})
    assert net == Counter({(3, 1, Fr(1, 3), 1): 3, (1, 2, Fr(1, 2), 0): 3})


# ----------------------------------------------------------------------- running (fast)

V_STAR_PAIRS = {(3, 1, Fr(2, 3)): 4, (3, 1, Fr(1, 3)): 8, (3, 2, Fr(1, 6)): 1, (1, 1, Fr(1)): 8,
                (1, 1, Fr(1, 3)): 18, (1, 1, Fr(2, 3)): 9, (1, 2, Fr(1, 2)): 5}
"""Vector-like pairs left massless in the best vacuum V* (test_r1174_light_content checks it)."""
PROTECTED = {"(3,1,2/3)", "(3,2,1/6)"}
FRACTIONAL = {"(1,1,1/3)", "(1,1,2/3)"}


def _menu(kind, drop_higgs):
    m, c = {}, {}
    for (d3, d2, y), k in V_STAR_PAIRS.items():
        if drop_higgs and (d3, d2, y) == (1, 2, Fr(1, 2)):
            k -= 1                                 # the MSSM Higgs pair is already in B_MSSM
        nm = f"({d3},{d2},{y})"
        m[nm], c[nm] = (d3, d2, y, kind), k
    return m, c


def test_r1174_running_with_the_real_light_content():
    """k_Y = 3 and the light content of V*: with every extra pair below 10^10 GeV no fit at all
    (with or without superpartners); with superpartners at 2 TeV and every non-protected pair
    free up to M_string, k_Y = 3 needs the R-protected u-type and (3,2,1/6) pairs above
    3 x 10^14 GeV; without superpartners no fit at any masses, even with a light gluino and
    wino."""
    from strings4d import core_sixtyfour as c64
    ms, cs = _menu("chiral_pair", True)
    mv, cv = _menu("vl", False)
    assert fa.ky_window(ms, cs, True, 2e3, 1e10) is None
    assert fa.ky_window(mv, cv, False, 2e3, 1e10) is None
    rest = set(ms) - PROTECTED
    lo14 = fa.ky_window(ms, cs, True, 2e3, 1e14, free=rest)
    assert lo14 is not None and lo14[1] < 3
    hi15 = fa.ky_window(ms, cs, True, 2e3, 1e15, free=rest)
    assert hi15 is not None and hi15[0] <= 3 <= hi15[1]
    assert c64.ky_interval(ms, cs, susy=True)[1] > 3          # all masses free: fits (R1153)
    mv.update(c64.MENU_ADJ)
    cv.update({"octet": 1, "triplet": 1})
    assert c64.ky_interval(mv, cv)[1] < 3                       # no SUSY: no fit at any masses
    # the four R-protected u-type pairs alone already forbid k_Y = 3 below the GUT scale
    m = {"u": (3, 1, Fr(2, 3), "chiral_pair"), "Q": (3, 2, Fr(1, 6), "chiral_pair")}
    assert fa.ky_window(m, {"u": 4, "Q": 1}, True, 2e3, 1e10) is None
    assert fa.ky_window(m, {"u": 4, "Q": 1}, True, 2e3, 1e16)[1] < 3


# ----------------------------------------------------------------------- model B (slow)

V_STAR = (128, 172, 206, 220, 272, 279, 307, 328, 342, 348, 378, 398, 412)
"""The best vacuum of the MILP scan (state indices of front_a8.model_b())."""


@pytest.fixture(scope="module")
def b():
    from strings4d import front_a8 as f8
    return f8.model_b()


@SLOW
def test_r1170_vacua_b_and_c_not_d_flat(b):
    """Vacua B and C of R1163 put vevs on two components (weights differing by a root of the
    hidden SU(6) or SU(3)_b4) of one multiplicity-one multiplet: an off-diagonal D-term survives.
    Vacuum A is off-diagonal safe."""
    from strings4d import front_a8 as f8
    st, s, ph = b
    roots = fa.all_roots()
    ok = {k: fa.offdiag_colourable(f8.vacuum_states(v, st, ph), st, roots)
          for k, v in (("A", f8.VACUUM_A), ("B", f8.VACUUM_B), ("C", f8.VACUUM_C))}
    assert ok == {"A": True, "B": False, "C": False}
    vb = f8.vacuum_states(f8.VACUUM_B, st, ph)
    assert len(fa.root_conflicts(vb, st, roots)) == 2
    # the LP method of R1163 (random objectives, no binary variables) rarely respects it
    t20 = fa.t20_state(st, ph)
    sups = fa.d_flat_directions(st, s, n_obj=400, seed=1, must=(t20,))
    assert len(sups) == 400
    assert sum(fa.offdiag_colourable(x, st, roots) for x in sups) == 30
    assert len(fa.root_conflicts(f8.neutral_singlets(st, s), st, roots)) == 96


@SLOW
def test_r1171_best_vacuum(b):
    """V*: exact D-flat point with the FI term, off-diagonal safe, F-flat to all orders with the
    R rule (not without), hidden SU(6) -> SU(3), SU(3)_b3 intact, fractional charges confinable,
    rank 12; the nine Yukawas: u (3, 6, 6) with H_u from sector 4, d (3, 3, 3) with H_d from
    sector 0 or (3, 6, 6) with H_d from sector 3, e (5, 5, 5) or (8, 8, 8)."""
    import sympy as sp

    from strings4d import front_a8 as f8
    st, s, ph = b
    v = list(V_STAR)
    ta = f8.anomalous_direction(st, s)
    n, lam = f8.d_flat_point(v, st, ta)
    assert lam > 0 and all(x > 0 for x in n)
    assert fa.offdiag_colourable(v, st, fa.all_roots())
    va = fa.VacuumAnalysis(v, st, ph)
    assert fa.f_flat(va.comp, st, ph) == []
    assert len(fa.f_flat(va.comp, st, ph, r_rule=False)) == 4
    assert {k: len(r) for k, r in f8.unbroken_roots(v, st).items()} == \
        {"A5@b2": 6, "A2@b3": 6, "A2@b4": 0, "A2@D4": 0}
    assert f8.fractional_states(v, st, ph) == (54, 0)
    assert sp.Matrix([list(st[i][1]) for i in v]).rank() == 12
    rep = va.report()
    u = {st[h][0]: o for h, o in rep["u"].items() if o[0] is not None}
    assert u == {2: [5, 5, 5], 4: [3, 6, 6]}
    assert rep["d"][4] == [3, 3, 3] and st[4][0] == 0
    assert rep["d"][203] == [3, 6, 6] and st[203][0] == 3
    assert rep["e"][4] == [5, 5, 5] and rep["e"][203] == [8, 8, 8]


@SLOW
def test_r1175_r_protection(b):
    """In V* and in vacuum A the u-type (7 x 4) and extra quark-doublet (4 x 1) vector-like mass
    matrices have generic rank 0 at all orders with the R rule; with the gauge and sector rules
    only, the u-type rank is 3."""
    from strings4d import front_a8 as f8
    st, s, ph = b
    for v in (V_STAR, tuple(f8.vacuum_states(f8.VACUUM_A, st, ph))):
        va = fa.VacuumAnalysis(v, st, ph)
        assert va.light("u", va.comps["u"])[2:] == (0, 7, 4)
        assert va.light("Q", va.comps["Q"])[2:] == (0, 4, 1)
        assert fa.u_rank_without_r(va) == 3


@SLOW
def test_r1172_down_yukawas_discrete_obstruction(b):
    """Vacuum A: of the 220 light Q d H_d triples (one component), 215 are forbidden at every
    order by an unbroken discrete symmetry (no integer solution of gauge + sector + R), 3 only by
    positivity, 2 allowed; with all 75 neutral singlets as vevs no triple is lattice-forbidden."""
    from strings4d import front_a8 as f8
    st, s, ph = b
    v = f8.vacuum_states(f8.VACUUM_A, st, ph)
    va = fa.VacuumAnalysis(v, st, ph)
    c = va.comps
    q = va.light("Q", c["Q"])[0]
    d = va.light("d", c["d"])[0]
    h = va.light("D", c["D_h"])[0]
    ob = fa.Obstruction(v, st, ph, va.comp)
    cnt = Counter(ob((i, j, k)) for i in q for j in d for k in h)
    assert cnt == Counter({"discrete": 215, "cone": 3, "allowed": 2})
    assert fa.lattice_allowed_all_singlets([(i, j, k) for i in q for j in d for k in h], st, s, ph)


@SLOW
def test_r1173_r_rule_sectors_0_and_3():
    """The rho eigenvalues of every physical massless scalar of the untwisted and g^3-twisted
    sectors, from three cyclic orbifolds of the engine (u = g rho, g rho^2, g^3 rho), agree with
    R1160 up to the global orientation rho <-> rho^-1 (which leaves the selection rule unchanged);
    the twisted ground-state phase of sector 3 is 0 (1/3 and 2/3 excluded)."""
    orbs = {}
    r3 = fa.r_rule_check(3, orbs)
    assert r3["n"] == 236 and r3["sigma"][-1] == 236
    assert r3["ground"] == {Fr(1, 3): 0, Fr(2, 3): 0}
    r0 = fa.r_rule_check(0, orbs)
    assert r0["n"] == 44 and r0["sigma"][-1] == 44 and r0["sigma"][1] == 20
    assert r0["r2"][1] == 12 and r0["r2"][-1] == 12


@SLOW
def test_r1174_light_content(b):
    """The light content of V* (all orders, generic rank, one component per class): exactly three
    SM families plus the vector-like pairs V_STAR_PAIRS."""
    st, s, ph = b
    va = fa.VacuumAnalysis(V_STAR, st, ph)
    pairs, net = fa.extras_menu(fa.light_content(va.comp, st, ph))
    assert dict(pairs) == V_STAR_PAIRS
    assert net == Counter({(1, 1, Fr(-1), 0): 3, (1, 2, Fr(1, 2), 0): 3, (3, 1, Fr(-1, 3), 1): 3,
                           (3, 1, Fr(2, 3), 1): 3, (3, 2, Fr(-1, 6), -1): 3})
