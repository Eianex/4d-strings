"""A5^4D4 #23 (R074 model): all-order F-term sources and their rules, the colour x hidden SU(3)
structure, and the couplings of the 7-vev kernel-1 vacuum (notes/rigid-a5d4-23.md, R075-R079).

opus-5.5-high (subagent), 2026-12-15. Exact arithmetic for charges, towers and rules; the
invariant projections use float64 linear algebra on small integer matrices (tolerance 1e-8).
About 90 s in all (the model and its vertices are built once).
"""

import os
from collections import Counter
from fractions import Fraction

import pytest

import strings4d.rigid_a5d4_23 as R
import strings4d.rigid_census_vacua as V


@pytest.fixture(scope="module")
def model():
    cm = R.load()
    verts = R.all_vertices(cm)
    cands = cm.singlets(R.E23, R.Y23)
    S = [cands[i] for i in R.S23]
    return cm, verts, S


def test_degree_five_sources_pass_every_rule_and_full_gauge_invariance(model):
    """R075. Every state is one lattice vertex (one right momentum = fixed-point label, one
    H-momentum), so the block rule sees the full space-group label. The four degree-5 sources
    psi.phi^4 of the vacuum pass twist, R-charge (h_total integral >= 1), the A2 and D4 momentum
    rules, and full non-abelian gauge invariance with Bose symmetry (three vevs are components of
    one (2,2,2) of SU(2)^3)."""
    cm, verts, S = model
    assert set(verts) == cm.fset and all(len(v) == 1 for v in verts.values())
    src = [x for x in V.sources(cm, S, 5) if x[4] == "pass"]
    assert [x[1] for x in src] == [5] * 4
    mid = R.multiplet_ids(cm)
    assert sorted(Counter(mid[s] for s in S).values()) == [1, 1, 2, 3]
    k = R.vacuum(cm, verts, extra=False)
    for _, _, psi, ms, _ in src:
        fs = [psi] + [S[i] for i in ms]
        n = [ms.count(i) for i in range(7)]
        _, tw, h, need = k.member([psi], n)
        assert R.congruence(tw, h, need) is None and R.inequalities(h, need) == "pass"
        assert tuple(h) == (1, 2, 2)                # one picture change in the A2 and -1 planes
        assert R.invariant_component(cm, fs, mid)


def test_all_order_towers_of_the_seven_vev_vacuum(model):
    """R075. Kernel 1: 22 fields have a source tower psi.phi^n1.I^t. 13 towers fail a congruence
    in every class t mod 6 (dead at every order), 9 pass (lowest degrees 5, 5, 5, 5, 8, 14, 14, 14,
    14), and every power I^t fails (A2 mod 3)."""
    cm, verts, S = model
    k = R.vacuum(cm, verts, extra=False)
    src, gio = k.sources(dmax=20)
    assert len(src) == 22 and gio == ("dead", None)
    c = Counter(v[0] for v in src.values())
    assert c == {"dead": 13, "pass": 9}
    assert sorted(v[1] for v in src.values() if v[0] == "pass") == [5, 5, 5, 5, 8, 14, 14, 14, 14]


def test_colour_and_hidden_su3_see_the_same_matter(model):
    """R076. Colour and the hidden SU(3) are two different SU(3) factors of the 4D gauge group
    (both level 1). Every coloured weight is a (3, 3) or (3bar, 3bar) of SU(3)_c x SU(3)_h, no
    colour singlet is charged under SU(3)_h, no coloured weight has Y = 0 and no massless weight
    is charged under the two unbroken SU(6). So no vev can break SU(3)_h without breaking colour,
    and no (3, 3bar) field exists for the diagonal SU(3)."""
    cm, verts, S = model
    M = cm.M
    simple, col, h3 = R.unbroken_data(cm, S)
    G = M.factors()
    assert col in G and h3 in G and col != h3
    assert {M.ip(r, r) for r in col + h3} == {2}
    chh = M.chain(h3)
    tab = Counter()
    for q in M.fields:
        c = R._rep3((M.ip(q, R.E23[0]), M.ip(q, R.E23[1])))
        h = R._rep3((M.ip(q, chh[0]), M.ip(q, chh[1])))
        tab[c, h] += 1
        if c != 1:
            assert M.ip(q, R.Y23) != 0
    assert set(tab) == {(1, 1), (3, 3), (-3, -3)}
    su6 = [f for f in M.factors([r for r in M.roots if all(M.ip(r, s) == 0 for s in S)])
           if len(f) == 30]
    assert len(su6) == 2 and not any(M.ip(q, r) for q in M.fields for f in su6 for r in f)


def test_couplings_of_the_seven_vev_vacuum(model):
    """R077. Light multiplets and couplings, all orders (rules as necessary conditions).
    Exactly two H_u and one Y = -1/2 doublet have no mass term at any order (so mu = 0 for them),
    and two d^c; the top Yukawa with the light u^c needs a never-massive H_u and first appears at
    degree 9 (Q u^c H_u phi^6), then 20; the never-massive Y = -1/2 doublet has no Q d^c coupling
    with the light d^c at any order; Q Q Q L has no invariant (one Q multiplet: the colour and
    hidden epsilon tensors are antisymmetric, so the weak part would have to be totally symmetric)
    and no gauge-invariant completion; u^c d^c d^c with light u^c and d^c appears at degree 5; the
    Yukawa Q u^c H has exactly one invariant (delta in the hidden index: equal for the families)."""
    cm, verts, S = model
    k = R.vacuum(cm, verts)
    mu = R.multiplets(cm, S)
    f = Fraction
    assert {key: len(v) for key, v in mu.items() if key[:3] != (1, 1, 1) or key[3]} == {
        (3, 3, 2, f(1, 6)): 1, (-3, -3, 1, f(-2, 3)): 2, (-3, -3, 1, f(1, 3)): 5,
        (3, 3, 1, f(2, 3)): 1, (3, 3, 1, f(-1, 3)): 4, (1, 1, 2, f(-1, 2)): 18,
        (1, 1, 2, f(1, 2)): 15, (1, 1, 1, f(1)): 11, (1, 1, 1, f(-1)): 8}
    Q = mu[3, 3, 2, f(1, 6)][0]
    U, D = mu[-3, -3, 1, f(-2, 3)], mu[-3, -3, 1, f(1, 3)]
    Ub, Db = mu[3, 3, 1, f(2, 3)], mu[3, 3, 1, f(-1, 3)]
    Hd, Hu = mu[1, 1, 2, f(-1, 2)], mu[1, 1, 2, f(1, 2)]

    def massless(rows, cols):
        """indices of cols with no mass term with any row at any order"""
        return [j for j, y in enumerate(cols)
                if all(R.coupling(k, [x, y], min_vevs=1, dmax=3)[0] in ("none", "dead")
                       for x in rows)]
    hu, hd = massless(Hd, Hu), massless(Hu, Hd)
    dl, ul = massless(Db, D), massless(Ub, U)
    assert (len(hu), len(hd), len(dl), len(ul)) == (2, 1, 2, 1)
    assert sorted(R.coupling(k, [Q, U[ul[0]], Hu[j]]) for j in hu) == [("pass", 9), ("pass", 20)]
    assert all(R.coupling(k, [Q, D[b], Hd[hd[0]]])[0] == "none" for b in dl)
    assert all(R.coupling(k, [Q, Q, Q, x])[0] in ("none", "dead") for x in Hd)
    assert R.singlets([((3, 3, 2), 3), ((1, 1, 2), 1)]) == 0
    assert R.singlets([((3, 3, 2), 1), ((-3, -3, 1), 1), ((1, 1, 2), 1)]) == 1
    assert min(R.coupling(k, [U[ul[0]], D[a], D[b]], dmax=30)[1]
               for a in dl for b in dl if a <= b) == 5
    assert R.singlets([((-3, -3, 1), 1), ((-3, -3, 1), 2)]) == 1


# A3^8 #9 (k_Y = 11/3, integer charges; R074 ranking): plane, shift, class (2, 4) embedding and Y
U9 = [0] * 6 + [3, 2, 1, 0, 0, 0, 2, 4, 2, 1, 2, 3, 1, 2, 3, 1, 2, 3]
W9 = [0] * 6 + [-2, 0, 2, 2, 4, 2, -2, -4, -2, 0, 0, 0, 2, 0, -2, 0, 0, 0]
A9 = (0, 0, 0, 2, 4, 1, 2, 0, 0, 2, 0, 2, 2, 1, 4, 0, 0, 0, 0, 0, 0, 0)
E9 = (R._v("0 5 0 1 0 0 0 0 0 0 0 0 0 0 -2 1 0 -30 1 0 -18 0".split()),
      R._v("0 0 0 0 0 0 0 0 0 0 0 0 1 0 1 -2 0 0 0 0 0 0".split()),
      R._v("0 -3 1 -1 -1 0 0 0 0 0 0 0 0 0 0 0 0 18 -1 0 12 0".split()))
Y9 = R._v("0 -8/3 0 -1/3 1/2 0 0 -3/2 0 0 0 1 1/3 0 0 0 0 16 -5/6 0 10 0".split())
S9 = [33, 108, 75, 109, 40, 22, 13, 47, 95, 71, 89, 25, 64, 4, 62, 105, 28]
N9 = [1, 4, 1, 1, 1, 1, 3, 3, 2, 1, 4, 1, 2, 3, 2, 1, 3]


def test_a3_8_9_kernel_one_vacuum_has_cubic_sources():
    """R079. A3^8 #9: three net families, k_Y = 11/3, no fractional charge, no massless state
    charged under the hidden SU(2)^2 (pure super-Yang-Mills). A 17-vev kernel-1 D-flat support
    leaves exactly SU(3) x SU(2) x U(1)_Y x SU(2)^2; its I^t are dead at every order, but six
    fields have rule-passing cubic sources psi.phi.phi (as in all 18 kernel-1 supports found)."""
    import strings4d.rigid_wl_three as T
    cm = V.CensusModel("A3^8", U9, W9, A9)
    M = cm.M
    assert not any(cm.L) and 2 * M.ip(Y9, Y9) == Fraction(11, 3)
    assert V.net_families(M, E9, Y9) == T.target(3, 1)
    assert not any(V.fractional(nm, y) for (nm, y) in V.multiplets(M, E9, Y9))
    cands = cm.singlets(E9, Y9)
    S = [cands[i] for i in S9]
    assert len(cands) == 117 and cm.conflict_free(S)
    assert T.stabiliser(M, E9, S) == (6, 2, 1, (2, 2, 2, 6))
    ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
    hid = [c for c in M.factors(ub) if E9[0] not in c and E9[2] not in c]
    assert [len(c) for c in hid] == [2, 2]
    assert not any(M.ip(q, r) for q in M.fields for c in hid for r in c)
    k = R.KernelOne(cm, R.all_vertices(cm), S, N9)
    src, gio = k.sources(dmax=5)
    assert gio == ("dead", None) and len(src) == 100
    assert sorted(v[1] for v in src.values() if v[0] == "pass")[:7] == [3] * 6 + [5]


def test_a_kernel_one_vacuum_with_no_source_at_any_order(model):
    """R078. CLEAN23: 7 conflict-free Y = 0 singlets with equal |vev|^2 (kernel vector 1,...,1),
    exactly D-flat, leaving exactly SM x SU(3)_h x SU(6)^2. Every source tower and every power
    I^t fails the rules at every order (congruence mod 6, or the exact D4 cone certificate). The
    7-vev vacuum of R074 is not of this kind (it has rule-passing sources from degree 5). The top
    Yukawa of CLEAN23 appears at degree 5."""
    import strings4d.rigid_wl_three as T
    cm, verts, _ = model
    cands = cm.singlets(R.E23, R.Y23)
    S = [cands[i] for i in R.CLEAN23]
    assert cm.conflict_free(S) and len(V.kernel(S)) == 1
    assert all(sum(s[j] for s in S) == 0 for j in range(22))
    assert T.stabiliser(cm.M, R.E23, S) == (6, 2, 1, (2, 6, 6, 30, 30))
    assert R.all_order_dead(R.vacuum(cm, verts, extra=False, idx=R.CLEAN23, n0=[1] * 7))
    assert not R.all_order_dead(R.vacuum(cm, verts, extra=False))
    k = R.vacuum(cm, verts, idx=R.CLEAN23, n0=[1] * 7)
    mu = R.multiplets(cm, S)
    f = Fraction
    Q = mu[3, 3, 2, f(1, 6)][0]
    tops = [R.coupling(k, [Q, u, h], dmax=30) for u in mu[-3, -3, 1, f(-2, 3)]
            for h in mu[1, 1, 2, f(1, 2)]]
    assert min(r[1] for r in tops if r[0] == "pass") == 5


@pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow (about 1 h)")
def test_exactly_68_kernel_one_vacua_have_no_source_at_any_order(model):
    """R078 (slow): all positive 7-circuits of the 45 Y = 0 singlets (138812; 88988 conflict-free);
    lowest rule-passing degree <= 6 for all but 1892; of those, exactly 68 are dead at every
    order (all_order_dead), the others have rule-passing sources at degrees 7 to 14."""
    cm, verts, _ = model
    cands = cm.singlets(R.E23, R.Y23)
    circ = R.positive_circuits(cands)
    assert len(circ) == 138812
    circ = [c for c in circ if cm.conflict_free([cands[i] for i in c])]
    assert len(circ) == 88988
    res = R.scan_circuits(cm, verts, cands, circ, dlow=6)
    assert Counter(r[2] for r in res) == {3: 72256, 5: 14840, None: 1892}
    clean = [r for r in res if r[2] is None and R.all_order_dead(
        R.KernelOne(cm, verts, [cands[i] for i in r[0]], r[1]))]
    assert len(clean) == 68 and tuple(R.CLEAN23) in [r[0] for r in clean]
