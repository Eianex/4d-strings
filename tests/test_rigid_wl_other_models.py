"""The other three-family Wilson-line models: a better A8 A5 A5 vacuum and an exact SU(5) wall.

Note: notes/rigid-wl-other-models.md. Scratch scripts: agents/opus-5.5-high/rigid/wl/three/
(other.py, other_vac.py, obst12.py).

opus-5.5-high (subagent), 2026-12-15. Exact arithmetic (fractions). Float LPs only *find* the
supports and the Farkas vector; everything asserted below is re-checked exactly.

1. Model 14 (A8 A5 A5, anomalous U(1)), embedding (1, 2), face (9, 12): a hypercharge with
   k_Y = 17/3 and exactly 3 families. An 18-vev, conflict-free support of Y-neutral SM singlets
   cancels the FI term with unique positive weights (no flat direction left). It leaves exactly
   SU(3) x SU(2) x U(1)_Y, with no hidden group. Every massless state has an integer electric
   charge (colour singlets) or a charge in Z/3 tied to colour triality. No psi.phi.phi term
   passes the twist and H-momentum rules, and there is no gauge-invariant psi.phi^3 at all:
   the first possible source is at degree 5. This beats model 13's vacuum (same k_Y and group,
   first source at degree 4).
2. Model 10 (A7 A6 A3 A2), colour and weak in SU(7) (its only three-family embedding): the
   Y-independent wall is exact. A Farkas vector h proves that every D-flat configuration of
   SU(3) x SU(2) singlets (for any hypercharge) has zero vevs off a set that leaves SU(5) unbroken.
"""

import functools
from collections import Counter
from fractions import Fraction as Fr

import strings4d.rigid_wilson_lines as W
import strings4d.rigid_wl_three as T


def _fr(x):
    import sympy as sp

    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


def _frs(xs):
    return tuple(Fr(x) for x in xs)


@functools.cache
def _build(u, w, a):
    m = W.model("A8^3", u, w)
    _, g1 = W.invariant_data(m)
    gi = g1.inv()
    fields = W.fields(m, a)
    assert max(fields.values()) == 1
    qs = [tuple(_fr(x) for x in q) for q, _, _ in fields]
    twist = {tuple(_fr(x) for x in q): t for q, t, _ in fields}
    hmom = {tuple(_fr(x) for x in q): tuple(_fr(x) for x in r) for q, _, r in fields}
    M = T.Model([[_fr(gi[i, j]) for j in range(22)] for i in range(22)],
                [[_fr(x) for x in r] for r in W.root_charges("A8^3", m).tolist()], qs)
    return m, M, twist, hmom


def _net_sm(M, e, y):
    raw = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, y)) for q in M.fields)
    net = {k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw}
    return {k: v for k, v in net.items() if v > 0}


_FAMILY = {(1, 0, 1, Fr(1, 6)), (1, 0, -1, Fr(1, 6)), (-1, 1, 1, Fr(1, 6)), (-1, 1, -1, Fr(1, 6)),
           (0, -1, 1, Fr(1, 6)), (0, -1, -1, Fr(1, 6)), (0, 1, 0, Fr(-2, 3)), (1, -1, 0, Fr(-2, 3)),
           (-1, 0, 0, Fr(-2, 3)), (0, 1, 0, Fr(1, 3)), (1, -1, 0, Fr(1, 3)), (-1, 0, 0, Fr(1, 3)),
           (0, 0, 1, Fr(-1, 2)), (0, 0, -1, Fr(-1, 2)), (0, 0, 0, Fr(1))}
_MIRROR = {(b, a, t, z) for a, b, t, z in _FAMILY}   # 3 <-> 3bar relabelling of SU(3)


def _integer_charges(M, e, y):
    """Q = T3 + Y: 3Q is an integer and 3Q + eps (a - b) = 0 mod 3 for one sign eps, for every
    massless weight (a, b its colour Dynkin labels): integer charges for colour singlets, and the
    quark-like Z/3 tied to triality otherwise."""
    for eps in (1, -1):
        ok = True
        for q in M.fields:
            a, b, c = (Fr(M.ip(q, v)) for v in e)
            x = 3 * (c / 2 + Fr(M.ip(q, y))) + eps * (a - b)
            if x.denominator != 1 or x.numerator % 3:
                ok = False
                break
        if ok:
            return True
    return False


# Model 14: background A8^3 with Wilson-line data (u, w), I roots A8 A5 A5, central shift _A14.
_U14 = (1,) + (0,) * 22 + (1,)
_W14 = (0, 1) + (0,) * 20 + (1, 0)
_A14 = (0, 0, 0, 3, 0, 3, 0, 3, 0, 3, 2, 4, 0, 2, 1, 5, 0, 0, 2, 0, 3, 0)
_Y14 = _frs(("2/3", "0", "1", "0", "0", "0", "0", "0", "0", "0", "1", "0", "-1", "1/2", "0",
             "3/2", "0", "6", "0", "-1/3", "3/2", "-2/3"))
# positions in the sorted SM-singlet weights, and |vev|^2 (other_vac.py, log other_vac_14_all.log)
_S14 = (365, 194, 146, 373, 261, 381, 173, 62, 110, 50, 175, 245, 44, 9, 120, 117, 297, 223)
_W14V = (54, 108, 54, 36, 126, 54, 36, 54, 54, 108, 36, 90, 90, 54, 90, 18, 54, 144)


def test_model_14_k_y_seventeen_thirds_vacuum_has_no_hidden_group_and_no_source_below_degree_5():
    m, M, twist, hmom = _build(_U14, _W14, _A14)
    assert W.dynkin("A8^3", m) == ["A8", "A5", "A5"]
    assert len(M.fields) == 616
    L = tuple(sum(q[i] for q in M.fields) for i in range(22))
    assert any(L)                                                     # anomalous U(1): FI term
    _, embs = M.embeddings()
    e = embs[1, 2]
    y = _Y14
    assert all(M.ip(y, v) == 0 for v in e)
    assert 2 * M.ip(y, y) == Fr(17, 3)                                 # sin^2 theta_W = 3/20
    net = _net_sm(M, e, y)
    assert net in ({k: 3 for k in _FAMILY}, {k: 3 for k in _MIRROR})   # exactly three families
    assert _integer_charges(M, e, y)
    singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
    S = [singlets[i] for i in _S14]
    assert len(set(S)) == 18 and all(M.ip(y, c) == 0 for c in S)
    # the FI term is cancelled exactly, sum |vev|^2 q = -L, and the weights are unique (kernel 0)
    for j in range(22):
        assert sum(w * M.gvec(c)[j] for w, c in zip(_W14V, S, strict=True)) == -M.gvec(L)[j]
    assert T.rank([M.gvec(c) for c in S], 22) == 18
    roots = set(M.roots)
    for i, a in enumerate(S):                                         # conflict-free
        for b in S[i + 1:]:
            same = twist[a] == twist[b] and hmom[a] == hmom[b]
            assert not (same and tuple(x - z for x, z in zip(a, b, strict=True)) in roots)
    assert T.stabiliser(M, e, S) == (6, 2, 1, (2, 6))      # exactly SU(3) x SU(2) x U(1)_Y
    # cubic: every gauge-invariant psi.phi.phi fails the twist or H-momentum rule
    fset = set(M.fields)
    gauge3 = 0
    for i, a in enumerate(S):
        for b in S[i:]:
            q = tuple(-(x + z) for x, z in zip(a, b, strict=True))
            if q in fset:
                gauge3 += 1
                term = [q, a, b]
                assert not (sum(twist[x] for x in term) % 6 == 0 and tuple(
                    map(sum, zip(*(hmom[x] for x in term), strict=True))) == (1, 1, 1))
    assert gauge3 > 0
    # quartic: no field psi (and no vev) is gauge-invariant with three vevs at all
    n = len(S)
    for i in range(n):
        for j in range(i, n):
            for k in range(j, n):
                q = tuple(-(x + z + t) for x, z, t in zip(S[i], S[j], S[k], strict=True))
                assert q not in fset
    # the 18 vev charges are linearly independent (rank 18 above), so no monomial of vevs alone
    # is gauge invariant at any degree


# Model 10: I roots A7 A6 A3 A2; its only three-family embedding puts colour and weak in SU(7).
_U10 = (1,) + (0,) * 22 + (1,)
_W10 = _frs(("-8/9", "-7/9", "-2/3", "-5/9", "-4/9", "-1/3", "-2/9", "-1/9", "1/9", "-7/9",
             "-2/3", "-5/9", "-4/9", "-1/3", "-2/9", "-1/9", "-5/9", "-10/9", "-2/3", "-11/9",
             "-7/9", "-1/3", "1/9", "-4/9"))
_A10 = (0, 0, 3, 0, 3, 0, 0, 0, 0, 0, 1, 1, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0)


def test_model_10_su5_wall_is_exact_and_independent_of_the_hypercharge():
    m, M, _, _ = _build(_U10, _W10, _A10)
    assert W.dynkin("A8^3", m) == ["A7", "A6", "A3", "A2"]
    L = tuple(sum(q[i] for q in M.fields) for i in range(22))
    assert any(L)
    _, embs = M.embeddings()
    e = embs[1, 1]
    S = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
    ok, alive, h = T.d_flat_support(M, S, L)
    assert ok and h is not None
    forced = [c for c in S if c not in set(alive)]
    assert forced
    # Farkas: <h, c> >= 0 on every singlet, > 0 on the forced ones, and <h, L> = 0. From
    # sum_c |vev_c|^2 c = -L: sum_forced |vev_c|^2 <h, c> = -<h, L> = 0, so the forced vevs vanish.
    vals = {c: M.ip(h, c) for c in S}
    assert all(v >= 0 for v in vals.values())
    assert all(vals[c] > 0 for c in forced) and all(vals[c] == 0 for c in alive)
    assert M.ip(h, L) == 0
    # the singlets left can only break down to SU(5) (20 roots) containing colour and weak
    cf, wf, _, _ = T.stabiliser(M, e, alive)
    assert cf == 20 and wf == 20
    # every singlet together leaves only SU(3) x SU(2): the SU(5) comes from the D-terms (wall B
    # type). For any Y the Y-neutral singlets are a subset of S, so every vacuum keeps SU(5)
    assert T.stabiliser(M, e, S)[0] == 6
