"""Three-family Wilson-line models: hypercharges and a Standard-Model vacuum.

Note: notes/rigid-wl-three.md.

opus-5.5-high (subagent), 2026-12-15. Exact arithmetic (fractions) except the float LPs used to
*find* supports; every support used below is re-checked exactly.

The model: the A8^3 Wilson-line background with I roots A8 A5 A3 A2 A1 A1 and the central shift
_A (no anomalous U(1)), 658 massless fields. Colour is an A2 inside the A8 = SU(9) factor, weak is
one of the A1 = SU(2) factors (embedding (0, 4) of strings4d.rigid_wl_three.Model.embeddings).

1. Multiplets: under SU(3) x SU(2) the net chiral content of the 5 regular embeddings (up to the
   Weyl group) has exactly 3 family-type (3, 2)s.
2. The exact face-by-face hypercharge search (Y in the dominant chamber of H, at most 2 free H
   directions) gives 4 hypercharge points for embedding (0, 4); one has k_Y = 2 Y.Y = 5/3.
3. For that Y the net chiral content is exactly 3 Standard-Model families (weights, exact).
4. 217 SM-singlet weights have Y = 0; they leave exactly SU(3) x SU(2) x U(1)_Y x SU(3)_hidden.
   A conflict-free (no two vevs of one field differ by a root) support of them is D-flat with
   exact positive weights (no FI term) and leaves exactly SU(3) x SU(2) x U(1)_Y x SU(3)_hidden.
"""

import functools
from collections import Counter
from fractions import Fraction as Fr

import pytest

import strings4d.rigid_wilson_lines as W
import strings4d.rigid_wl_three as T

_U = (0,) * 19 + (-1, -1, -1, 0, 1)
_W = (0,) * 8 + tuple(Fr(x) for x in ("2/3", "1/3", "0", "-1/3", "-2/3", "-1", "-4/3", "-2/3",
                                       "-2/3", "-1/3", "0", "1/3", "2/3", "1", "1/3", "-1/3"))
_A = (0, 0, 0, 2, 0, 0, 2, 4, 0, 0, 2, 5, 4, 0, 5, 0, 0, 0, 0, 0, 0, 0)


def _fr(x):
    import sympy as sp

    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


@functools.cache
def _model():
    m = W.model("A8^3", _U, _W)
    _, g1 = W.invariant_data(m)
    gi = g1.inv()
    roots = W.root_charges("A8^3", m).tolist()
    fields = W.fields(m, _A)
    assert max(fields.values()) == 1
    qs = [tuple(_fr(x) for x in q) for q, _, _ in fields]
    twist = {tuple(_fr(x) for x in q): t for q, t, _ in fields}
    hmom = {tuple(_fr(x) for x in q): tuple(_fr(x) for x in r) for q, _, r in fields}
    model = T.Model([[_fr(gi[i, j]) for j in range(22)] for i in range(22)],
                    [[_fr(x) for x in r] for r in roots], qs)
    return m, model, twist, hmom


@functools.cache
def _frame():
    _, M, _, _ = _model()
    _, embs = M.embeddings()
    e = embs[0, 4]
    return M, e, T.Frame(M, e)


def _family_type(M, e):
    _, its = T.items(M, e)
    col = Counter()
    for rho, _, m in its:
        if rho[:2] != (0, 0):
            col[rho] += m
    n = col.get((1, 0, 1), 0)
    return n if dict(col) == {(1, 0, 1): n, (1, 0, 0): -2 * n} else None


def test_model_has_no_anomalous_u1_and_five_three_family_embeddings():
    m, M, _, _ = _model()
    assert W.dynkin("A8^3", m) == ["A8", "A5", "A3", "A2", "A1", "A1"]
    assert len(M.fields) == 658
    assert all(sum(q[i] for q in M.fields) == 0 for i in range(22))      # L = 0: no FI term
    chains, embs = M.embeddings()
    assert [len(c) for c in chains] == [8, 5, 3, 2, 1, 1]
    three = sorted(k for k, e in embs.items() if _family_type(M, e) in (3, -3))
    assert three == [(0, 4), (0, 5), (1, 1), (1, 4), (1, 5)]


def _hypercharges(max_free):
    M, e, F = _frame()
    import itertools

    tgt = T.target(3, 1)
    out = {}
    for k in range(max_free + 1):
        for free in itertools.combinations(range(F.ns), k):
            coords, its, ineq = F.items(free)
            sols, _ = T.hypercharges(its, tgt, len(coords), ineq=ineq)
            for S in T.maximal(sols):
                assert S.dim == 0
                out[free] = F.y(coords, S.point())
    return out


def _net_sm(M, e, y):
    raw = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, y)) for q in M.fields)
    net = {k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw}
    return {k: v for k, v in net.items() if v > 0}


_FAMILY = {(1, 0, 1, Fr(1, 6)), (1, 0, -1, Fr(1, 6)), (-1, 1, 1, Fr(1, 6)), (-1, 1, -1, Fr(1, 6)),
           (0, -1, 1, Fr(1, 6)), (0, -1, -1, Fr(1, 6)), (0, 1, 0, Fr(-2, 3)), (1, -1, 0, Fr(-2, 3)),
           (-1, 0, 0, Fr(-2, 3)), (0, 1, 0, Fr(1, 3)), (1, -1, 0, Fr(1, 3)), (-1, 0, 0, Fr(1, 3)),
           (0, 0, 1, Fr(-1, 2)), (0, 0, -1, Fr(-1, 2)), (0, 0, 0, Fr(1))}


def test_exact_face_search_finds_a_k_y_five_thirds_hypercharge():
    M, e, F = _frame()
    ys = _hypercharges(2)
    assert sorted(ys) == [(4, 7), (4, 10), (4, 12), (6, 11)]
    for y in ys.values():
        assert _net_sm(M, e, y) == {k: 3 for k in _FAMILY}           # exactly three families
    ky = {free: 2 * M.ip(y, y) for free, y in ys.items()}
    assert ky[6, 11] == Fr(5, 3) and ky[4, 7] == Fr(11, 3)


@pytest.mark.parametrize("free", [(6, 11)])
def test_the_k_y_five_thirds_vacuum_is_d_flat_and_leaves_the_standard_model(free):
    M, e, F = _frame()
    _, _, twist, hmom = _model()
    y = _hypercharges(2)[free]
    singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
    cands = [q for q in singlets if M.ip(q, y) == 0]
    assert len(cands) == 217
    # SU(3) colour (6 roots), SU(2) weak, one U(1) (= Y), hidden SU(3): (colour, weak, U(1)s, sizes)
    assert T.stabiliser(M, e, cands) == (6, 2, 1, (2, 6, 6))
    S = [singlets[i] for i in _SUPPORT]
    assert all(q in cands for q in S)
    # exact D-flatness with the exact positive weights (no Fayet-Iliopoulos term)
    assert all(w > 0 for w in _WEIGHTS)
    for j in range(22):
        assert sum(w * M.gvec(c)[j] for w, c in zip(_WEIGHTS, S, strict=True)) == 0
    # no two vevs of one field differ by a root: the off-diagonal D-terms vanish too
    roots = set(M.roots)
    for i, a in enumerate(S):
        for b in S[i + 1:]:
            same = twist[a] == twist[b] and hmom[a] == hmom[b]
            assert not (same and tuple(x - z for x, z in zip(a, b, strict=True)) in roots)
    assert T.stabiliser(M, e, S) == (6, 2, 1, (2, 6, 6))
    assert all(M.ip(y, c) == 0 for c in S)


# The support (positions in the sorted SM-singlet weights) and its exact D-flat weights |vev|^2,
# from agents/opus-5.5-high/rigid/wl/three/hl_greedy.py and hl_verify.py. It has no pair of vevs
# forming a cubic source with any field (twist, H-momentum and astra's block rule).
_SUPPORT = (362, 153, 27, 182, 347, 47, 37, 69, 307, 154, 220, 295, 8, 66, 249, 267, 254, 329)
_WEIGHTS = (9, 6, 1, 2, 1, 2, 1, 2, 2, 4, 2, 4, 9, 2, 4, 4, 4, 1)


def test_the_support_has_no_cubic_superpotential_source():
    """Charge test at cubic order: a term psi.phi_i.phi_j (or phi.phi.phi) needs gauge invariance,
    twists adding to 0 mod 6 and H-momenta adding to (1, 1, 1); astra's block rule (factor_allowed)
    also asks for right-momentum conservation via picture changes. No term passes all of them.
    The rule holds on this lattice: the right lattice N = A2 + D4 and theta are the same for every
    Wilson-line background, and the phase-frame vertices match the 658 fields one to one."""
    import sympy as sp

    from strings4d.class_v_sources import factor_allowed
    from strings4d.niemeier_a5d4_cubic import PhaseVertices

    m, M, twist, hmom = _model()
    _, e, _ = _frame()
    b1, _ = W.invariant_data(m)
    left = b1[:, :24]
    ph = PhaseVertices(m, sp.Matrix([_A]) * left / 6)
    vert = {}
    for k in range(1, 6):
        for v in ph.matter_vertices(k):
            vert[tuple(_fr(x) for x in sp.Matrix([v.left]) * m.form[:24, :24] * left.T)] = v
    assert set(vert) == set(M.fields)
    singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
    S = [singlets[i] for i in _SUPPORT]
    fields = set(M.fields)
    gauge = 0
    for i, a in enumerate(S):
        for b in S[i:]:
            q = tuple(-(x + z) for x, z in zip(a, b, strict=True))
            if q not in fields:
                continue
            gauge += 1
            term = [q, a, b]
            passes = (sum(twist[x] for x in term) % 6 == 0
                      and tuple(map(sum, zip(*(hmom[x] for x in term), strict=True))) == (1, 1, 1)
                      and factor_allowed([vert[x] for x in term]))
            assert not passes
    assert gauge > 0             # gauge-invariant cubics exist; every one is forbidden


# Model 13 of the survey: the A8^3 background with I roots A8 A5 A5 and an anomalous U(1).
# Colour is an A2 of one A5 = SU(6), weak an A1 of the other (embedding (1, 2)). The hypercharge
# (coordinates as used by T.Model.ip) and the 18-vev support with its exact weights come from
# agents/opus-5.5-high/rigid/wl/three/pipeline.py (faces with <= 2 free H roots), g13.py and v13.py.
_U13 = (1,) + (0,) * 22 + (1,)
_W13 = (0, 1) + (0,) * 20 + (1, 0)
_A13 = (0, 0, 0, 3, 0, 3, 0, 3, 0, 3, 2, 4, 0, 2, 1, 1, 0, 0, 1, 0, 3, 0)
_Y13 = tuple(Fr(x) for x in ("2/3", "0", "0", "0", "0", "0", "0", "0", "0", "0", "1", "0", "-1",
                             "1/2", "0", "-3/2", "-1", "-6", "0", "-1/3", "1/2", "-2/3"))
_SUPPORT13 = (157, 354, 23, 278, 28, 379, 12, 228, 192, 65, 220, 339, 6, 97, 267, 256, 159, 247)
_WEIGHTS13 = (228, 72, 72, 108, 60, 60, 108, 132, 72, 168, 300, 168, 60, 132, 108, 72, 180, 168)


def test_model_13_k_y_seventeen_thirds_vacuum_cancels_the_fi_term_and_leaves_the_standard_model():
    """Exact: 3 families for Y (k_Y = 17/3); the 18 Y-neutral SM-singlet vevs cancel the FI term
    (sum |vev|^2 q = -L, the anomalous direction, with the unique positive weights up to scale),
    are conflict-free, and leave exactly SU(3) x SU(2) x U(1)_Y (no hidden group). No pair of
    them meets any field in a gauge-invariant cubic that passes the twist and H-momentum rules."""
    m = W.model("A8^3", _U13, _W13)
    assert W.dynkin("A8^3", m) == ["A8", "A5", "A5"]
    _, g1 = W.invariant_data(m)
    gi = g1.inv()
    fields = W.fields(m, _A13)
    assert max(fields.values()) == 1
    qs = [tuple(_fr(x) for x in q) for q, _, _ in fields]
    twist = {tuple(_fr(x) for x in q): t for q, t, _ in fields}
    hmom = {tuple(_fr(x) for x in q): tuple(_fr(x) for x in r) for q, _, r in fields}
    M = T.Model([[_fr(gi[i, j]) for j in range(22)] for i in range(22)],
                [[_fr(x) for x in r] for r in W.root_charges("A8^3", m).tolist()], qs)
    assert len(M.fields) == 552
    L = tuple(sum(q[i] for q in M.fields) for i in range(22))
    assert any(L)                                                      # anomalous U(1)
    _, embs = M.embeddings()
    e = embs[1, 2]
    y = _Y13
    assert all(M.ip(y, v) == 0 for v in e)
    assert 2 * M.ip(y, y) == Fr(17, 3)
    # exactly three families, with the two colour simple roots in the other order (3 <-> 3bar is
    # a relabelling of SU(3) by its outer automorphism)
    assert _net_sm(M, e, y) == {(b, a, t, z): 3 for a, b, t, z in _FAMILY}
    singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
    S = [singlets[i] for i in _SUPPORT13]
    assert all(M.ip(y, c) == 0 for c in S)
    for j in range(22):                                                # FI term cancelled exactly
        assert sum(w * M.gvec(c)[j] for w, c in zip(_WEIGHTS13, S, strict=True)) == -M.gvec(L)[j]
    roots = set(M.roots)
    for i, a in enumerate(S):
        for b in S[i + 1:]:
            same = twist[a] == twist[b] and hmom[a] == hmom[b]
            assert not (same and tuple(x - z for x, z in zip(a, b, strict=True)) in roots)
    assert T.stabiliser(M, e, S) == (6, 2, 1, (2, 6))     # exactly SU(3) x SU(2) x U(1)
    fset = set(M.fields)
    for i, a in enumerate(S):
        for b in S[i:]:
            q = tuple(-(x + z) for x, z in zip(a, b, strict=True))
            if q in fset:
                term = [q, a, b]
                assert not (sum(twist[x] for x in term) % 6 == 0 and tuple(
                    map(sum, zip(*(hmom[x] for x in term), strict=True))) == (1, 1, 1))
