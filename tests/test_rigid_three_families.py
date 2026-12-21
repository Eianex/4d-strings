"""Can a class-VII vacuum of the rigid A8^3 Z6-II model realise three families?
(notes/rigid-three-families.md)

opus-5.5-high, 2026-12-15. Exact arithmetic unless a test says otherwise.

1. The "3 = 1 + 2" embedding (colour a triplet of SU(7), weak SU(2) = diag(root SU(2) of an SU(6),
   SU(2) factor)) cannot be realised by any D-flat vacuum that cancels the Fayet-Iliopoulos term:
   a vev invariant under SU(3)_C only uses weights with zero colour weight, and an exact Farkas
   certificate shows that -L is not in their cone. This holds for every regular SU(3) in SU(7),
   whatever the weak SU(2), the hypercharge or the vevs. A float LP scan over all 628 three-family
   embeddings of class VII gives the same for all 372 whose colour touches SU(7); 192 pass.
2. An explicit D-flat, FI-cancelling vacuum with exactly three Standard-Model families: colour in
   SU(6)_1, weak SU(2) = SU(2) x 1_3 inside SU(7) (7 = (2, 3_F) + 1). Six vevs, invariant under
   SU(3)_C x SU(2)_L. Unbroken group SU(6) x SU(6) x Sp(6) x SU(2)^2 (rank 15, dim 97, no U(1)),
   net chiral content three bifundamentals; with Y (|Y|^2 = 11/6, |T3|^2 = 3/2, k_2 = 3) the net
   content under SU(3) x SU(2) x U(1)_Y is exactly 3 x (Q + u^c + d^c + L + e^c), and
   sin^2(theta_W) = 9/20 at the string scale. It is NOT a Standard-Model vacuum: SU(6)_1 and Sp(6)
   are unbroken, and two cubic F-term sources S phi phi pass the charge rules and astra's block
   rule, so it is not F-flat either.
"""

import functools
import itertools
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_family_number as tf  # noqa: E402

_A = tf._A_VII


def _v(s):
    return tuple(F(x) for x in s.split())


# Roots used to place SU(3)_C and SU(2)_L (charge coordinates of the invariant basis).
_SU7_A1 = _v("0 0 2 0 -1 1 1 -1 0 0 0 0 0 0 0 0 1 12 -12 0 15 0")
_SU7_A2 = _v("0 0 0 0 0 0 -1 1 1 -1 0 0 0 0 0 0 0 0 0 0 0 0")
_SU7_A3 = _v("0 0 0 0 0 0 0 0 -1 2 0 0 0 0 0 0 0 0 0 0 0 0")
_SU7_A5 = _v("0 0 0 0 0 1 -1 -1 1 0 0 0 0 0 0 0 0 0 0 0 0 0")
_SU6_A1 = _v("1 -1 0 0 0 0 0 0 0 0 0 0 0 0 0 -4 1 30 -26 0 21 0")
_SU6_A2 = _v("-2 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1")
_WEAK = (_SU7_A1, _SU7_A3, _SU7_A5)  # three orthogonal simple roots of SU(7): T3 = sum / 2
_COLOUR = (_SU6_A1, _SU6_A2)

# Farkas certificate for colour = the SU(3) of the SU(7) roots _SU7_A1, _SU7_A2 (dual vector y,
# pairing <q, y> = q.gi.y): <q, y> >= 0 on every weight with zero colour weight, <L, y> = 1.
_FARKAS = tuple(F(x) for x in (
    "0 0 -1/144 0 1/144 -1/144 1/144 -1/144 1/144 -1/144 0 0 0 0 0 -1/18 1/72 11/24 -29/72 0 1/4 0"
).split())

# The vacuum: (|vev|^2 weight w, component charges of one SU(3)_C x SU(2)_L-invariant vector).
_VACUUM = (
    (84, ("0 0 -1/6 0 -1/2 0 0 0 0 0 -1 0 0 0 0 2 -7/6 -88/3 82/3 0 -119/6 0",)),  # 7, g^1
    (84, ("0 0 5/6 0 1/2 0 0 0 0 0 -1 0 0 0 0 -4 5/6 92/3 -80/3 0 91/6 0",)),  # 7bar, g^1
    (96, ("0 0 -1/3 0 1 0 -1 0 1 0 0 0 0 0 0 2 -1/3 -32/3 26/3 0 -17/3 0",  # 21, g^2
          "0 0 5/3 0 0 0 1 0 0 0 0 0 0 0 0 2 2/3 4/3 -10/3 0 28/3 0")),
    (48, ("0 0 -1/3 0 1 0 0 0 -1 0 0 0 0 0 0 2 -1/3 -32/3 26/3 0 -17/3 0",)),  # 21, g^2
    (108, ("0 0 -1/2 0 1/2 0 0 0 0 0 1 0 0 0 0 2 1/2 0 -2 0 15/2 0",)),  # 7, g^3
    (60, ("0 0 -1/2 0 -3/2 0 0 0 0 0 1 0 0 0 0 -2 -1/2 0 2 0 -15/2 0",)),  # 7bar, g^3
)
_Y = _v("0 1/6 -1 0 0 0 0 0 0 0 0 0 0 1 0 1/3 -1/3 -8 23/3 1/2 -5 -2/3")


# ------------------------------------------------------------------ model data
@functools.lru_cache(maxsize=1)
def _data():
    """States {q: (twist, r)}, inverse Gram, L = sum of charges, positive roots, chains."""
    from strings4d.z6ii_flat import left_handed_with_r

    lh = left_handed_with_r({k: tf._sector(_A, k) for k in (1, 2, 3)})
    states = {}
    for (q, t, r), n in lh.items():
        key = tuple(F(int(x.p), int(x.q)) for x in q)
        assert n == 1 and key not in states
        states[key] = (int(t), tuple(F(int(x.p), int(x.q)) for x in r))
    _, gi, pos = tf._model()
    L = tuple(sum(q[i] for q in states) for i in range(22))
    return states, gi, L, pos, tf._chains()


def _ip(x, y):
    return tf._ip(x, y, _data()[1])


def _add(x, y, s=1):
    return tuple(a + s * b for a, b in zip(x, y, strict=True))


@functools.lru_cache(maxsize=1)
def _root_index():
    """root charge -> (factor, i, j) with root = e_i - e_j in the chain order of the factor."""
    chains = _data()[4]
    out = {}
    for f, ch in enumerate(chains):
        n = len(ch) + 1
        for i in range(n):
            for j in range(i + 1, n):
                r = tuple(sum(ch[k][x] for k in range(i, j)) for x in range(22))
                out[r] = (f, i, j)
                out[tuple(-x for x in r)] = (f, j, i)
    return out


@functools.cache
def _occ(q):
    return [_occupation(p) for p in tf._labels(q)]


def _occupation(part):
    for n1 in (0, 1):
        n = [n1]
        for x in part:
            n.append(n[-1] - x)
        if all(x in (0, 1) for x in n):
            return n
    raise ValueError(part)


def _E(root, vec):
    """E_root acting on {q: c} (fermionic Fock signs; minuscule factors)."""
    states = _data()[0]
    f, i, j = _root_index()[root]
    out = Counter()
    for q, c in vec.items():
        q2 = _add(q, root)
        if q2 not in states or states[q2] != states[q]:
            continue
        n = _occ(q)[f]
        assert n[j] == 1 and n[i] == 0
        out[q2] += c * (-1) ** sum(n[min(i, j) + 1:max(i, j)])
    return {q: c for q, c in out.items() if c}


def _nullspace(rows, n):
    import sympy as sp

    if not rows:
        return [[F(int(i == j)) for j in range(n)] for i in range(n)]
    ns = sp.Matrix(rows).nullspace()
    return [[F(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in v] for v in ns]


def _invariant(charges):
    """The SU(3)_C x SU(2)_L-invariant vector on the given weight space (must be unique)."""
    qs = [_v(s) for s in charges]
    ops = [[r] for c in _COLOUR for r in (c, tuple(-x for x in c))] + [
        list(_WEAK), [tuple(-x for x in r) for r in _WEAK]]
    rows = {}
    for op in ops:
        for a, q in enumerate(qs):
            for r in op:
                for q2, c in _E(r, {q: F(1)}).items():
                    rows.setdefault((tuple(map(tuple, op)), q2), [F(0)] * len(qs))[a] += c
    (v,) = _nullspace(list(rows.values()), len(qs))
    return dict(zip(qs, v, strict=True))


@functools.lru_cache(maxsize=1)
def _vevs():
    return [(F(w), _invariant(cs)) for w, cs in _VACUUM]


def _all_roots():
    pos = _data()[3]
    return pos + [tuple(-x for x in r) for r in pos]


# ------------------------------------------------------------------ tests
def test_no_fi_vacuum_keeps_a_colour_su3_inside_su7():
    """Exact Farkas certificate. A vev invariant under a regular SU(3) of SU(7) has components
    only on weights q with zero colour weight (all SU(7) irreps here are minuscule, so a zero
    colour weight is a colour singlet). Its Cartan D-term is sum |c_q|^2 q, and D-flatness with
    the FI term needs sum |c_q|^2 q = -L. The dual vector y below is >= 0 on all 318 such weights
    and <L, y> = 1, so sum |c|^2 <q, y> = -1 is impossible. The Weyl group of SU(7) permutes the
    states of every multiplet and fixes L, so the same holds for every regular SU(3) in SU(7):
    in particular for the "3 = 1 + 2" embedding (colour in SU(7), weak = diag(root SU(2) of
    SU(6), SU(2) factor)) of notes/rigid-family-number.md, whatever the weak SU(2), Y or vevs."""
    states, gi, L, pos, chains = _data()
    assert sum(1 for _ in states) == 444
    assert _root_index()[_SU7_A1][0] == _root_index()[_SU7_A2][0] == 0  # roots of SU(7)
    assert _ip(_SU7_A1, _SU7_A2) == -1
    neutral = [q for q in states if _ip(q, _SU7_A1) == 0 and _ip(q, _SU7_A2) == 0]
    assert len(neutral) == 318
    assert all(_ip(q, _FARKAS) >= 0 for q in neutral)
    assert _ip(L, _FARKAS) == 1
    # y = (a combination of the three U(1)s) - X/1008 with X = diag(4,4,4,-3,-3,-3,-3) of SU(7):
    # it pairs to zero with every root of the other factors
    assert all(_ip(r, _FARKAS) == 0 for c in chains[1:] for r in c)


def test_fi_cone_scan_of_the_three_family_embeddings():
    """Float LP (scipy HiGHS), status `numerical` for the infeasible cases. For each of the 628
    family-type embeddings with n = 3 (test_rigid_family_number), the weights neutral under the
    Cartan of SU(3) x SU(2) must have -L in their cone. All 372 whose colour SU(3) touches SU(7)
    fail (220 with colour only in SU(7), 152 with a diagonal colour; the exact certificate above
    covers the regular triplet). 192 of the 256 with colour in SU(6)_1, SU(6)_2 or both pass."""
    import numpy as np
    from scipy.optimize import linprog

    states, gi, L, _, _ = _data()
    f = tf._fields(_A)
    net = tf._net_irreps(f)
    occ = {q: [_occupation(p) for p in tf._labels(q)] for q in states}
    b = -np.array([float(x) for x in L])
    stats = Counter()
    for emb in tf._embeddings(net):
        n, ok = tf._family_number(net, emb)
        if not (ok and abs(n) == 3):
            continue
        W = [[w for c, k in rep for w in tf._irrep_weights(c, k)] for rep in emb]
        neutral = [q for q in states if all(
            sum(W[fct][i][j] for fct, o in enumerate(occ[q]) for i, x in enumerate(o) if x) == 0
            for j in range(3))]
        A = np.array([[float(x) for x in q] for q in neutral]).T
        res = linprog(np.zeros(len(neutral)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(neutral),
                      method="highs")
        colour = tuple(fct for fct, rep in enumerate(emb) if any(c != (0, 0) for c, _ in rep))
        stats[0 in colour, res.status == 0] += 1
    assert stats == {(True, False): 372, (False, True): 192, (False, False): 64}


def test_a_d_flat_vacuum_with_exactly_three_standard_model_families():
    """The six vevs are SU(3)_C x SU(2)_L-invariant vectors (each the unique one on its weight
    space). D-flatness, exactly: every root generator has <v_a|E|v_b> = 0 for all pairs of vevs
    (cross terms included: the two 21 vevs share a multiplet), and the Cartan part
    sum_f w_f sum_q |c_q|^2 q / |v_f|^2 = -L cancels the FI term. The hypercharge Y vanishes on
    every vev component and commutes with SU(3)_C and SU(2)_L. The net chiral content P - conj(P)
    under (colour weights, 2 T3, Y) is exactly three families Q + u^c + d^c + L + e^c, with the
    Y = 0 singlets (nu^c-like) dropped. |T3|^2 = 3/2 (k_2 = 3: SU(2)_L sits diagonally in three
    SU(2)s of SU(7)) and |Y|^2 = 11/6, the minimum over the hypercharges of this vacuum, so
    sin^2(theta_W) = 1/(1 + |Y|^2/|T3|^2) = 9/20 at the string scale."""
    states, gi, L, _, _ = _data()
    vevs = _vevs()
    for _, v in vevs:
        assert all(q in states for q in v) and len({states[q] for q in v}) == 1
    roots = _all_roots()
    for (_, va), (_, vb) in itertools.product(vevs, repeat=2):
        for r in roots:
            ev = _E(r, vb)
            assert not any(ev.get(q, 0) * c for q, c in va.items())
    cartan = [F(0)] * 22
    for w, v in vevs:
        norm = sum(c * c for c in v.values())
        for q, c in v.items():
            cartan = [x + w * c * c * y / norm for x, y in zip(cartan, q, strict=True)]
    assert tuple(cartan) == tuple(-x for x in L)
    # hypercharge
    assert all(_ip(q, _Y) == 0 for _, v in vevs for q in v)
    assert all(_ip(r, _Y) == 0 for r in _COLOUR + _WEAK)
    t3 = tuple(sum(r[i] for r in _WEAK) / 2 for i in range(22))
    assert _ip(t3, t3) == F(3, 2) and _ip(_Y, _Y) == F(11, 6)
    assert 1 / (1 + _ip(_Y, _Y) / _ip(t3, t3)) == F(9, 20)
    net = Counter()
    for q in states:
        for s in (1, -1):
            key = (s * _ip(q, _COLOUR[0]), s * _ip(q, _COLOUR[1]),
                   s * sum(_ip(q, r) for r in _WEAK), s * _ip(q, _Y))
            net[key] += s
    net = {k: n for k, n in net.items() if n and k != (0, 0, 0, 0)}
    family = Counter()
    for (c, k), y in (((((1, 0), 2), F(1, 6))), ((((0, 1), 1), F(-2, 3))),
                      ((((0, 1), 1), F(1, 3))), ((((0, 0), 2), F(-1, 2))),
                      ((((0, 0), 1), F(1)))):
        for a1, a2, t in tf._irrep_weights(c, k):
            family[(a1, a2, t, y)] += 1
            family[(-a1, -a2, -t, -y)] -= 1
    target = {k: 3 * n for k, n in family.items() if n}
    assert net in (target, {k: -n for k, n in target.items()})


def test_the_unbroken_group_is_su6_su6_sp6_su2_su2():
    """Complex stabiliser of phi = sum_f v_f (the six characters of the commutant torus on the
    vevs are independent, so the complexified torus rescales the D-flat vev to this point; for a
    D-flat point the compact stabiliser is a real form of it): dimension 97. The torus killing
    every vev component has dimension 15 and is maximal; the 82 roots split into connected
    systems of 30, 30, 18, 2, 2 roots: SU(6) x SU(6) x Sp(6) x SU(2) x SU(2), rank 15, no U(1).
    Sp(6) is the stabiliser in SU(6) of the 21 vev (a non-degenerate 2-form eps x S on
    C^2 x C^3); SU(2)_L x SO(3)_F sits inside it. The net chiral content is three bifundamentals
    of dimension 36, one for each pair of SU(6), SU(6), Sp(6). Colour lies in an SU(6) and SU(2)_L
    in Sp(6), so this is not the Standard Model: 33 gauge bosons beyond SU(3) x SU(2) x U(1) carry
    SM charge."""
    states, gi, L, _, chains = _data()
    vevs = _vevs()
    gens = []
    for r in _all_roots():
        gens.append(("E", r))
    for ch in chains:
        for a in ch:
            gens.append(("H", a))
    us = _nullspace([[sum(a[i] * gi[i][j] for i in range(22)) for j in range(22)]
                     for ch in chains for a in ch], 22)
    for u in us:
        gens.append(("U", tuple(u)))
    assert len(gens) == 130
    rows = {}
    for g, (kind, x) in enumerate(gens):
        for _, v in vevs:
            if kind == "E":
                out = _E(x, v)
            else:
                out = {q: c * _ip(q, x) for q, c in v.items() if _ip(q, x)}
            for q, c in out.items():
                rows.setdefault(q, [F(0)] * len(gens))[g] += c
    assert len(_nullspace(list(rows.values()), len(gens))) == 97
    comps = [q for _, v in vevs for q in v]
    torus = _nullspace([[sum(q[i] * gi[i][j] for i in range(22)) for j in range(22)]
                        for q in comps], 22)
    assert len(torus) == 15

    def wt(q):
        return tuple(_ip(q, h) for h in torus)

    zero = (F(0),) * 15
    unbroken = []
    for r in _all_roots():  # a root generator kills phi iff it kills every vev component
        if all(not _E(r, {q: F(1)}) for q in comps):
            unbroken.append(r)
    # the remaining unbroken roots are combinations of G-roots with equal torus weight
    rw = Counter(wt(r) for r in _all_roots())
    kept = Counter()
    for lam in rw:
        if lam == zero:
            continue
        cols = [r for r in _all_roots() if wt(r) == lam]
        eq = {}
        for a, r in enumerate(cols):
            for _, v in vevs:
                for q, c in _E(r, v).items():
                    eq.setdefault(q, [F(0)] * len(cols))[a] += c
        k = len(_nullspace(list(eq.values()), len(cols)))
        assert k <= 1
        if k:
            kept[lam] = 1
    assert sum(kept.values()) == 82 and 15 + 82 == 97
    assert all(wt(r) in kept for r in unbroken)
    ks = set(kept)
    parent = {x: x for x in ks}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for a in ks:
        for b in ks:
            s = tuple(x + y for x, y in zip(a, b, strict=True))
            if s in ks or s == zero:
                parent[find(a)] = find(b)
    comp = Counter(find(x) for x in ks)
    assert sorted(comp.values()) == [2, 2, 18, 30, 30]
    # net chiral content: orbits of the net torus weights under the unbroken roots
    P = Counter(wt(q) for q in states)
    S = {c: n - P.get(tuple(-x for x in c), 0) for c, n in P.items()}
    S = {c: n for c, n in S.items() if n > 0}
    assert sum(S.values()) == 108
    seen, orbits = set(), Counter()
    for c in S:
        if c in seen:
            continue
        orb, todo = {c}, [c]
        while todo:
            x = todo.pop()
            for r in ks:
                y = tuple(a + b for a, b in zip(x, r, strict=True))
                if y in S and y not in orb:
                    orb.add(y)
                    todo.append(y)
        seen |= orb
        acts = {comp_ for r in ks for comp_ in [find(r)]
                if any(tuple(a + b for a, b in zip(x, r, strict=True)) in orb for x in orb)}
        orbits[len(orb), tuple(sorted(comp[a] for a in acts))] += S[c]
    assert orbits == {(36, (18, 30)): 2, (36, (30, 30)): 1}


def test_two_cubic_f_term_sources_survive_the_block_rule():
    """F-flatness fails. The g^2 singlets S = -(q_2 + q_5) and S' = -(q_1 + q_6) (q_i: the vev
    weights of the 7 and 7bar of g^1 and g^3) are massless fields, and S phi_2 phi_5, S' phi_1
    phi_6 pass gauge invariance, twist 2 + 1 + 3 = 0 mod 6 and H-momentum (1, 1, 1). astra's
    factor_allowed (R033) lets both through, so F_S = lambda phi_2 phi_5 != 0 unless the
    coefficient vanishes. These are the lowest sources of the vacuum (charge test over all its
    SU(3) x SU(2)-invariant fields: degree 3 twice, then degree 6, which factor_allowed excludes;
    scratch run)."""
    import test_rigid_block_rules as br
    from strings4d.class_v_sources import factor_allowed

    states, *_ = _data()
    vevs = _vevs()
    q = [next(iter(v)) for _, v in vevs]
    verts = {}
    for (c, _, _), vs in br._vertices(tuple(_A)).items():
        verts[tuple(F(int(x.p), int(x.q)) for x in c)] = vs[0]
    for i, j in ((1, 4), (0, 5)):
        s = tuple(-x - y for x, y in zip(q[i], q[j], strict=True))
        assert s in states
        assert all(_ip(s, r) == 0 for ch in _data()[4] for r in ch)  # a non-abelian singlet
        (ts, rs), (ti, ri), (tj, rj) = states[s], states[q[i]], states[q[j]]
        assert (ts, ti, tj) == (2, 1, 3) and (ts + ti + tj) % 6 == 0
        assert tuple(a + b + c for a, b, c in zip(rs, ri, rj, strict=True)) == (1, 1, 1)
        assert factor_allowed([verts[s], verts[q[i]], verts[q[j]]])
