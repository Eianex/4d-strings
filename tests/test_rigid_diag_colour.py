"""Non-regular (diagonal) colour embeddings in the rigid A8^3 Z6-II models
(notes/rigid-diag-colour.md).

opus-5.5-high (subagent), 2026-12-15. Exact rational arithmetic unless a test says otherwise.

Every vacuum built so far had SU(3)_C as a triplet of ONE factor. Here colour is a diagonal
subgroup: SU(3) acting on two or more triplet blocks, in two factors (SU(7) x SU(6), SU(6) x SU(6))
or inside one factor (6 = 3 + 3 = 3 x C^2, or the product 6 = (3, 2)). The family number is the
index of notes/rigid-family-number.md, so it is computed from the net content alone; the levels are
k3 = number of triplet blocks and k2 = number of doublet blocks (4 per spin-1 block).

1. Class V: no massless field is charged under SU(7) and an SU(6) at the same time. A vev that is
   invariant under the diagonal SU(3) of SU(7) x SU(6) is then invariant under each SU(3) apart,
   so both colour SU(3)s survive in every vacuum: diagonal colour is dead in class V (for every
   colour representation, sextets included).
2. Class VI: the only link fields are (7, 6b_1), (7, 6b_2) and (6_1, 6_2). The stabiliser of a
   generic H-invariant point bounds the unbroken group of every vacuum that keeps
   H = SU(3)_C x SU(2)_L. It is exactly H for many diagonal embeddings (example: colour diagonal
   in SU(7) x SU(6)_2, three families), but it keeps extra coloured gauge bosons for others.
3. The product embedding 6 = (3, 2) has no hypercharge at all: the first Y-moments of the net
   chiral content cannot match those of n families for any Y in the commutant (vev independent).
4. An explicit exact D-flat vacuum of a three-family diagonal embedding, with its unbroken group
   and the exact (complete) hypercharge search on its torus: the SU(5) X, Y bosons survive.
5. A three-family hypercharge of a diagonal embedding (sin^2 theta_W = 6/13) exists, but a (3, 2)
   of generators kills every Y-neutral H-invariant vector: every vacuum keeping it has X, Y bosons.
"""

import functools
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_family_number as tf  # noqa: E402
import test_rigid_vi_three as v3  # noqa: E402

_A_VI = v3._A
_SHIFT = {"V": tf._A_V, "VI": _A_VI}
_nullspace, _rref, _neg, _add, _qg, _ip, _occ = (v3._nullspace, v3._rref, v3._neg, v3._add,
                                                 v3._qg, v3._ip, v3._occ)

# Embeddings in the format of test_rigid_family_number: one tuple of SU(3) x SU(2) pieces
# ((Dynkin labels of the SU(3) irrep), dim of the SU(2) irrep) per factor, in the order
# SU(7), SU(6)_1, SU(6)_2, SU(2)_a, SU(2)_b, SU(2)_c (indices along the Dynkin chain).
_1, _3, _3B = ((0, 0), 1), ((1, 0), 1), ((0, 1), 1)
_D = ((0, 0), 2)  # a weak doublet block


def _emb(**kw):
    return tuple(kw.get(f"f{f}", (_1,) * d) for f, d in enumerate(tf._DIMS))


def _pad(*pieces, n):
    dim = sum(len(tf._su3_weights(*c)) * k for c, k in pieces)
    return tuple(pieces) + (_1,) * (n - dim)


# Three families, colour diagonal in SU(7) x SU(6)_2 (k3 = 2), weak diagonal in SU(6)_1 x SU(6)_2
# (k2 = 2).
_E3 = _emb(f0=(_1,) * 4 + (_3B,), f1=(_1,) * 4 + (_D,), f2=(_1, _D, _3B))
# Three families, colour diagonal of two triplets of SU(7) and one of SU(6)_2 (k3 = 3).
_E3X = _emb(f0=_pad(_3B, _3B, n=7), f1=_pad(_D, n=6), f2=_pad(_3, n=6), f5=(_D,))
# Three families, colour = SU(3) x 1 of the product SU(3) x SU(2) in SU(6)_2 (6 = (3, 2)).
_EPROD = _emb(f1=_pad(_3B, n=6), f2=(((1, 0), 2),))


# ------------------------------------------------------------------ model data, any class
@functools.cache
def _states(cls):
    """{charge: (twist, H-momentum)} of the massless left-handed twisted fields."""
    from strings4d.z6ii_flat import left_handed_with_r

    lh = left_handed_with_r({k: tf._sector(_SHIFT[cls], k) for k in (1, 2, 3)})
    out = {}
    for (q, t, r), n in lh.items():
        key = tuple(F(int(x.p), int(x.q)) for x in q)
        assert n == 1 and key not in out
        out[key] = (int(t), tuple(F(int(x.p), int(x.q)) for x in r))
    return out


def _E(cls, root, vec):
    states = _states(cls)
    f, i, j = v3._root_index()[root]
    out = Counter()
    for q, c in vec.items():
        q2 = _add(q, root)
        if q2 not in states or states[q2] != states[q]:
            continue
        n = _occ(q)[f]
        out[q2] += c * (-1) ** sum(n[min(i, j) + 1:max(i, j)])
    return {q: c for q, c in out.items() if c}


@functools.cache
def _multiplets(cls):
    states = _states(cls)
    par = {q: q for q in states}

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    for q in states:
        for r in v3._root_index():
            q2 = _add(q, r)
            if q2 in states and states[q2] == states[q]:
                par[find(q)] = find(q2)
    groups = defaultdict(list)
    for q in states:
        groups[find(q)].append(q)
    return sorted((sorted(v) for v in groups.values()), key=lambda v: (len(v), v))


class _H:
    """H = SU(3)_C x SU(2)_L embedded by `emb`. Each piece (c, k) of a factor occupies the indices
    off + s k + m (s = SU(3) weight, m = T3 step). Colour raising operators are sums of root
    operators over all triplet blocks, the weak one a sum over the doublet (or spin-1) blocks;
    all coefficients are 1 (exact for 3, 3bar and spin <= 1; a sign per block is a torus
    conjugation). t' = Cartan elements orthogonal to every root used."""

    def __init__(self, cls, emb):
        self.cls, self.emb = cls, emb
        self.W = [[w for c, k in rep for w in tf._irrep_weights(c, k)] for rep in emb]
        ro = v3._root_of()
        self.ops = ([], [], [])
        for f, rep in enumerate(emb):
            off = 0
            for c, k in rep:
                assert c in ((0, 0), (1, 0), (0, 1)) and k <= 3
                ws = tf._su3_weights(*c)
                pos = {w: s for s, w in enumerate(ws)}
                for s, w in enumerate(ws):
                    for a, al in enumerate(((2, -1), (-1, 2))):
                        s2 = pos.get((w[0] + al[0], w[1] + al[1]))
                        if s2 is not None:
                            self.ops[a].extend(ro[(f, off + s * k + m, off + s2 * k + m)]
                                               for m in range(k))
                    self.ops[2].extend(ro[(f, off + s * k + m, off + s * k + m - 1)]
                                       for m in range(1, k))
                off += len(ws) * k
        self.roots = [r for op in self.ops for r in op]
        self.t = _nullspace([list(_qg(r)) for r in self.roots], 22)
        self.h = [self._coweight(a) for a in range(3)]

    def _coweight(self, a):
        h = [F(0)] * 22
        for f, ch in enumerate(tf._chains()):
            acc = F(0)
            for m, r in enumerate(ch):
                acc += self.W[f][m][a]
                h = [x + acc * y for x, y in zip(h, r, strict=True)]
        return tuple(h)

    def tau(self, q):
        """(Dynkin labels of colour, 2 T3) of the charge q."""
        o = _occ(q)
        return tuple(sum(self.W[f][i][a] for f in range(6) for i, x in enumerate(o[f]) if x)
                     for a in range(3))

    def tc(self, q):
        g = _qg(tuple(q))
        return tuple(sum(g[j] * h[j] for j in range(22) if h[j]) for h in self.t)

    def invariants(self, qs):
        ops = list(self.ops) + [[_neg(r) for r in op] for op in self.ops]
        rows = {}
        for o, op in enumerate(ops):
            for a, q in enumerate(qs):
                for r in op:
                    for q2, c in _E(self.cls, r, {q: F(1)}).items():
                        rows.setdefault((o, q2), [F(0)] * len(qs))[a] += c
        return _nullspace(list(rows.values()), len(qs))

    @functools.cached_property
    def eff(self):
        """Effective fields (multiplet, t'-weight, H-invariant vector)."""
        out = []
        for k, m in enumerate(_multiplets(self.cls)):
            by = defaultdict(list)
            for q in m:
                if self.tau(q) == (0, 0, 0):
                    by[self.tc(q)].append(q)
            for mu, qs in by.items():
                for v in self.invariants(qs):
                    out.append((k, mu, {q: c for q, c in zip(qs, v, strict=True) if c}))
        return out


@functools.cache
def _gens():
    chains = tf._chains()
    gens = [("E", r) for r in v3._root_index()] + [("H", a) for ch in chains for a in ch]
    gens += [("H", tuple(u)) for u in _nullspace([list(_qg(a)) for ch in chains for a in ch], 22)]
    assert len(gens) == 130
    return gens


def _stabiliser(H, vecs, common=False):
    """(dimension, H-character peel) of the complex stabiliser of sum(vecs) in g, for H-invariant
    vecs; with common=True, of the subalgebra that kills every vector of vecs separately (it fixes
    every point of their span). X -> X.v is H-equivariant, so its kernel splits by H-weight, and
    every generator (root vector or Cartan element) has a definite H-weight."""
    gens = _gens()
    byw = defaultdict(list)
    for g, (kind, x) in enumerate(gens):
        byw[tuple(int(_ip(x, h)) for h in H.h) if kind == "E" else (0, 0, 0)].append(g)
    char = Counter()
    for w, gs in byw.items():
        rows = {}
        for a, g in enumerate(gs):
            kind, x = gens[g]
            for b, v in enumerate(vecs):
                out = (_E(H.cls, x, v) if kind == "E"
                       else {q: c * _ip(q, x) for q, c in v.items() if _ip(q, x)})
                for q, c in out.items():
                    rows.setdefault((b, q) if common else q, [F(0)] * len(gs))[a] += c
        k = len(_nullspace(list(rows.values()), len(gs))) if rows else len(gs)
        if k:
            char[w] = k
    return sum(char.values()), dict(tf._peel(char))


def _generic(H):
    return [{q: c * F(2 * a + 1, 3 * a + 7) for q, c in v.items()}
            for a, (_, _, v) in enumerate(H.eff)]


def _family_target(n):
    import test_rigid_vi_u1 as vu

    return vu._targets(abs(n))[0 if n > 0 else 1]


def _net(H, basis, skip=()):
    """Net chiral content N = P - conj(P) as {(colour labels, T3, x): m}, x = coordinates of the
    charge in `basis` (a basis of the allowed Y)."""
    net = Counter()
    for q in _states(H.cls):
        if q in skip:
            continue
        t = H.tau(q)
        key = ((t[0], t[1], F(t[2], 2)), tuple(_ip(q, b) for b in basis))
        net[key] += 1
        net[(_neg(key[0]), _neg(key[1]))] -= 1
    return {k: m for k, m in net.items() if m}


def _ysearch(H, vevs, singlets=True):
    """Every hypercharge Y on the torus orthogonal to the roots of H and to the vev charges that
    turns the net chiral content into exactly n SM families: the depth-first search of
    test_rigid_vi_u1._hypercharges (each net state takes an SM value of its type, or Y = 0 as an
    SM singlet, or cancels a conjugate-type state; linear anomaly pruning; exact check at every
    leaf). singlets=False drops the SM-singlet states (a relaxation). Complete: no node limit."""
    import test_rigid_vi_u1 as vu

    basis = _nullspace([list(_qg(r)) for r in list(H.roots) + list(vevs)], 22)
    d = len(basis)
    net = _net(H, basis, skip=set(vevs))
    states = [(k, m) for k, m in net.items() if m > 0 and (any(k[0]) or (singlets and any(k[1])))]
    bytau = defaultdict(list)
    for i, ((tau, _), _) in enumerate(states):
        bytau[tau].append(i)
    out, found = [], set()

    def conj(tau):
        return (-tau[0], -tau[1], -tau[2])

    for sign, tg in enumerate(vu._targets(1)):
        tgt = tg if singlets else {k: v for k, v in tg.items() if any(k[:3])}
        allowed = defaultdict(set)
        for a, b, t, y in tg:
            allowed[a, b, t].add(y)
        A0 = vu._Aff(d)
        if not all(A0.add([sum(m * w(tau) * x[i] for (tau, x), m in net.items() if m > 0)
                           for i in range(d)], F(0))
                   for w in (lambda t: 1, lambda t: t[2] ** 2, lambda t: t[0] ** 2)):
            continue
        visited = set()

        def options(i, allowed=allowed):
            (tau, x), _ = states[i]
            opts = [(x, y) for y in allowed.get(tau, ())]
            if tau == (0, 0, 0):
                opts.append((x, F(0)))
            return opts + [(_add(x, states[j][0][1]), F(0)) for j in bytau.get(conj(tau), [])]

        def check(A, sign=sign, tgt=tgt):
            p = A.generic_point()
            nc = {k: v for k, v in vu._net_sm(states, p).items() if singlets or any(k[:3])}
            for n in range(1, 13):
                if nc == {k: n * m for k, m in tgt.items()}:
                    y = tuple(sum(pk * b[i] for pk, b in zip(p, basis, strict=True))
                              for i in range(22))
                    if y not in found:
                        found.add(y)
                        out.append((n, 1 - 2 * sign, y))

        def rec(A, allowed=allowed, visited=visited, options=options, check=check):
            if A.key() in visited:
                return
            visited.add(A.key())
            vals = [A.value(s[0][1]) for s in states]
            for i, ((tau, _), _) in enumerate(states):
                v = vals[i]
                if v is None or v in allowed.get(tau, ()) or (tau == (0, 0, 0) and v == 0):
                    continue
                if not any(vals[j] is None or vals[j] == -v for j in bytau.get(conj(tau), [])):
                    return
            und = [i for i, v in enumerate(vals) if v is None]
            if not und:
                check(A)
                return
            shrink, hard = {}, []
            for i in und:
                opts, trivial = [], False
                for x, c in options(i):
                    r, v = A.reduce(x)
                    if any(r):
                        opts.append((x, c))
                    else:
                        trivial = trivial or v == c
                shrink[i] = opts
                if not trivial:
                    hard.append(i)
            if hard:
                todo = [min(hard, key=lambda i: len(shrink[i]))]
            else:
                check(A)
                todo = und
            for i in todo:
                for x, c in shrink[i]:
                    B = A.copy()
                    if B.add(x, c):
                        rec(B)

        rec(A0)
    return out


# ------------------------------------------------------------------ tests
def test_class_v_has_no_field_linking_su7_and_su6_so_diagonal_colour_dies():
    """Class V: the massless spectrum has no irrep charged under SU(7) and an SU(6) together (the
    only multi-factor ones are (6, 6), (6b, 6b) and SU(7)/SU(6) x SU(2)^k). So for colour diagonal
    in SU(7) x SU(6) every H-invariant vev is separately invariant under both colour SU(3)s.
    Check on colour = diag(3bar of SU(7), 3 of SU(6)_1) with weak SU(2)_b (n = 2 of the SU(7) part,
    the SU(6)s carry no net chirality): the generic stabiliser has dimension 19 and contains two
    colour octets (SU(3) x SU(3) x SU(2)), so the gluons of the second SU(3) are massless in
    every vacuum keeping H."""
    f = tf._fields(tf._A_V)
    content = tf._content_irreps(f)
    for lab in content:
        used = [i for i, p in enumerate(lab) if tf._fund(p)]
        assert not (0 in used and (1 in used or 2 in used)), tf._name(lab)
    assert {tf._name(lab) for lab in content if tf._fund(lab[1]) and tf._fund(lab[2])} == {
        "(1,6,6,1,1,1)", "(1,6b,6b,1,1,1)"}
    e = _emb(f0=_pad(_3B, n=7), f1=_pad(_3, n=6), f4=(_D,))
    net = tf._net_irreps(f)
    assert tf._family_number(net, e) == tf._family_number(net, _emb(f0=_pad(_3B, n=7), f4=(_D,)))
    assert abs(tf._family_number(net, e)[0]) == 2 and tf._family_number(net, e)[1]
    H = _H("V", e)
    dim, peel = _stabiliser(H, _generic(H))
    assert (dim, peel) == (19, {(1, 1, 0): 2, (0, 0, 2): 1})


def test_class_vi_link_fields_and_generic_stabilisers():
    """Class VI: the link fields are exactly (7, 6b_1), (7, 6b_2) and (6_1, 6_2) (plus SU(2)
    partners). Generic stabiliser of the H-invariant subspace (lower bound on the unbroken group
    of every vacuum keeping H):
    - _E3 (three families, colour diag SU(7) x SU(6)_2, k3 = 2, k2 = 2): exactly SU(3) x SU(2)
      (dimension 11, adjoint only);
    - _E3X (three families, colour on two triplets of SU(7) and one of SU(6)_2, k3 = 3): dimension
      30 with three colour octets: SU(3)^3 x SU(2) survives in every vacuum;
    - _EPROD (three families, 6 = (3, 2) in SU(6)_2): dimension 43."""
    f = tf._fields(_A_VI)
    names = {tf._name(lab) for lab in tf._content_irreps(f)
             if sum(1 for p in lab[:3] if tf._fund(p)) >= 2}
    assert names == {"(1,6,6,1,1,1)", "(7,1,6b,1,1,1)", "(7,6b,1,1,1,1)"}
    net = tf._net_irreps(f)
    for e, n, dim, octets in ((_E3, 3, 11, 1), (_E3X, 3, 30, 3), (_EPROD, 3, 43, 2)):
        assert tf._family_number(net, e) == (n, True) or tf._family_number(net, e) == (-n, True)
        H = _H("VI", e)
        d, peel = _stabiliser(H, _generic(H))
        assert d == dim and peel[(1, 1, 0)] == octets, (e, d, peel)
    d, peel = _stabiliser(_H("VI", _E3), _generic(_H("VI", _E3)))
    assert peel == {(1, 1, 0): 1, (0, 0, 2): 1}


def test_product_embedding_has_no_hypercharge_in_any_vacuum():
    """_EPROD: colour = the SU(3) of SU(3) x SU(2) in SU(6)_2 (6 = (3, 2)) and 3bar of SU(6)_1.
    The net content gives three families under SU(3) x SU(2). For Y in the commutant t' (any
    vacuum's hypercharge lies there up to conjugation), the first moment of Y on the net states of
    every SU(3) x SU(2) weight is linear in Y and must equal n times its value on one family. The
    system is inconsistent: no vacuum of this embedding has a hypercharge, whatever the vevs."""
    import test_rigid_vi_u1 as vu

    H = _H("VI", _EPROD)
    basis = _nullspace([list(_qg(r)) for r in H.roots], 22)
    net = _net(H, basis)
    cnt = Counter()
    for (tau, _), m in net.items():
        cnt[tau] += m
    n = cnt[(1, 0, F(1, 2))]
    assert abs(n) == 3
    tg = _family_target(n)
    T, T1 = Counter(), Counter()
    for (a, b, t, y), m in tg.items():
        T[(a, b, t)] += m
        T1[(a, b, t)] += m * y
        T[(-a, -b, -t)] -= m
        T1[(-a, -b, -t)] += m * y
    rows = []
    for tau in (set(cnt) | set(T)) - {(0, 0, 0)}:
        assert cnt.get(tau, 0) == T.get(tau, 0)  # the family index: counts match
        row = [F(0)] * len(basis)
        for (t2, x), m in net.items():
            if t2 == tau:
                row = [r + m * xi for r, xi in zip(row, x, strict=True)]
        rows.append(row + [T1.get(tau, 0)])
    _, piv = _rref(rows, len(basis) + 1)
    assert len(basis) in piv  # 0 = 1: no Y
    assert vu._targets  # (same targets as the regular search)


# Three families (n = -3), colour diagonal in SU(7) x SU(6)_2 (k3 = 2), weak SU(2) a root of SU(7)
# (k2 = 1): 7 = 1 + 1 + 2 + 3bar, 6_2 = 1 + 1 + 1 + 3bar. The regular analogue (colour only in
# SU(7)) is Georgi-Glashow.
_EGG = _emb(f0=(_1, _1, _D, _3B), f2=(_1, _1, _1, _3B))

# One exact conflict-free D-flat vacuum of _EGG: (|vev|^2 weight, charge of a single-weight
# H-invariant vev). Found by a float MILP (scratch agents/opus-5.5-high/rigid/diag/cand.py).
_GG_VACUUM = (
    (144, "-1 0 1/6 0 1/2 0 0 0 0 0 0 0 0 0 0 11/3 -1/2 -23 58/3 0 -19/2 1"),
    (108, "0 0 -5/6 0 -1/2 0 0 0 0 0 1 0 0 0 0 -4/3 1/2 12 -32/3 0 17/2 0"),
    (120, "0 0 13/6 0 -1/2 1 0 0 0 0 -1 0 0 0 0 -10/3 3/2 34 -92/3 0 49/2 0"),
    (12, "0 0 1/2 0 3/2 0 0 0 0 0 -1 0 0 0 0 2 1/2 0 -2 0 15/2 0"),
    (48, "-1 1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 -2 1/2 17 -15 -1 25/2 1"),
    (48, "0 0 -1/2 0 -1/2 0 0 0 0 0 1 0 0 0 0 -2 1/2 13 -11 0 17/2 1"),
    (144, "0 1 -1/2 0 -1/2 0 0 0 0 0 1 0 0 0 0 2 -1/2 -17 15 1 -25/2 -1"),
    (96, "1 -1 -1/2 0 -1/2 0 0 0 0 0 1 0 0 0 0 -2 1/2 17 -15 0 25/2 -1"),
    (96, "1 -1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 2 -1/2 -13 11 -1 -17/2 0"),
    (120, "0 0 -5/6 0 3/2 -1 0 0 0 0 -1 0 0 0 0 -4/3 -1/2 2 -2/3 0 -13/2 0"),
)


def test_three_family_diagonal_colour_vacuum_falls_back_to_the_georgi_glashow_wall():
    """_EGG has |n| = 3 and its generic H-invariant point is stabilised by exactly SU(3) x SU(2).
    The vacuum _GG_VACUUM: ten single-weight H-invariant vevs, exactly D-flat (no off-diagonal
    D-term for any root and any pair; sum_f w_f q_f = -L). Its unbroken algebra has dimension 66
    and contains, besides two colour octets (SU(3) of SU(7) and SU(3) of SU(6)_2 stay separate),
    one (3, 2) + (3bar, 2): the X, Y bosons of an SU(5) inside SU(7). The complete exact search
    (vi_u1 method) over the torus orthogonal to the vevs finds no hypercharge, even when the
    Standard-Model-singlet conditions are dropped."""
    states = _states("VI")
    L = tuple(sum(q[i] for q in states) for i in range(22))
    f = tf._fields(_A_VI)
    n, ok = tf._family_number(tf._net_irreps(f), _EGG)
    assert (abs(n), ok) == (3, True)
    H = _H("VI", _EGG)
    assert _stabiliser(H, _generic(H)) == (11, {(1, 1, 0): 1, (0, 0, 2): 1})
    vevs = [(F(w), v3._v(c)) for w, c in _GG_VACUUM]
    for _, q in vevs:
        assert q in states and H.tau(q) == (0, 0, 0)
        assert H.invariants([q]) == [[F(1)]]  # the single weight is H-invariant
    roots = list(v3._root_index())
    for (_, a), (_, b) in itertools.product(vevs, repeat=2):
        assert not any(_E("VI", r, {b: F(1)}).get(a) for r in roots)
    assert tuple(sum(w * q[i] for w, q in vevs) for i in range(22)) == _neg(L)
    dim, peel = _stabiliser(H, [{q: F(1)} for _, q in vevs])
    assert dim == 66
    assert peel[(1, 1, 0)] == 2 and peel[(1, 0, 1)] == 1 and peel[(0, 1, 1)] == 1
    # complete exact hypercharge search on the residual torus, with and without the singlets
    for singlets in (True, False):
        assert _ysearch(H, [q for _, q in vevs], singlets) == []


# A hypercharge of _E3 found by the joint search without the conflict rule (scratch yall.py):
# exactly three (conjugate) families, k_Y = 2 |Y|^2 = 7/3.
_Y_E3 = "0 0 -1 0 0 -1/2 1 -1/3 0 0 0 1/2 0 1/6 0 2 -1/2 -18 16 0 -9 0"
_SUPPORT_E3 = (5, 7, 21, 23, 24, 45, 60, 61, 111)  # positions in _H("VI", _E3).eff


def test_three_family_hypercharge_of_diagonal_colour_keeps_x_bosons_in_every_vacuum():
    """_E3 (colour diag SU(7) x SU(6)_2, weak diag SU(6)_1 x SU(6)_2; k3 = 2, k2 = 2) has a
    hypercharge Y in t' that turns the net chiral content into exactly three (conjugate) SM
    families: sin^2 theta_W = k2 / (k2 + k_Y) = 2 / (2 + 7/3) = 6/13 at the string scale. Nine
    Y-neutral H-invariant effective fields cancel the FI term on t' with exact positive weights,
    but two of them share a multiplet with an off-diagonal D-term (a conflict): a D-flat point
    needs non-abelian multi-component vevs. Whatever they are, every vacuum keeping
    H x U(1)_Y has its vevs in the span W of the 72 Y-neutral H-invariant vectors. The stabiliser
    of a generic point of W contains a (3, 2) (H-weight (1, 0, 1)) and no (3bar, 2); more
    strongly, a (3, 2) of generators annihilates every vector of W, so it fixes every point of W.
    The stabiliser of a D-flat point is reductive (it contains the conjugate of everything it
    contains). So every such vacuum keeps (3, 2) + (3bar, 2) gauge bosons, the X, Y bosons of an
    SU(5): wall A again."""
    import test_rigid_vi_u1 as vu

    states = _states("VI")
    H = _H("VI", _E3)
    y = v3._v(_Y_E3)
    assert all(_ip(r, y) == 0 for r in H.roots)
    net = Counter()
    for q in states:
        t = H.tau(q)
        k = (t[0], t[1], F(t[2], 2), _ip(q, y))
        net[k] += 1
        net[tuple(-x for x in k)] -= 1
    net = {k: m for k, m in net.items() if m > 0 and any(k)}
    assert net == {k: 3 * m for k, m in vu._targets(1)[1].items()}
    k3 = sum(k for rep in _E3 for c, k in rep if c != (0, 0))  # triplet blocks
    k2 = sum(len(tf._su3_weights(*c)) * (k * k - 1) // 3 for rep in _E3 for c, k in rep)
    ky = 2 * _ip(y, y)
    assert (k3, k2, ky) == (2, 2, F(7, 3)) and F(k2) / (k2 + ky) == F(6, 13)
    eff = H.eff
    sup = [eff[i] for i in _SUPPORT_E3]
    assert all(_ip(next(iter(v)), y) == 0 for _, _, v in sup)
    mus = [mu for _, mu, _ in sup]
    R, piv = _rref([[mu[j] for mu in mus] + [-H.tc(tuple(sum(q[i] for q in states)
                                                         for i in range(22)))[j]]
                    for j in range(len(H.t))], len(mus) + 1)
    assert len(mus) not in piv and len(piv) == len(mus)
    w = [F(0)] * len(mus)
    for row, p in zip(R, piv, strict=True):
        w[p] = row[-1]
    assert all(x > 0 for x in w)
    roots = list(v3._root_index())
    conflict = [(a, b) for (a, (ka, _, va)), (b, (kb, _, vb)) in
                itertools.combinations(enumerate(sup), 2)
                if ka == kb and any(v3._overlap(va, _E("VI", r, vb)) for r in roots)]
    assert conflict
    W = [v for _, _, v in eff if _ip(next(iter(v)), y) == 0]
    assert len(W) == 72
    dim, peel = _stabiliser(H, [{q: c * F(2 * a + 1, 3 * a + 7) for q, c in v.items()}
                                for a, v in enumerate(W)])
    assert dim == 24 and peel[(1, 0, 1)] == 1 and (0, 1, 1) not in peel
    # rigorous form: a (3, 2) of generators kills every vector of W, so it fixes every point of W
    _, common = _stabiliser(H, W, common=True)
    assert common.get((1, 0, 1), 0) >= 1
