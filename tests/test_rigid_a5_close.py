"""Closing the open cases of the pure-shift three-family no-go (notes/rigid-a5-close.md).

opus-5.5-high (subagent), 2026-12-15. Exact rational arithmetic throughout. Builds on
tests/test_rigid_shift_nogo.py (gluing criterion, mirrors) and tests/test_rigid_diag_colour.py
(the subgroup H = SU(3)_C x SU(2)_L for any block embedding, spin-1 blocks included).

1. The Weyl-chamber reduction of the gluing search is justified exactly here, not assumed: the
   reflections in the given simple roots of the centraliser form a simple system (integer,
   non-positive Cartan entries, positive-definite Gram matrix), and each reflection permutes the
   effective fields, maps the family groups to groups of the same shape and multiplicity, and maps
   the collection of gluing sets Gamma_X to itself. So the search problem is invariant under the
   Weyl group W they generate, and every solution has a W-image in the closed chamber.
2. A spin-1 block needs the right sl(2): with J+ = E_1 + E_2 (+ the doublet E's), J- must carry
   coefficient 2 on the spin-1 roots (test_rigid_shift_nogo._Blocks). test_rigid_diag_colour._H
   puts coefficient 1 everywhere, which is an sl(2) only for a single block; for a diagonal that
   mixes doublet and spin-1 blocks it computes too few invariants (S1: 63 instead of 65). _Hsl2
   fixes this; it agrees with _H when there is no spin-1 block or only one block.
3. B1, B3, D1 and S1 (and their mirrors B2, B4, B5, B8, D2, S2-S4) have no hypercharge that
   gives exactly three Standard-Model families and glues every charged root generator: exact,
   any vevs, no bound on k_Y.
5. The diagonal-colour X-boson pair #0/#2 does have glued three-family hypercharges, with
   sin^2 theta_W = 3/8; the two found are excluded by the FI term (exact Farkas vectors).
4. A1, A3, C1, C2 (and mirrors A2, A4, C3, C4): a weak doublet-block root generator annihilates
   every H-invariant vector, whatever Y is. So its block SU(2) never glues: every vacuum keeps an
   extra weak triplet of gauge bosons. This replaces the generic-point (random-point) stabiliser
   argument of notes/rigid-vi-three-families.md section 2 by a pointwise one.
"""

import functools
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_diag_colour as tdc  # noqa: E402
import test_rigid_shift_nogo as sn  # noqa: E402
import test_rigid_vi_nonabelian as vn  # noqa: E402
import test_rigid_vi_three as vt  # noqa: E402


def _regular(blocks):
    """The embedding of test_rigid_diag_colour for colour = the 3 on indices 0-2 of SU(7) and weak
    blocks (factor, first index, size) of test_rigid_shift_nogo._BLOCKS (size 2: a doublet
    block; size 3: a spin-1 block)."""
    reps = []
    for f, n in enumerate((7, 6, 6, 2, 2, 2)):
        pieces, pos = ([tdc._3], 3) if f == 0 else ([], 0)
        for _, i, k in sorted(b for b in blocks if b[0] == f):
            pieces += [tdc._1] * (i - pos) + [((0, 0), k)]
            pos = i + k
        reps.append(tuple(pieces + [tdc._1] * (n - pos)))
    return tuple(reps)


class _Hsl2(tdc._H):
    """test_rigid_diag_colour._H with an sl(2) triple for SU(2)_L when it mixes doublet and spin-1
    blocks: J+ = sum of the raising block roots, J- = sum of the lowering ones with coefficient 1
    (doublet block) or 2 (spin-1 block). Indeed [J+, J-] = h = sum c_b H_b and [h, E] = 2 E for
    every raising root E exactly when c = 1 on doublets and c = 2 on spin-1 blocks (a spin-1 block
    with J+ = E_1 + E_2 needs h = 2 H_1 + 2 H_2)."""

    def __init__(self, cls, emb):
        super().__init__(cls, emb)
        ro = vt._root_of()
        self.coef = {}
        for f, rep in enumerate(emb):
            off = 0
            for c, k in rep:
                ws = tdc.tf._su3_weights(*c)
                for t in range(len(ws)):
                    for m in range(1, k):
                        r = ro[(f, off + t * k + m, off + t * k + m - 1)]
                        self.coef[r] = F(1 if k == 2 else 2)
                off += len(ws) * k

    def invariants(self, qs):
        ops = [[(r, F(1)) for r in self.ops[a]] for a in range(2)]
        ops += [[(vt._neg(r), F(1)) for r in self.ops[a]] for a in range(2)]
        ops += [[(r, self.coef[r]) for r in self.ops[2]], [(vt._neg(r), F(1)) for r in self.ops[2]]]
        rows = {}
        for o, op in enumerate(ops):
            for a, q in enumerate(qs):
                for r, cf in op:
                    for q2, c in tdc._E(self.cls, r, {q: F(1)}).items():
                        rows.setdefault((o, q2), [F(0)] * len(qs))[a] += cf * c
        return vt._nullspace(list(rows.values()), len(qs))


@functools.cache
def _setup(blocks):
    """(H, groups, gluing sets) as test_rigid_shift_nogo._diag_setup, with _Hsl2."""
    H = _Hsl2("VI", _regular(blocks))
    groups = sn._groups_of(tdc._states("VI"), lambda q: tuple(int(x) for x in H.tau(q)), H.tc)
    own = set()
    if len(H.ops[2]) == 1:
        own.add(H.ops[2][0])
    a, b = H.ops[0][0], H.ops[1][0]  # regular colour: one triplet block
    own |= {a, b, vt._add(a, b)}
    own |= {vt._neg(r) for r in own}
    roots = [r for r in vt._root_index()
             if r not in own and any(int(vt._ip(r, h)) for h in H.h)]
    return H, groups, sn._gammas(H.eff, roots, lambda r, v: tdc._E("VI", r, v))


# ------------------------------------------------------------------ the Weyl reduction, checked
def _weyl_checked(H, groups, gam, simple):
    """Exact. lams = t'-projections of the roots `simple` (labels (f, i, j) of roots of G). Checks
    that they are a simple system (Cartan entries 2(a,b)/(b,b) integers <= 0 off the diagonal,
    Gram matrix positive definite) in the metric of t' (inverse of the Gram matrix of the t'
    basis), and that every reflection permutes the effective fields (same multiplet, reflected
    weight), maps each family group (shape, weight, n) to a group with the same shape and n, and
    maps the set of distinct gluing sets onto itself. Returns lams."""
    D = len(H.t)
    gram = [[vt._ip(a, b) for b in H.t] for a in H.t]
    inv = [r[D:] for r in vt._rref([gram[i] + [F(int(i == j)) for j in range(D)]
                                    for i in range(D)], 2 * D)[0]]

    def dot(x, y):
        return sum(x[i] * inv[i][j] * y[j] for i in range(D) for j in range(D) if x[i] and y[j])

    ro = vt._root_of()
    lams = [H.tc(ro[t]) for t in simple]
    G = [[dot(a, b) for b in lams] for a in lams]
    for i in range(len(lams)):
        for j in range(len(lams)):
            if i != j:
                c = 2 * G[i][j] / G[j][j]
                assert c <= 0 and c.denominator == 1
    # positive definite: all leading principal minors > 0 (exact Gaussian elimination)
    M = [row[:] for row in G]
    for k in range(len(M)):
        assert M[k][k] > 0
        for i in range(k + 1, len(M)):
            f = M[i][k] / M[k][k]
            M[i] = [x - f * y for x, y in zip(M[i], M[k], strict=True)]
    key = {(m, mu): i for i, (m, mu, _) in enumerate(H.eff)}
    assert len(key) == len(H.eff)
    gkey = {(s, mu): n for s, mu, n in groups}
    sets = set(gam)
    for lam in lams:
        ll = dot(lam, lam)

        def refl(mu, lam=lam, ll=ll):
            c = 2 * dot(mu, lam) / ll
            return tuple(a - c * b for a, b in zip(mu, lam, strict=True))

        perm = [key[(m, refl(mu))] for m, mu, _ in H.eff]
        assert sorted(perm) == list(range(len(perm)))
        assert all(gkey.get((s, refl(mu))) == n for s, mu, n in groups)
        assert {frozenset(perm[k] for k in S) for S in sets} == sets
    return lams


# ------------------------------------------------------------------ exact search, incremental
def _iform(fr):
    """Exact integer form of a rational tuple: (n_0, ..., n_k, d) with d > 0 and gcd 1, so that
    fr = n / d. Two forms are equal iff the rational tuples are."""
    d = 1
    for x in fr:
        d = d * x.denominator // math.gcd(d, x.denominator)
    return _norm([int(x * d) for x in fr] + [d])


def _norm(v):
    g = 0
    for x in v:
        g = math.gcd(g, x)
    if v[-1] < 0:
        g = -g
    return tuple(x // g for x in v) if g not in (0, 1) else tuple(v)


def _sub(f, e, p):
    """f - (f_p / e_p) e for integer forms f, e (e_p != 0): exact, renormalised."""
    a, b = f[p], e[p]
    return _norm([x * b - a * y for x, y in zip(f[:-1], e[:-1], strict=True)] + [f[-1] * b])


def _prim(f):
    """Projective class of the numerator vector (the equation f = 0), or None if f = 0."""
    k = next((i for i, x in enumerate(f[:-1]) if x), None)
    if k is None:
        return None
    g = 0
    for x in f[:-1]:
        g = math.gcd(g, x)
    if f[k] < 0:
        g = -g
    return tuple(x // g for x in f[:-1])


class _Search:
    """The exact search of test_rigid_shift_nogo._glued_search (same conditions, same branching
    rule: the disjunction with fewest distinct options, gluing first on ties), with incremental
    canonical normal forms in exact integer arithmetic. An affine form v.c + a is stored as the
    integer tuple of (v_0, ..., v_{D-1}, a) over a common positive denominator. A node keeps its
    equations as reduced pivot rows {p: form} (zero at the other pivots) and the normal form of
    every group weight and field weight (zero at all pivots). Two forms agree on the node's affine
    space iff their normal forms are equal (the representative with zeros at the pivot columns is
    unique). Groups and gluing sets are sorted, so the search is deterministic."""

    def __init__(self, groups, D, mus, sets, lams):
        self.D, self.lams = D, lams
        self.groups = sorted(groups, key=lambda g: (g[0], g[1]))
        self.sets = sorted(set(sets), key=lambda G: (len(G), sorted(G)))
        target0 = vn._target()
        Z, T1 = Counter(), Counter()
        for s, _, n in groups:
            Z[s] += n
        for (s, y), n in target0.items():
            T1[s] += n * y
        sign, nf = (1 if Z[(1, 0, 1)] > 0 else -1), abs(Z[(1, 0, 1)])
        self.eqs = []
        for s in set(s for s, _, _ in groups) | set(T1):
            row = [F(0)] * D
            for s2, mu, n in groups:
                if s2 == s:
                    row = [x + n * y for x, y in zip(row, mu, strict=True)]
            self.eqs.append(_iform([*row, -sign * nf * T1.get(s, 0)]))
        self.tvals = defaultdict(set)
        for s, y in target0:
            self.tvals[s].add(y)
        self.target = {k: sign * nf * v for k, v in target0.items()}
        self.forms = ([_iform([*mu, F(0)]) for _, mu, _ in self.groups],
                      [_iform([*mu, F(0)]) for mu in mus])
        self.stats, self.sols = Counter(), []

    def _add(self, state, e):
        piv, gf, ff = state
        D = self.D
        for p, r in piv.items():
            if e[p]:
                e = _sub(e, r, p)
        p = next((i for i in range(D) if e[i]), None)
        if p is None:
            return None if e[D] else state
        e = _norm([*e[:-1], e[p]])  # the equation scaled to pivot coefficient 1: canonical

        def red(f):
            return _sub(f, e, p) if f[p] else f

        piv2 = {q: red(r) for q, r in piv.items()}
        piv2[p] = e
        return piv2, [red(f) for f in gf], [red(f) for f in ff]

    def _expand(self, state):
        piv, gf, ff = state
        D, st = self.D, self.stats
        st["nodes"] += 1
        ps = sorted(piv)
        R = [[F(x, piv[p][p]) for x in piv[p][:D]] + [F(-piv[p][D], piv[p][p])] for p in ps]
        if not sn._meets_chamber(R, ps, D, self.lams):
            st["pruned"] += 1
            return []
        best_h = None
        for G in self.sets:
            if any(not any(ff[k][:-1]) for k in G):
                continue
            cand = {}
            for k in G:
                if any(ff[k][:D]):
                    cand.setdefault(_prim(ff[k]), k)
            if not cand:
                st["dead_hit"] += 1
                return []
            if best_h is None or len(cand) < len(best_h):
                best_h = list(cand.values())
        merged = Counter()
        for gi, (s, _, n) in enumerate(self.groups):
            merged[(s, gf[gi])] += n
        merged = [(k, n) for k, n in merged.items() if n]
        bys = defaultdict(list)
        for k, n in merged:
            bys[k[0]].append((k, n))
        best_f = None
        for (s, f), n in merged:
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2[1] != f]
            if not any(f[:D]):
                if F(f[D], f[-1]) in self.tvals[s] or any(any(k2[1][:D]) for k2 in partners):
                    continue
                st["dead_fam"] += 1
                return []
            opts = {}
            for t in sorted(self.tvals[s]):
                o = _norm([x * t.denominator for x in f[:D]]
                          + [f[D] * t.denominator - t.numerator * f[-1], f[-1] * t.denominator])
                opts.setdefault(_prim(o), o)
            for k2 in partners:
                g = k2[1]
                o = _norm([x * g[-1] - y * f[-1] for x, y in zip(f[:-1], g[:-1], strict=True)]
                          + [f[-1] * g[-1]])
                if _prim(o) is not None:
                    opts.setdefault(_prim(o), o)
            if best_f is None or len(opts) < len(best_f):
                best_f = list(opts.values())
        if best_f is None:
            if {(k[0], F(k[1][D], k[1][-1])): n for k, n in merged} != self.target:
                st["dead_leaf"] += 1
                return []
            if best_h is None:
                self.sols.append(piv)
                return []
        if best_h is not None and (best_f is None or len(best_h) <= len(best_f)):
            opts = [ff[k] for k in best_h]
        else:
            opts = best_f
        return [c for c in (self._add(state, o) for o in opts) if c is not None]

    def run(self, deadline):
        state = ({}, *self.forms)
        for e in self.eqs:
            state = self._add(state, e)
            if state is None:
                return []
        seen, stack = set(), [state]
        while stack:
            assert time.time() < deadline, "search did not finish in time"
            s = stack.pop()
            key = tuple(sorted(s[0].items()))
            if key not in seen:
                seen.add(key)
                stack.extend(reversed(self._expand(s)))
        return self.sols


# Simple roots of the centraliser of H (roots (f, i, j) of G whose t'-projection is the simple
# root; found by scratch cent2.py, checked to be a simple system in _weyl_checked).
_SIMPLE = {
    "B1": ((0, 5, 6), (1, 0, 1), (1, 1, 2), (1, 2, 3), (1, 3, 4), (1, 4, 5), (2, 2, 3), (2, 3, 4),
           (2, 4, 5), (3, 0, 1), (4, 1, 0)),
    "B3": ((0, 5, 6), (1, 0, 1), (1, 1, 2), (1, 2, 3), (1, 3, 4), (1, 4, 5), (2, 0, 2), (2, 2, 4),
           (3, 0, 1)),
    "D1": ((0, 3, 5), (1, 0, 2), (1, 4, 5), (4, 1, 0), (5, 0, 1)),
    "S1": sn._SIMPLE_S1,
}


def _no_glued_hypercharge(name, deadline):
    H, groups, gam = _setup(sn._BLOCKS[name])
    n, ok = tdc.tf._family_number(tdc.tf._net_irreps(tdc.tf._fields(vt._A)), H.emb)
    assert ok and abs(n) == 3
    assert all(gam)
    lams = _weyl_checked(H, groups, gam, _SIMPLE[name])
    S = _Search(groups, len(H.t), [mu for _, mu, _ in H.eff], gam, lams)
    assert S.run(deadline) == []
    return H, gam, S.stats


def test_spin1_blocks_need_the_sl2_coefficients():
    """Exact. For S1 (doublet + spin-1 + doublet + doublet) _Hsl2 reproduces the 65 effective
    fields on a 15-dimensional t' of test_rigid_shift_nogo._Blocks, while all-ones coefficients
    (test_rigid_diag_colour._H) give 63: (J+, J-) is then not an sl(2) triple. For doublet-only
    embeddings the two agree (B1: 153)."""
    emb = _regular(sn._BLOCKS["S1"])
    H = _Hsl2("VI", emb)
    assert (len(H.t), len(H.eff)) == (15, 65)
    assert len(tdc._H("VI", emb).eff) == 63
    emb = _regular(sn._BLOCKS["B1"])
    assert len(_Hsl2("VI", emb).eff) == len(tdc._H("VI", emb).eff) == 153


def test_b1_b3_d1_s1_have_no_glued_three_family_hypercharge():
    """Exact, any vevs (abelian or not), no bound on k_Y. For each subgroup no Y in the closed Weyl
    chamber gives three SM families and makes some field of every Gamma_X Y-neutral; by the
    W-invariance checked in _weyl_checked, no Y at all. If a root generator X (nonzero H-weight,
    not in H) moves no Y-neutral H-invariant field, it annihilates every vev of every vacuum with
    this Y, so an extra gauge boson charged under SU(3) x SU(2) survives (reductive stabiliser,
    notes/rigid-shift-nogo.md section 2).
    - B1: weak = diag(root SU(2) of SU(7), root SU(2) of SU(6)_2, SU(2)_c); D = 17, 153 fields,
      54 charged roots outside H (21 distinct Gamma). Mirrors: B2, B4, B5.
    - B3: weak = diag(root of SU(7), 2 + 2 + 2 in SU(6)_2, SU(2)_b, SU(2)_c). Mirror: B8.
    - D1: weak = diag(two roots of SU(7), two roots of SU(6)_1, a doublet and a spin-1 block of
      SU(6)_2, SU(2)_a). Mirror: D2.
    - S1: weak = diag(doublet and spin-1 block of SU(6)_2, SU(2)_a, SU(2)_c); D = 15, 65 fields.
      Mirrors: S2, S3, S4. This replaces the float MILP (k_Y <= 100) of
      test_rigid_shift_nogo.test_s1_no_hypercharge_compatible_with_the_fi_term by an exact
      statement for every k_Y, without the FI condition.
    Mirrors: test_rigid_shift_nogo.test_class_vi_mirror_symmetries_are_exact."""
    deadline = time.time() + 900
    H, gam, st = _no_glued_hypercharge("B1", deadline)
    assert (len(H.t), len(H.eff), len(gam), len(set(gam))) == (17, 153, 54, 21)
    assert st["nodes"] < 3000
    for name in ("B3", "D1", "S1"):
        _, _, st = _no_glued_hypercharge(name, deadline)
        assert st["nodes"] < 200, name


# A doublet-block root of each subgroup that annihilates every H-invariant vector.
_DEAD_BLOCK = {"A1": ((2, 0, 1),), "A3": ((2, 0, 1), (2, 0, 3), (2, 0, 5)),
               "C1": ((1, 0, 1),), "C2": ((2, 0, 1),)}


def test_a1_a3_c1_c2_keep_a_block_su2_at_every_point():
    """Exact, pointwise, independent of Y and of the vevs. In each subgroup the root generator X of
    a weak doublet block (H-weight 2T3 = 2, colour singlet) annihilates every H-invariant
    effective field. Every vev of a vacuum keeping H is H-invariant, so X fixes it; the stabiliser
    of a D-flat point is reductive, so X^dagger survives too, and the vacuum keeps the SU(2) of that
    block on top of the diagonal SU(2)_L: an extra weak triplet of gauge bosons. This makes the
    random-point stabiliser bound of notes/rigid-vi-three-families.md section 2 (A1: an extra
    SU(2); A3: an SU(6)-like group; C1, C2: float SVD) rigorous. Mirrors: A2, A4, C3, C4."""
    ro = vt._root_of()
    for name, roots in _DEAD_BLOCK.items():
        H, _, _ = _setup(sn._BLOCKS[name])
        for t in roots:
            r = ro[t]
            assert tuple(int(vt._ip(r, h)) for h in H.h) == (0, 0, 2)
            assert all(not tdc._E("VI", r, v) for _, _, v in H.eff), (name, t)


# Two glued three-family hypercharges of the diagonal-colour X-boson pair #0 (_E3), found by the
# exact gluing search (scratch), with exact Farkas vectors (t' basis of _H("VI", _E3)) showing that
# -L is not in the cone of their Y-neutral weights.
_Y_X0 = (
    ("1/4 1/4 1/2 1/2 -1 0 0 2/3 0 0 1/2 0 0 1/6 0 -5/2 3/4 20 -35/2 -1/2 25/2 1/4",
     "0 -1/46 -1/1104 -7/368 0 0 -1/828 -1/1104 1/96 -25/6624 0 59/1104 0 1/2208 13/2208 0"),
    ("1/4 1/4 1/4 0 -3/4 0 0 2/3 0 0 1/2 0 0 1/6 0 -2 1/2 17 -15 -1/2 35/4 1/4",
     "0 13/288 11/144 -17/288 0 0 0 0 -1/96 1/288 0 1/18 0 0 -5/288 0"),
)


def test_x_boson_pair_has_glued_three_family_hypercharges_with_sin2_3_8_but_no_fi_cancellation():
    """Exact. For the diagonal-colour subgroup _E3 (#0: colour diag(3bar of SU(7), 3bar of
    SU(6)_2), weak diag(doublets of SU(6)_1 and SU(6)_2), k3 = k2 = 2) each Y of _Y_X0:
    - commutes with H, is orthogonal to L, and turns the net chiral content into exactly three SM
      families, with k_Y = 10/3: sin^2 theta_W = 2 / (2 + 10/3) = 3/8 at the string scale;
    - is glued at every point: the generators annihilating all 32 Y-neutral H-invariant vectors are
      SU(3) x SU(2) and 7 neutral ones, no charged generator at all;
    - admits no D-flat vacuum: y . mu >= 0 for the t'-weight mu of every Y-neutral H-invariant field
      and y . L > 0, so -L (the FI term on t') is not a non-negative combination of Y-neutral
      weights, as the D-term of any vacuum (abelian or not) keeping H x U(1)_Y would need.
    #2 is the exact SU(6)_1 <-> SU(6)_2 mirror of #0."""
    import test_rigid_vi_u1 as vu

    H = tdc._H("VI", tdc._E3)
    L = vt._data()[2]
    Lt = H.tc(L)
    for ys, fs in _Y_X0:
        y, fy = vt._v(ys), vt._v(fs)
        assert all(vt._ip(r, y) == 0 for r in H.roots) and vt._ip(L, y) == 0
        net = Counter()
        for q in tdc._states("VI"):
            t = H.tau(q)
            k = (t[0], t[1], F(t[2], 2), vt._ip(q, y))
            net[k] += 1
            net[tuple(-x for x in k)] -= 1
        net = {k: m for k, m in net.items() if m > 0 and any(k)}
        assert net in ({k: 3 * m for k, m in vu._targets(1)[s].items()} for s in (0, 1))
        assert 2 * vt._ip(y, y) == F(10, 3) and F(2) / (2 + F(10, 3)) == F(3, 8)
        neutral = [(mu, v) for _, mu, v in H.eff if vt._ip(next(iter(v)), y) == 0]
        assert len(neutral) == 32
        dim, peel = tdc._stabiliser(H, [v for _, v in neutral], common=True)
        assert (dim, peel) == (18, {(1, 1, 0): 1, (0, 0, 2): 1, (0, 0, 0): 7})
        assert all(sum(a * b for a, b in zip(fy, mu, strict=True)) >= 0 for mu, _ in neutral)
        assert sum(a * b for a, b in zip(fy, Lt, strict=True)) > 0
