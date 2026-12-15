"""Towards a no-go for three Standard-Model families in the pure-shift rigid models
(notes/rigid-shift-nogo.md).

opus-5.5-high (subagent), 2026-12-15. Exact rational arithmetic unless a test says otherwise.
Builds on tests/test_rigid_vi_three.py, tests/test_rigid_vi_nonabelian.py and
tests/test_rigid_diag_colour.py (same model data, embeddings and exact hypercharge search).

1. The mirror symmetries of class VI are exact. Write a charge q in the basis (19 simple roots of
   SU(7) x SU(6)_1 x SU(6)_2 x SU(2)^3, 3 vectors u_m orthogonal to all roots). The map that
   swaps the coordinates of the two SU(6) chains (index by index) and fixes the u_m is an
   isometry of the charge space that maps the 436 massless states onto themselves, multiplets
   onto multiplets, and fixes the FI vector L. So does the swap of SU(2)_b and SU(2)_c. (Neither
   preserves the twist labels: they are symmetries of the charge spectrum, i.e. of everything a
   D-term, family-number or stabiliser argument uses, not necessarily of the superpotential.) They
   send every SU(3)_C x SU(2)_L embedding literally (root by root) to its mirror: A5 <-> A6,
   B6 <-> B7, S1 -> S2, S3, S4, C1 <-> C4, C2 <-> C3, D1 <-> D2, and the diagonal-colour pairs.
2. A gluing criterion (exact): if a root generator X of G with nonzero SU(3) x SU(2) weight, not
   itself in H, moves no Y-neutral H-invariant field, it annihilates every vev of every vacuum with
   this Y, and an extra charged gauge boson survives. _glued_search finds every Y in a Weyl chamber
   of the centraliser that gives three SM families and passes all these conditions (no bound on
   k_Y, any vevs). For the diagonal-colour subgroups #7 and #22 it finds none.
3. A5: the (6_1, 6_2) glue fields CAN be Y-neutral (the suggested lemma is false); for the known
   A5 hypercharge four SU(6)_2 doublet generators survive at every point instead.
4. The leptoquark bound of the diagonal-colour note holds pointwise (common annihilator).
5. S1 in a test with exact rational invariants (three exact cores + float MILP).
"""

import functools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_family_number as tf  # noqa: E402
import test_rigid_vi_nonabelian as vn  # noqa: E402
import test_rigid_vi_three as vt  # noqa: E402

# Weak blocks (factor, first index, size) of the class-VI three-family subgroups with colour in
# SU(7) (agents/opus-5.5-high/rigid/vi_three/{embs,spin1}.py). Size 2: a doublet block (a root);
# size 3: a spin-1 block.
_BLOCKS = {
    "A1": ((2, 0, 2), (4, 0, 2), (5, 0, 2)), "A2": ((1, 0, 2), (4, 0, 2), (5, 0, 2)),
    "A3": ((2, 0, 2), (2, 2, 2), (2, 4, 2)), "A4": ((1, 0, 2), (1, 2, 2), (1, 4, 2)),
    "A5": ((1, 0, 2), (2, 0, 2), (2, 2, 2)), "A6": ((1, 0, 2), (1, 2, 2), (2, 0, 2)),
    "B1": ((0, 3, 2), (2, 0, 2), (5, 0, 2)), "B2": ((0, 3, 2), (2, 0, 2), (4, 0, 2)),
    "B3": ((0, 3, 2), (2, 0, 2), (2, 2, 2), (2, 4, 2), (4, 0, 2), (5, 0, 2)),
    "B4": ((0, 3, 2), (1, 0, 2), (5, 0, 2)), "B5": ((0, 3, 2), (1, 0, 2), (4, 0, 2)),
    "B6": ((0, 3, 2), (1, 0, 2), (2, 0, 2), (2, 2, 2), (4, 0, 2), (5, 0, 2)),
    "B7": ((0, 3, 2), (1, 0, 2), (1, 2, 2), (2, 0, 2), (4, 0, 2), (5, 0, 2)),
    "B8": ((0, 3, 2), (1, 0, 2), (1, 2, 2), (1, 4, 2), (4, 0, 2), (5, 0, 2)),
    "S1": ((2, 0, 2), (2, 2, 3), (3, 0, 2), (5, 0, 2)),
    "S2": ((2, 0, 2), (2, 2, 3), (3, 0, 2), (4, 0, 2)),
    "S3": ((1, 0, 2), (1, 2, 3), (3, 0, 2), (5, 0, 2)),
    "S4": ((1, 0, 2), (1, 2, 3), (3, 0, 2), (4, 0, 2)),
    "C1": ((0, 3, 3), (1, 0, 2), (2, 0, 3), (2, 3, 3), (4, 0, 2), (5, 0, 2)),
    "C2": ((0, 3, 3), (1, 0, 3), (2, 0, 2), (2, 2, 3), (4, 0, 2), (5, 0, 2)),
    "C3": ((0, 3, 3), (1, 0, 2), (1, 2, 3), (2, 0, 3), (4, 0, 2), (5, 0, 2)),
    "C4": ((0, 3, 3), (1, 0, 3), (1, 3, 3), (2, 0, 2), (4, 0, 2), (5, 0, 2)),
    "D1": ((0, 3, 2), (0, 5, 2), (1, 0, 2), (1, 2, 2), (2, 0, 2), (2, 2, 3), (3, 0, 2)),
    "D2": ((0, 3, 2), (0, 5, 2), (1, 0, 2), (1, 2, 3), (2, 0, 2), (2, 2, 2), (3, 0, 2)),
}
_COLOUR = ((0, 0, 1), (0, 1, 2))  # colour: the SU(3) on indices 0-2 of SU(7), in every subgroup


# ------------------------------------------------------------------ the mirror maps
@functools.lru_cache(maxsize=1)
def _basis():
    """(basis, inverse): the 19 simple roots along the chains, then 3 vectors orthogonal to all
    roots; inverse[k] gives the k-th coordinate of a charge."""
    chains = vt._data()[3]
    simple = [a for ch in chains for a in ch]
    u = vt._nullspace([list(vt._qg(a)) for a in simple], 22)
    basis = [tuple(F(x) for x in b) for b in simple + [tuple(x) for x in u]]
    assert len(basis) == 22
    rows = [[basis[k][i] for k in range(22)] + [F(int(i == j)) for j in range(22)]
            for i in range(22)]
    R, piv = vt._rref(rows, 44)
    assert piv == list(range(22))
    return basis, [r[22:] for r in R]


def _sigma(swap6, swapbc):
    """The linear map on charges: swap the SU(6)_1 and SU(6)_2 chains (swap6) and/or the SU(2)_b
    and SU(2)_c roots (swapbc), index by index; identity on the orthogonal complement."""
    chains = vt._data()[3]
    basis, inv = _basis()
    perm = [0, 2, 1] if swap6 else [0, 1, 2]
    perm += [3, 5, 4] if swapbc else [3, 4, 5]
    offs = [0]
    for ch in chains:
        offs.append(offs[-1] + len(ch))
    img = list(range(22))
    for f, ch in enumerate(chains):
        for i in range(len(ch)):
            img[offs[f] + i] = offs[perm[f]] + i

    def s(q):
        x = [sum(inv[k][i] * q[i] for i in range(22) if q[i]) for k in range(22)]
        y = [F(0)] * 22
        for k in range(22):
            y[img[k]] = x[k]
        return tuple(sum(basis[k][i] * y[k] for k in range(22) if y[k]) for i in range(22))

    return s, perm


def _mirror_blocks(blocks, perm):
    return tuple(sorted((perm[f], i, k) for f, i, k in blocks))


# ------------------------------------------------------------------ tests
def test_class_vi_mirror_symmetries_are_exact():
    """Exact. Both maps (and their product) are isometries of the charge space (Gram matrix of the
    invariant lattice), map the 436 massless states onto themselves and multiplets onto multiplets,
    fix L, and map the root (f, i, j) to (perm f, i, j). So they intertwine the whole G-module
    (all D-term, family-number and stabiliser data) and send each H-embedding root by root to its
    mirror: the 24 subgroups of class VI with colour in SU(7) fall into the orbits
    {A1,A2} {A3,A4} {A5,A6} {B1,B2,B4,B5} {B3,B8} {B6,B7} {S1,S2,S3,S4} {C1,C4} {C2,C3} {D1,D2}."""
    states, _, L, _ = vt._data()
    msets = {frozenset(m) for m in vt._multiplets()}
    ro = vt._root_of()
    unit = [tuple(F(int(i == j)) for j in range(22)) for i in range(22)]
    orbits = {k: {k} for k in _BLOCKS}
    canon = {_mirror_blocks(b, list(range(6))): k for k, b in _BLOCKS.items()}
    for swap6, swapbc in ((True, False), (False, True), (True, True)):
        s, perm = _sigma(swap6, swapbc)
        su = [s(x) for x in unit]
        assert all(vt._ip(su[i], su[j]) == vt._ip(unit[i], unit[j])
                   for i in range(22) for j in range(i, 22))
        img = {q: s(q) for q in states}
        assert set(img.values()) == set(states)
        assert all(frozenset(img[q] for q in m) in msets for m in msets)
        assert s(L) == L
        for (f, i, j), r in ro.items():
            assert s(r) == ro[(perm[f], i, j)]
        for k, b in _BLOCKS.items():
            orbits[k].add(canon[_mirror_blocks(b, perm)])
        assert s(ro[_COLOUR[0]]) == ro[_COLOUR[0]] and s(ro[_COLOUR[1]]) == ro[_COLOUR[1]]
    assert {frozenset(o) for o in orbits.values()} == {
        frozenset(x) for x in ({"A1", "A2"}, {"A3", "A4"}, {"A5", "A6"}, {"B1", "B2", "B4", "B5"},
                               {"B3", "B8"}, {"B6", "B7"}, {"S1", "S2", "S3", "S4"},
                               {"C1", "C4"}, {"C2", "C3"}, {"D1", "D2"})}
    # twist labels are not preserved (symmetry of the charge spectrum only)
    s, _ = _sigma(True, False)
    assert Counter(states[q][0] != states[s(q)][0] for q in states)[True] == 96


# ------------------------------------------------------------------ exact spin-1 embeddings
class _Blocks(vt._Embedding):
    """H = SU(3)_C x SU(2)_L with SU(2)_L the diagonal of blocks (f, i, k): k = 2 a doublet,
    k = 3 a spin-1 block. A spin-1 block needs J+ = sqrt2 (E_1 + E_2). Conjugating by a torus
    element of G turns (J+, J-) into J+ = sum of all block E's, J- = sum F_doublet
    + 2 sum F_triplet, which is rational. The torus element preserves every weight space, so the
    t'-weights of the H-invariants, their number, the centraliser roots and every stabiliser
    dimension are unchanged. The weak roots of a spin-1 block are listed twice in wk, so that
    sum_r <q, r> = 2 T3."""

    def __init__(self, blocks):
        ro = vt._root_of()
        self.col = [ro[c] for c in _COLOUR]
        self.jp, self.jm, self.wk = [], [], []
        for f, i, k in blocks:
            rs = [ro[(f, i + a, i + a + 1)] for a in range(k - 1)]
            self.jp += [(r, F(1)) for r in rs]
            self.jm += [(vt._neg(r), F(1 if k == 2 else 2)) for r in rs]
            self.wk += rs if k == 2 else rs + rs
        self.t = vt._nullspace([list(vt._qg(r)) for r in self.col + self.wk], 22)
        self.L = self.tc(vt._data()[2])

    def invariants(self, qs):
        ops = [[(r, F(1))] for c in self.col for r in (c, vt._neg(c))] + [self.jp, self.jm]
        rows = {}
        for o, op in enumerate(ops):
            for a, q in enumerate(qs):
                for r, cf in op:
                    for q2, c in vt._E(r, {q: F(1)}).items():
                        rows.setdefault((o, q2), [F(0)] * len(qs))[a] += cf * c
        return vt._nullspace(list(rows.values()), len(qs))


# S1: three exact cores (indices into _Blocks(S1).eff) and the simple roots of its centraliser
# (44 roots), as roots (f, i, j) of G whose t'-projection is the simple root.
_CORES_S1 = ((8, 23), (8, 17), (13, 28))
_SIMPLE_S1 = ((0, 3, 4), (0, 4, 5), (0, 5, 6), (1, 0, 1), (1, 1, 2), (1, 2, 3), (1, 3, 4),
              (1, 4, 5), (4, 1, 0))


def _fi_milp(emb, groups, simple, cores, kmax=100.0):
    """The float MILP of test_b6_no_hypercharge_compatible_with_the_fi_term (vi_nonabelian):
    Y in t' (orthonormal coordinates, k_Y <= kmax), a Y-neutral support carrying the FI term, the
    first moments of three families, the Weyl chamber, no-good cuts on the Weyl orbits of the
    exact cores. Returns the scipy status (2 = infeasible)."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    D, n = len(emb.t), len(emb.eff)
    M = 2 * kmax ** 0.5 + 2
    gram = np.array([[float(vt._ip(a, b)) for b in emb.t] for a in emb.t])
    B = np.linalg.inv(np.linalg.cholesky(gram))

    def crow(r):
        return B @ np.array([float(x) for x in r])

    lams = [emb.tc(vt._root_of()[t]) for t in simple]
    cuts = set()
    for core in cores:
        cuts |= vn._weyl_orbit(emb, core, lams)
    nv = D + 2 * n
    rows, lo, hi = [], [], []

    def add(u=None, w=None, z=None, lo_=-np.inf, hi_=np.inf):
        r = np.zeros(nv)
        if u is not None:
            r[:D] = u
        for i, x in (w or {}).items():
            r[D + i] = x
        for i, x in (z or {}).items():
            r[D + n + i] = x
        rows.append(r)
        lo.append(lo_)
        hi.append(hi_)

    for row, rhs in vn._moment_rows(groups, D):
        add(u=crow(row), lo_=float(rhs), hi_=float(rhs))
    for j in range(D):
        add(w={i: float(emb.eff[i][1][j]) for i in range(n)}, lo_=-float(emb.L[j]),
            hi_=-float(emb.L[j]))
    for i in range(n):
        mu = crow(emb.eff[i][1])
        add(u=mu, z={i: M}, hi_=M)
        add(u=-mu, z={i: M}, hi_=M)
        add(w={i: 1.0}, z={i: -1e4}, hi_=0.0)
    for lam in lams:
        add(u=crow(lam), lo_=0.0)
    for cut in cuts:
        add(z={i: 1.0 for i in cut}, hi_=len(cut) - 1.0)
    umax = (kmax / 2) ** 0.5
    res = milp(np.r_[np.zeros(D + n), np.ones(n)],
               constraints=[LinearConstraint(np.array(rows), lo, hi)],
               integrality=np.r_[np.zeros(D + n), np.ones(n)],
               bounds=Bounds(np.r_[np.full(D, -umax), np.zeros(2 * n)],
                             np.r_[np.full(D, umax), np.full(n, np.inf), np.ones(n)]),
               options=dict(time_limit=120))
    return res.status


def _groups_of(states, shape, tc):
    """Net (dominant shape, t'-weight, multiplicity) over all massless states."""
    P = Counter()
    for q in states:
        s, mu = shape(q), tc(q)
        P[(s, mu)] += 1
        P[(tuple(-x for x in s), vt._neg(mu))] -= 1
    return [(s, mu, n) for (s, mu), n in P.items() if n and min(s) >= 0]


def test_s1_no_hypercharge_compatible_with_the_fi_term():
    """S1 (and its mirrors S2-S4): weak SU(2)_L = diag(doublet of SU(6)_2, spin-1 block of SU(6)_2,
    SU(2)_a, SU(2)_c). With the exact rational invariants of _Blocks: 65 effective fields on a
    15-dimensional t'. Each of the three cores (two fields each) admits no Y with three SM families
    (exact depth-first search, exhausted). The float MILP (Y with k_Y <= 100, Y-neutral FI support,
    first moments, Weyl chamber of the centraliser, cuts on the Weyl orbits of the cores) is
    infeasible: no S1 vacuum, abelian or not, has a hypercharge with k_Y <= 100. Status
    `numerical` (float MILP; the cores are exact)."""
    emb = _Blocks(_BLOCKS["S1"])
    D = len(emb.t)
    assert (D, len(emb.eff)) == (15, 65)
    lams = [emb.tc(vt._root_of()[t]) for t in _SIMPLE_S1]
    assert all(any(x) for x in lams)
    groups = _groups_of(vt._data()[0], lambda q: vn._shape(emb, q), emb.tc)
    for core in _CORES_S1:
        sols, done = vn._ysearch(groups, D, [[*emb.eff[i][1], F(0)] for i in core])
        assert done and not sols, core
    assert _fi_milp(emb, groups, _SIMPLE_S1, _CORES_S1) == 2


# ------------------------------------------------------------------ the gluing criterion
def _gammas(eff, roots, move):
    """For each root X (a list), Gamma_X = the effective fields whose invariant vector X moves."""
    return [frozenset(k for k, (_, _, v) in enumerate(eff) if move(r, v)) for r in roots]


def _meets_chamber(R, piv, D, lams):
    """Does the affine space {c : R c = rhs} (exact rref, rhs in the last column) meet the cone
    {lam . c >= 0}? A float LP proposes a Farkas vector; 'no' is returned only when that vector,
    re-solved exactly on its support, is a valid certificate (else 'maybe', i.e. True)."""
    import numpy as np
    from scipy.optimize import linprog

    c0 = [F(0)] * D
    for row, p in zip(R, piv, strict=True):
        c0[p] = row[D]
    N = []
    for f in (j for j in range(D) if j not in piv):
        v = [F(0)] * D
        v[f] = F(1)
        for row, p in zip(R, piv, strict=True):
            v[p] = -row[f]
        N.append(v)
    M = [[sum(lam[k] * v[k] for k in range(D)) for v in N] for lam in lams]  # M t >= b
    b = [-sum(lam[k] * c0[k] for k in range(D)) for lam in lams]
    if not N:
        return all(x <= 0 for x in b)
    m = len(lams)
    A = np.array([[float(M[i][j]) for i in range(m)] for j in range(len(N))]
                 + [[float(x) for x in b]])
    res = linprog(np.ones(m), A_eq=A, b_eq=np.r_[np.zeros(len(N)), 1.0],
                  bounds=[(0, None)] * m, method="highs")
    if res.status != 0:
        return True
    J = [i for i in range(m) if res.x[i] > 1e-9]
    rows = [[M[i][j] for i in J] + [F(0)] for j in range(len(N))] + [[b[i] for i in J] + [F(1)]]
    RR, pv = vt._rref(rows, len(J) + 1)
    if len(J) in pv or len(pv) < len(J):
        return True
    y = [F(0)] * len(J)
    for row, p in zip(RR, pv, strict=True):
        y[p] = row[-1]
    if not all(x >= 0 for x in y):
        return True
    # y >= 0, y.M = 0, y.b = 1: then 0 = y.(M t) >= y.b = 1 for any t, a contradiction
    assert all(sum(y[a] * M[i][j] for a, i in enumerate(J)) == 0 for j in range(len(N)))
    assert sum(y[a] * b[i] for a, i in enumerate(J)) == 1
    return False


def _glued_search(groups, D, mus, gammas, lams, limit=200000):
    """Exact. Every Y in t' such that
    (a) the net chiral content is exactly n SM families plus vector-like pairs (the depth-first
        logic of test_rigid_vi_nonabelian._ysearch: each net (shape, t'-weight) group takes an SM
        value of its shape or cancels an opposite-sign group of the same shape);
    (b) every Gamma in `gammas` contains a Y-neutral field (mu . c = 0);
    (c) Y lies in the closed Weyl chamber {lam . c >= 0} (pruning certified by _meets_chamber).
    Branches on the disjunction, (a) or (b), with fewest live options. Returns (solutions as exact
    rref systems, node count); asserts that the node limit was not reached."""
    target0 = vn._target()
    Z, T1 = Counter(), Counter()
    for s, _, n in groups:
        Z[s] += n
    for (s, y), n in target0.items():
        T1[s] += n * y
    sign, nf = (1 if Z[(1, 0, 1)] > 0 else -1), abs(Z[(1, 0, 1)])
    base = []
    for s in set(s for s, _, _ in groups) | set(T1):
        row = [F(0)] * D
        for s2, mu, n in groups:
            if s2 == s:
                row = [x + n * y for x, y in zip(row, mu, strict=True)]
        base.append(row + [sign * nf * T1.get(s, 0)])
    tvals = defaultdict(set)
    for s, y in target0:
        tvals[s].add(y)
    target = {k: sign * nf * v for k, v in target0.items()}
    sets = sorted(set(gammas), key=len)
    sols, seen, nodes = [], set(), [0]

    def normal(mu, R, piv):
        v, acc = list(mu), F(0)
        for row, p in zip(R, piv, strict=True):
            if v[p]:
                f = v[p]
                acc += f * row[D]
                v = [x - f * y for x, y in zip(v, row[:D], strict=True)]
        return tuple(v), acc

    def rec(rows):
        R, piv = vt._rref(rows, D + 1)
        key = tuple(map(tuple, R))
        if D in piv or key in seen:
            return
        seen.add(key)
        nodes[0] += 1
        assert nodes[0] <= limit
        if not _meets_chamber(R, piv, D, lams):
            return
        nm = [normal(m, R, piv) for m in mus]
        best_h = None
        for G in sets:
            if any(not any(nm[k][0]) and nm[k][1] == 0 for k in G):
                continue
            cand = [k for k in G if any(nm[k][0])]
            if not cand:
                return
            if best_h is None or len(cand) < len(best_h):
                best_h = cand
        merged = Counter()
        for s, mu, n in groups:
            merged[(s, *normal(mu, R, piv))] += n
        merged = [(k, n) for k, n in merged.items() if n]
        bys = defaultdict(list)
        for k, n in merged:
            bys[k[0]].append((k, n))
        best_f = None
        for (s, res, acc), n in merged:
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2 != (s, res, acc)]
            if not any(res):
                if acc in tvals[s] or any(any(k2[1]) for k2 in partners):
                    continue
                return
            opts = [[*res, t - acc] for t in tvals[s]]
            opts += [[a - b for a, b in zip(res, k2[1], strict=True)] + [k2[2] - acc]
                     for k2 in partners]
            if best_f is None or len(opts) < len(best_f):
                best_f = opts
        if best_f is None:
            if {(k[0], k[2]): n for k, n in merged} != target:
                return
            if best_h is None:
                sols.append(R)
                return
        if best_h is not None and (best_f is None or len(best_h) <= len(best_f)):
            for k in best_h:
                rec(R + [[*mus[k], F(0)]])
        else:
            for row in best_f:
                rec(R + [row])

    rec(base)
    return sols, nodes[0]


def test_a5_glue_fields_can_be_neutral_but_su6_doublets_survive_pointwise():
    """Exact. The suggested lemma "three families force the (6_1, 6_2) glue fields to carry Y != 0"
    is false: the SU(2) of the SU(6)_1 block (root (1, 0, 1)) moves exactly two effective fields,
    the epsilon-contractions in the (6_1, 6_2) link multiplet, and the known A5 hypercharge of
    test_rigid_vi_nonabelian makes both Y-neutral. What survives instead is pointwise: the four
    SU(6)_2 root generators (2, 0, 4), (2, 2, 4) (Y = -1/2) and (2, 0, 5), (2, 2, 5) (Y = +1/2)
    annihilate every Y-neutral H-invariant vector one by one, so they fix every point of the
    Y-neutral span: every vacuum with this Y keeps weak doublets of W'-like gauge bosons (a
    statement for all points, sharper than the generic-point stabiliser of the earlier test)."""
    emb = vt._Embedding(vt._WEAK["A5"])
    Y = vt._v(vn._Y_A5)
    ro = vt._root_of()
    (glue,) = _gammas(emb.eff, [ro[(1, 0, 1)]], lambda r, v: vt._E(r, v))
    assert len(glue) == 2 and {emb.eff[k][0] for k in glue} == {emb.eff[min(glue)][0]}
    assert all(vt._ip(next(iter(emb.eff[k][2])), Y) == 0 for k in glue)
    W = [v for _, _, v in emb.eff if vt._ip(next(iter(v)), Y) == 0]
    assert len(W) == 63
    for t, y in (((2, 0, 4), F(-1, 2)), ((2, 2, 4), F(-1, 2)), ((2, 0, 5), F(1, 2)),
                 ((2, 2, 5), F(1, 2))):
        r = ro[t]
        assert vn._shape(emb, r) == (0, 0, 1) and vt._ip(r, Y) == y
        assert all(not vt._E(r, v) for v in W)


# One hypercharge of the leptoquark pair of notes/rigid-diag-colour.md section 4.3 (2) (colour
# diag(3bar of SU(7), 3bar of SU(6)_2), weak a root of SU(7); n = 3, k_Y = 10/3).
_Y_LQ = "0 1/2 0 0 -1/2 1/2 0 1/6 0 0 0 0 1 -1/3 0 1 0 -7 6 -1/2 -1 1/2"


def test_diagonal_colour_leptoquark_bound_is_pointwise():
    """Exact. For the GG-like pair (test_rigid_diag_colour._EGG), this Y gives exactly three SM
    families with sin^2 theta_W = 1/(1 + 10/3) = 3/13. A colour triplet of generators (H-weight
    (1, 0, 0)) annihilates each of the 71 Y-neutral H-invariant vectors separately, so it fixes
    every point of their span; with reductivity, every vacuum keeping this Y keeps 3 + 3bar
    leptoquark gauge bosons. (Scratch: the same holds for all 18 Y found in each of the two
    mirror subgroups, and the (3, 2) X-boson bound of the other pair is pointwise as well.)"""
    import test_rigid_diag_colour as tdc
    import test_rigid_vi_u1 as vu

    H = tdc._H("VI", tdc._EGG)
    y = vt._v(_Y_LQ)
    assert all(vt._ip(r, y) == 0 for r in H.roots)
    net = Counter()
    for q in tdc._states("VI"):
        t = H.tau(q)
        k = (t[0], t[1], F(t[2], 2), vt._ip(q, y))
        net[k] += 1
        net[tuple(-x for x in k)] -= 1
    net = {k: m for k, m in net.items() if m > 0 and any(k)}
    assert net in ({k: 3 * m for k, m in vu._targets(1)[s].items()} for s in (0, 1))
    assert 2 * vt._ip(y, y) == F(10, 3)
    W = [v for _, _, v in H.eff if vt._ip(next(iter(v)), y) == 0]
    assert len(W) == 71
    _, common = tdc._stabiliser(H, W, common=True)
    assert common.get((1, 0, 0), 0) >= 1


def _diag_setup(emb):
    """Exact data of a diagonal-colour embedding (test_rigid_diag_colour._H): groups, t'-weights
    of the effective fields, and Gamma_X for every root X of G with nonzero H-weight that is not
    itself a generator of H (a root is one only for a single colour block or a single weak
    doublet block)."""
    import test_rigid_diag_colour as tdc

    H = tdc._H("VI", emb)
    groups = _groups_of(tdc._states("VI"), lambda q: tuple(int(x) for x in H.tau(q)), H.tc)
    own = set()
    if len(H.ops[0]) == 1:
        a, b = H.ops[0][0], H.ops[1][0]
        own |= {a, b, vt._add(a, b)}
    if len(H.ops[2]) == 1:
        own.add(H.ops[2][0])
    own |= {vt._neg(r) for r in own}
    roots = [r for r in vt._root_index()
             if r not in own and any(int(vt._ip(r, h)) for h in H.h)]
    gam = _gammas(H.eff, roots, lambda r, v: tdc._E("VI", r, v))
    return H, groups, gam


_SIMPLE_D7 = ((0, 0, 1), (1, 0, 1), (1, 1, 2), (1, 2, 3), (2, 0, 3), (3, 0, 1), (4, 1, 0))


# Diagonal-colour three-family subgroups of class VI left open in notes/rigid-diag-colour.md
# section 4.3, with the simple roots of their centraliser (roots (f, i, j) of G whose
# t'-projection is the simple root). Mirror partners: #22 <-> #23 (SU(6)_1 <-> SU(6)_2);
# #7 <-> #8 (SU(2)_b <-> SU(2)_c), #14, #15 (and SU(6) swap).
def _diag_open():
    import test_rigid_diag_colour as tdc

    _1, _3, _3B, _D = tdc._1, tdc._3, tdc._3B, tdc._D
    return {
        22: (tdc._emb(f0=(_1, _3B, _3B), f1=(_1, _1, _1, _3B), f2=(_1, _D, _3)),
             ((0, 1, 4), (1, 0, 1), (1, 1, 2), (3, 0, 1), (4, 0, 1), (5, 0, 1))),
        7: (tdc._emb(f0=(_1, _1, _D, _3B), f1=(_1,) * 4 + (_D,), f2=(_3B, _3B), f5=(_D,)),
            _SIMPLE_D7),
    }


def test_open_diagonal_colour_subgroups_have_no_glued_hypercharge():
    """Exact, no bound on k_Y, any vevs (abelian or not). Two three-family subgroups:
    - #22: colour diag(3bar, 3bar of SU(7), 3bar of SU(6)_1, 3 of SU(6)_2), k3 = 4; weak = a
      doublet of SU(6)_2;
    - #7: colour diag(3bar of SU(7), 3bar + 3bar of SU(6)_2); weak = diag of doublets in SU(7),
      SU(6)_1 and SU(2)_c.
    For neither does any Y in t' give three SM families and make some field of every Gamma_X
    Y-neutral. If a root generator X (nonzero H-weight, not in H) moves no Y-neutral H-invariant
    field, it annihilates every vev of every vacuum keeping H x U(1)_Y, so an extra gauge boson
    charged under SU(3) x SU(2) survives (reductive stabiliser of a D-flat point). Y may be taken
    in a closed Weyl chamber of the centraliser: all conditions are invariant under it. With the
    mirrors (test_class_vi_mirror_symmetries_are_exact) this settles #22, #23, #7, #8, #14, #15."""
    ro = vt._root_of()
    for name, (emb, simple) in _diag_open().items():
        n, ok = tf._family_number(tf._net_irreps(tf._fields(vt._A)), emb)
        assert ok and abs(n) == 3, name
        H, groups, gam = _diag_setup(emb)
        lams = [H.tc(ro[t]) for t in simple]
        assert all(any(x) for x in lams)
        sols, nodes = _glued_search(groups, len(H.t), [mu for _, mu, _ in H.eff], gam, lams)
        assert sols == [], name
