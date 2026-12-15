"""Class VI with colour in SU(7): can non-abelian (multi-component) vevs give the Standard Model?
(notes/rigid-vi-nonabelian.md)

opus-5.5-high, 2026-12-15. Builds on tests/test_rigid_vi_three.py (same model data and embeddings).

A vacuum that keeps SU(3)_C x SU(2)_L x U(1)_Y needs:
- a hypercharge Y in the centraliser of H = SU(3)_C x SU(2)_L; up to conjugation by the compact
  centraliser (which maps D-flat points to D-flat points and fixes the FI term), Y lies in t', the
  Cartan of the commutant;
- every vev H-invariant and Y-neutral. Its Cartan D-term is sum |z_i|^2 mu_i over the t'-weights
  of the Y-neutral effective fields, so -L must lie in the cone of those mu_i: this is necessary
  for any vacuum, abelian or not;
- Y must give exactly three SM families as net chiral content (exact depth-first search);
- the unbroken group contains the stabiliser of a generic point of the Y-neutral H-invariant span.

1. B6: no hypercharge with k_Y = 2|Y|^2 <= 100 passes the first two conditions. A MILP on
   (Y, support) with the first-moment equations, the FI cone, the Weyl chamber of the
   centraliser and 17 exact "cores" (Y-neutral sets that admit no SM hypercharge, each closed
   under the Weyl group) is infeasible. Float MILP: status `numerical`; the cores are exact.
2. A5: such a Y exists (k_Y = 11/3, so sin^2 theta_W = 3/(3 + 11/3) = 9/20, 63 Y-neutral fields, FI
   in the cone). The FI term needs non-abelian vevs there (no conflict-free support). The stabiliser
   of a generic Y-neutral invariant point has dimension 27: besides SU(3) x SU(2) x U(1)_Y x U(1) it
   keeps two more SU(2)_L triplets and four SU(2)_L doublets with Y = +-1/2. These charged W'-like
   gauge bosons stay massless in every vacuum with this Y.
"""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_family_number as tf  # noqa: E402
import test_rigid_vi_three as vt  # noqa: E402

# Exact cores of B6 (indices into _Embedding.eff): no Y with three SM families kills all of them.
_CORES_B6 = (
    (17, 21, 78), (20, 78, 80), (17, 20, 80), (17, 18, 78), (16, 19, 80), (16, 21, 78),
    (15, 16, 80), (16, 29, 30), (15, 44, 56, 78), (17, 41, 53, 78), (20, 29, 30),
    (15, 44, 49, 51, 55, 80), (28, 78, 81), (29, 78, 79), (16, 17, 80), (15, 63, 64, 80),
    (16, 17, 78),
)
# Simple roots of the centraliser of H in B6 (SU(4) x SU(2)^4 x U(1)^7), as roots (factor, i, j)
# of G whose t'-projection is the simple root.
_SIMPLE_B6 = ((0, 5, 6), (1, 2, 3), (1, 3, 5), (1, 5, 4), (2, 0, 2), (2, 4, 5), (3, 0, 1))

# A5 hypercharge candidate (charge vector; the charge of a state q is <q, Y>).
_Y_A5 = "0 0 5/6 1 -2/3 0 1/6 1/2 -1 1 0 0 0 0 -1/2 4/3 1/6 -5/3 4/3 0 11/6 0"

_SM = {((1, 0, 1), F(1, 6)): 1, ((0, 1, 0), F(-2, 3)): 1, ((0, 1, 0), F(1, 3)): 1,
       ((0, 0, 1), F(-1, 2)): 1, ((0, 0, 0), F(1)): 1}


def _target():
    T = Counter()
    for (s, y), n in _SM.items():
        T[(s, y)] += n
        T[((s[1], s[0], s[2]), -y)] -= n
    return {k: v for k, v in T.items() if v}


def _shape(emb, q):
    return (int(vt._ip(q, emb.col[0])), int(vt._ip(q, emb.col[1])),
            int(sum(vt._ip(q, w) for w in emb.wk)))


def _groups(emb):
    """Net (dominant shape, t'-weight, multiplicity) over all massless states."""
    P = Counter()
    for q in vt._data()[0]:
        s, mu = _shape(emb, q), emb.tc(q)
        P[(s, mu)] += 1
        P[(tuple(-x for x in s), vt._neg(mu))] -= 1
    return [(s, mu, n) for (s, mu), n in P.items() if n and min(s) >= 0]


def _ysearch(groups, D, rows, limit=5000):
    """Exact depth-first hypercharge search on Y = sum c_k t'_k (as survey.hypercharge_search):
    every net (shape, weight) group gets an SM value of its shape or the value of an opposite-sign
    group of the same shape; leaves are checked weight by weight. rows: extra linear equations
    [coefficients..., rhs] on c. Returns (solutions, exhausted)."""
    target0 = _target()
    Z, ZT, T1 = Counter(), Counter(), Counter()
    for s, _, n in groups:
        Z[s] += n
    for (s, y), n in target0.items():
        ZT[s] += n
        T1[s] += n * y
    q = Z[(1, 0, 1)]
    sign, nf = (1 if q > 0 else -1), abs(q)
    assert {k: v for k, v in Z.items() if v} == {k: sign * nf * v for k, v in ZT.items() if v}
    base = [list(r) for r in rows]
    for s in set(s for s, _, _ in groups) | set(T1):
        row = [F(0)] * D
        for s2, mu, n in groups:
            if s2 == s:
                row = [x + n * y for x, y in zip(row, mu, strict=True)]
        base.append(row + [sign * nf * T1.get(s, 0)])
    R0, piv0 = vt._rref(base, D + 1)
    if D in piv0:
        return [], True
    tvals = defaultdict(set)
    for s, y in target0:
        tvals[s].add(y)
    target = {k: sign * nf * v for k, v in target0.items()}
    sols, seen, calls = [], set(), [0]

    def normal(mu, R, piv):
        v, acc = list(mu), F(0)
        for row, p in zip(R, piv, strict=True):
            if v[p]:
                f = v[p]
                acc += f * row[D]
                v = [x - f * y for x, y in zip(v, row[:D], strict=True)]
        return tuple(v), acc

    def rec(R, piv):
        calls[0] += 1
        key = tuple(map(tuple, R))
        if calls[0] > limit or key in seen:
            return
        seen.add(key)
        merged = Counter()
        for s, mu, n in groups:
            merged[(s, *normal(mu, R, piv))] += n
        merged = [(k, n) for k, n in merged.items() if n]
        bys = defaultdict(list)
        for k, n in merged:
            bys[k[0]].append((k, n))
        best = None
        for (s, res, acc), n in merged:
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2 != (s, res, acc)]
            if not any(res):
                if acc in tvals[s] or any(any(k2[1]) for k2 in partners):
                    continue
                return
            opts = [("v", res, acc, t) for t in tvals[s]]
            opts += [("p", res, acc, k2) for k2 in partners]
            if best is None or len(opts) < len(best):
                best = opts
        if best is None:
            if {(k[0], k[2]): n for k, n in merged} == target:
                sols.append(R)
            return
        for kind, res, acc, x in best:
            if kind == "v":
                row = [*res, x - acc]
            else:
                row = [a - b for a, b in zip(res, x[1], strict=True)] + [x[2] - acc]
            RR, pv = vt._rref(R + [row], D + 1)
            if D not in pv:
                rec(RR, pv)

    rec(R0, piv0)
    return sols, calls[0] <= limit


def _weyl_orbit(emb, core, simple):
    """Images of a set of effective fields under the Weyl group of the centraliser, generated by
    the reflections in its simple roots (metric: inverse Gram matrix of the t' basis)."""
    D = len(emb.t)
    gram = [[vt._ip(a, b) for b in emb.t] for a in emb.t]
    inv = [r[D:] for r in vt._rref([gram[i] + [F(int(i == j)) for j in range(D)]
                                    for i in range(D)], 2 * D)[0]]

    def dot(x, y):
        return sum(x[i] * inv[i][j] * y[j] for i in range(D) for j in range(D) if x[i] and y[j])

    key = {(k, mu): i for i, (k, mu, _) in enumerate(emb.eff)}
    start = frozenset((emb.eff[i][0], emb.eff[i][1]) for i in core)
    seen, todo = {start}, [start]
    while todo:
        cur = todo.pop()
        for lam in simple:
            ll = dot(lam, lam)
            img = frozenset((k, tuple(a - 2 * dot(mu, lam) / ll * b
                                      for a, b in zip(mu, lam, strict=True))) for k, mu in cur)
            if img not in seen:
                seen.add(img)
                todo.append(img)
    return {tuple(sorted(key[x] for x in o)) for o in seen}


def _moment_rows(groups, D):
    """First-moment equations: for each shape, sum n (mu . c) = (SM value) x (family sign)."""
    q = sum(n for s, _, n in groups if s == (1, 0, 1))
    T1 = Counter()
    for (s, y), n in _target().items():
        T1[s] += n * y
    rows = []
    for s in set(s for s, _, _ in groups) | set(T1):
        row = [F(0)] * D
        for s2, mu, n in groups:
            if s2 == s:
                row = [x + n * y for x, y in zip(row, mu, strict=True)]
        rows.append((row, q * T1.get(s, 0)))
    return rows


# ------------------------------------------------------------------ tests
def test_b6_cores_admit_no_hypercharge():
    """Exact. Requiring the first B6 core to be Y-neutral leaves no Y with three SM families:
    the depth-first search is exhausted with no solution."""
    emb = vt._Embedding(vt._WEAK["B6"])
    D = len(emb.t)
    groups = _groups(emb)
    for core in (_CORES_B6[0],):  # the others: scratch ycone.py (the same exact search)
        rows = [[*emb.eff[i][1], F(0)] for i in core]
        sols, done = _ysearch(groups, D, rows)
        assert done and not sols, core


def test_b6_no_hypercharge_compatible_with_the_fi_term():
    """Float MILP (scipy HiGHS), status `numerical`. Variables: Y in orthonormal coordinates u of t'
    (|u_k| <= sqrt(k_max / 2), k_max = 100), w_i >= 0, z_i binary (z_i = 1 forces <mu_i, Y> = 0;
    w_i > 0 needs z_i = 1). Constraints: sum w_i mu_i = -L; the first-moment equations of three SM
    families; Y in the Weyl chamber of the centraliser (its simple roots pair with Y >= 0); and
    no-good cuts on every Weyl image of the 17 exact cores. Infeasible: no B6 vacuum, abelian or
    not, has a hypercharge with k_Y <= 100. (|<q, Y>| <= sqrt(k_Y) for every massless q, since
    q^2 <= 2, so the big-M is valid.)"""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    emb = vt._Embedding(vt._WEAK["B6"])
    D, n = len(emb.t), len(emb.eff)
    groups = _groups(emb)
    kmax = 100.0
    M = 2 * kmax ** 0.5 + 2
    gram = np.array([[float(vt._ip(a, b)) for b in emb.t] for a in emb.t])
    B = np.linalg.inv(np.linalg.cholesky(gram))  # c = B^T u

    def crow(r):
        return B @ np.array([float(x) for x in r])

    ro = vt._root_of()
    simple = [emb.tc(ro[t]) for t in _SIMPLE_B6]
    cuts = set()
    for core in _CORES_B6:
        cuts |= _weyl_orbit(emb, core, simple)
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

    for row, rhs in _moment_rows(groups, D):
        add(u=crow(row), lo_=float(rhs), hi_=float(rhs))
    for j in range(D):
        add(w={i: float(emb.eff[i][1][j]) for i in range(n)}, lo_=-float(emb.L[j]),
            hi_=-float(emb.L[j]))
    for i in range(n):
        mu = crow(emb.eff[i][1])
        add(u=mu, z={i: M}, hi_=M)
        add(u=-mu, z={i: M}, hi_=M)
        add(w={i: 1.0}, z={i: -1e4}, hi_=0.0)
    for lam in simple:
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
    assert res.status == 2  # infeasible


def test_a5_hypercharge_with_fi_cancellation_keeps_extra_weak_bosons():
    """Exact (float LP/MILP for the two cone statements). The A5 candidate Y commutes with H, has
    <L, Y> = 0, k_Y = 2|Y|^2 = 11/3, and grades the net chiral content as exactly three SM families
    (the exact search on Y-neutrality of the 9 MILP fields returns this Y). Its 63 Y-neutral
    effective fields have -L in their cone, but no conflict-free FI support: only non-abelian vevs
    could cancel the FI term. Whatever they are, the unbroken group contains the stabiliser of a
    generic point of the Y-neutral H-invariant span, computed exactly and graded by
    (colour, 2T3, Y): dimension 27 = adjoint of SU(3) x SU(2) + 2 singlets (Y and one hidden U(1))
    + 2 more SU(2)_L triplets + 4 SU(2)_L doublets with Y = +-1/2. These are SM-charged gauge
    bosons (electric charges 0, +-1), so no vacuum with this Y is the Standard Model."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, linprog, milp

    states = vt._data()[0]
    emb = vt._Embedding(vt._WEAK["A5"])
    Y = vt._v(_Y_A5)
    assert all(vt._ip(r, Y) == 0 for r in emb.col + emb.wk)
    assert vt._ip(vt._data()[2], Y) == 0
    assert 2 * vt._ip(Y, Y) == F(11, 3)
    net = Counter()
    for q in states:
        for s in (1, -1):
            sh = tuple(s * x for x in _shape(emb, q))
            net[(sh, s * vt._ip(q, Y))] += s
    dominant = {k: v for k, v in net.items() if v and min(k[0]) >= 0}
    assert dominant == {k: 3 * v for k, v in _target().items()}
    neutral = [i for i, (_, _, v) in enumerate(emb.eff) if vt._ip(next(iter(v)), Y) == 0]
    assert len(neutral) == 63
    A = np.array([[float(x) for x in emb.eff[i][1]] for i in neutral]).T
    b = -np.array([float(x) for x in emb.L])
    assert linprog(np.zeros(len(neutral)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(neutral),
                   method="highs").status == 0
    m = len(neutral)
    pairs = [(a, c) for (a, c) in emb.conflicts() if a in neutral and c in neutral]
    pos = {i: k for k, i in enumerate(neutral)}
    P = np.zeros((len(pairs), 2 * m))
    for t, (a, c) in enumerate(pairs):
        P[t, m + pos[a]] = P[t, m + pos[c]] = 1
    res = milp(np.r_[np.zeros(m), np.ones(m)],
               constraints=[LinearConstraint(np.hstack([A, 0 * A]), b, b),
                            LinearConstraint(np.hstack([np.eye(m), -1e4 * np.eye(m)]), -np.inf, 0),
                            LinearConstraint(P, -np.inf, 1)],
               integrality=np.r_[np.zeros(m), np.ones(m)],
               bounds=Bounds(np.zeros(2 * m), np.r_[np.full(m, np.inf), np.ones(m)]))
    assert res.status == 2
    # generic stabiliser, graded by (a1, a2, 2T3, Y)
    vecs = [{q: c * F(2 * a + 1, 3 * a + 7) for q, c in emb.eff[i][2].items()}
            for a, i in enumerate(neutral)]
    chains = vt._data()[3]
    gens = [("E", r) for r in vt._root_index()]
    gens += [("H", a) for ch in chains for a in ch]
    gens += [("H", tuple(u)) for u in vt._nullspace([list(vt._qg(a)) for ch in chains
                                                     for a in ch], 22)]
    graded = defaultdict(list)
    for g in gens:
        kind, x = g
        w = (0, 0, 0, F(0)) if kind == "H" else (*_shape(emb, x), vt._ip(x, Y))
        graded[w].append(g)
    stab = Counter()
    for w, gs in graded.items():
        rows = {}
        for a, (kind, x) in enumerate(gs):
            for v in vecs:
                if kind == "E":
                    out = vt._E(x, v)
                else:
                    out = {q: c * vt._ip(q, x) for q, c in v.items() if vt._ip(q, x)}
                for q, c in out.items():
                    rows.setdefault(q, [F(0)] * len(gs))[a] += c
        k = len(vt._nullspace(list(rows.values()), len(gs))) if rows else len(gs)
        if k:
            stab[w] = k
    assert sum(stab.values()) == 27
    char = Counter()
    for w, k in stab.items():
        char[w[:3]] += k
    peel = tf._peel(char)
    assert dict(peel) == {(1, 1, 0): 1, (0, 0, 2): 3, (0, 0, 1): 4, (0, 0, 0): 2}
    assert {w[3] for w, k in stab.items() if w[:3] == (0, 0, 1)} == {F(1, 2), F(-1, 2)}
