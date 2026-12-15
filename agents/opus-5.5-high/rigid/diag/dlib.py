# ruff: noqa  -- exploratory scratch (notes/rigid-diag-colour.md); PYTHONPATH=src:tests
"""Library: general (non-regular) embeddings H = SU(3)_C x SU(2)_L of the rigid A8^3 models, given
as tuples of SU(3) x SU(2) representations of the factor fundamentals (test_rigid_family_number
format). H-invariant vectors, the commutant Cartan t', generic stabiliser, exact Y search."""
import functools, itertools, sys
from collections import Counter, defaultdict
from fractions import Fraction as F
sys.path.insert(0, 'tests')
import test_rigid_family_number as tf
import test_rigid_vi_three as v3

SHIFTS = {'V': tf._A_V, 'VI': (2,4,2,2,4,0,0,0,0,0,3,1,2,3,4,5,0,0,1,4,0,0), 'VII': tf._A_VII}
_nullspace, _rref, _neg, _add = v3._nullspace, v3._rref, v3._neg, v3._add


@functools.cache
def data(cls):
    from strings4d.z6ii_flat import left_handed_with_r
    a = SHIFTS[cls]
    lh = left_handed_with_r({k: tf._sector(a, k) for k in (1, 2, 3)})
    states = {}
    for (q, t, r), n in lh.items():
        key = tuple(F(int(x.p), int(x.q)) for x in q)
        assert n == 1 and key not in states
        states[key] = (int(t), tuple(F(int(x.p), int(x.q)) for x in r))
    L = tuple(sum(q[i] for q in states) for i in range(22))
    return states, L


qg, ip, root_index, root_of, occ = v3._qg, v3._ip, v3._root_index, v3._root_of, v3._occ


def E(cls, root, vec):
    states = data(cls)[0]
    f, i, j = root_index()[root]
    out = Counter()
    for q, c in vec.items():
        q2 = _add(q, root)
        if q2 not in states or states[q2] != states[q]:
            continue
        n = occ(q)[f]
        assert n[j] == 1 and n[i] == 0
        out[q2] += c * (-1) ** sum(n[min(i, j) + 1:max(i, j)])
    return {q: c for q, c in out.items() if c}


@functools.cache
def multiplets(cls):
    states = data(cls)[0]
    par = {q: q for q in states}
    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    for q in states:
        for r in root_index():
            q2 = _add(q, r)
            if q2 in states and states[q2] == states[q]:
                par[find(q)] = find(q2)
    g = defaultdict(list)
    for q in states:
        g[find(q)].append(q)
    return sorted((sorted(v) for v in g.values()), key=lambda v: (len(v), v))


def _piece_ops(c, k, off):
    """Index pairs (i -> j raised) for colour alpha1, alpha2 and weak e inside one piece (c, k):
    index = off + s * k + m, s = SU(3) weight position, m = 0..k-1 the T3 = (k-1)/2 - m.
    Coefficients: 1 (exact for 3, 3bar and SU(2) spin <= 1; None returned otherwise)."""
    if c not in ((0, 0), (1, 0), (0, 1)):
        return None  # sextets: coefficients sqrt(2), not handled exactly
    ws = tf._su3_weights(*c)
    pos = {w: s for s, w in enumerate(ws)}
    if len(pos) != len(ws):
        return None
    if k > 3:
        return None
    ops = {0: [], 1: [], 2: []}
    for s, w in enumerate(ws):
        for a, al in enumerate(((2, -1), (-1, 2))):
            w2 = (w[0] + al[0], w[1] + al[1])
            if w2 in pos:
                for m in range(k):
                    ops[a].append((off + s * k + m, off + pos[w2] * k + m))
        for m in range(1, k):
            ops[2].append((off + s * k + m, off + s * k + m - 1))
    return ops


class Emb:
    def __init__(self, cls, emb):
        self.cls, self.emb = cls, emb
        chains = tf._chains()
        self.W = [[w for c, k in rep for w in tf._irrep_weights(c, k)] for rep in emb]
        ro = root_of()
        self.ops = {0: [], 1: [], 2: []}
        self.exact = True
        for f, rep in enumerate(emb):
            off = 0
            for c, k in rep:
                o = _piece_ops(c, k, off)
                if o is None:
                    self.exact = False
                else:
                    for a in o:
                        self.ops[a] += [ro[(f, i, j)] for i, j in o[a]]
                off += len(tf._su3_weights(*c)) * k
        self.allroots = [r for a in self.ops for r in self.ops[a]]
        self.t = _nullspace([list(qg(r)) for r in self.allroots], 22) if self.exact else None
        # Cartan of H as coweights: h_a with <q, h_a> = a-th component of the weight of q
        self.h = []
        for a in range(3):
            h = [F(0)] * 22
            for f, ch in enumerate(chains):
                d = [F(self.W[f][i][a]) for i in range(len(ch) + 1)]
                acc = F(0)
                for m, r in enumerate(ch):
                    acc += d[m]
                    h = [x + acc * y for x, y in zip(h, r)]
            self.h.append(tuple(h))
        self.L = self.tc(data(cls)[1]) if self.exact else None

    def tau(self, q):
        o = occ(q)
        return tuple(sum(self.W[f][i][a] for f in range(6) for i, x in enumerate(o[f]) if x) for a in range(3))

    def tc(self, q):
        g = qg(tuple(q))
        return tuple(sum(g[j] * h[j] for j in range(22) if h[j]) for h in self.t)

    def invariants(self, qs):
        ops = [self.ops[a] for a in range(3)] + [[_neg(r) for r in self.ops[a]] for a in range(3)]
        rows = {}
        for o, op in enumerate(ops):
            for a, q in enumerate(qs):
                for r in op:
                    for q2, c in E(self.cls, r, {q: F(1)}).items():
                        rows.setdefault((o, q2), [F(0)] * len(qs))[a] += c
        return _nullspace(list(rows.values()), len(qs))

    @functools.cached_property
    def eff(self):
        out = []
        for k, m in enumerate(multiplets(self.cls)):
            by = defaultdict(list)
            for q in m:
                if self.tau(q) == (0, 0, 0):
                    by[self.tc(q)].append(q)
            for mu, qs in by.items():
                for v in self.invariants(qs):
                    out.append((k, mu, {q: c for q, c in zip(qs, v) if c}))
        return out


# ------------------------------------------------------------------ exact hypercharge search
def first_moments(cls, em, extra=()):
    """Exact necessary condition, vev independent: for every SU(3) x SU(2) weight tau, the first
    Y-moment of the net content N = P - conj P must equal n times that of one family. Returns the
    affine solution space (rows) or None if inconsistent. Y in t' (and orthogonal to `extra`)."""
    states = data(cls)[0]
    basis = _nullspace([list(qg(r)) for r in list(em.allroots) + list(extra)], 22)
    d = len(basis)
    net = Counter()
    for q in states:
        x = tuple(ip(q, b) for b in basis)
        tau = em.tau(q)
        tau = (tau[0], tau[1], F(tau[2], 2))
        net[tau, x] += 1
        net[(-tau[0], -tau[1], -tau[2]), _neg(x)] -= 1
    cnt = Counter()
    for (tau, x), m in net.items():
        cnt[tau] += m
    n = cnt.get((1, 0, F(1, 2)), 0)
    import test_rigid_vi_u1 as vu
    tg = vu._targets(abs(n))[0 if n > 0 else 1] if n else None
    if not n:
        return None, basis, 'n=0'
    T = Counter()
    T1 = Counter()
    for (a, b, t, y), m in tg.items():
        T[(a, b, t)] += m
        T1[(a, b, t)] += m * y
        T[(-a, -b, -t)] -= m
        T1[(-a, -b, -t)] += m * y  # conj: -m states with -y
    rows = []
    for tau in set(cnt) | set(T):
        if tau == (0, 0, 0):
            continue
        if cnt.get(tau, 0) != T.get(tau, 0):
            return None, basis, f'count {tau}'
        row = [F(0)] * d
        for (t2, x), m in net.items():
            if t2 == tau and m:
                row = [r + m * xi for r, xi in zip(row, x)]
        rows.append(row + [T1.get(tau, 0)])
    R, piv = _rref(rows, d + 1)
    if d in piv:
        return None, basis, 'first moments'
    return R, basis, 'ok'


def hypercharges(cls, em, vevs=(), timeout=60):
    """Exact search of vi_u1._hypercharges over t' (orthogonal to every root of H) and to the
    vev weights; returns [(n, sign, y)] or raises TimeoutError."""
    import signal
    import test_rigid_vi_u1 as vu
    states = data(cls)[0]
    V = dict(vev=list(em.allroots) + list(vevs), fields=[q for q in states if q not in set(vevs)])
    col = [em.h[0], em.h[1]]
    lro = [em.h[2]]  # vu takes sum(<q, r>)/2 over lroots = T3, and <q, h[2]> = 2 T3
    def handler(*_):
        raise TimeoutError
    signal.signal(signal.SIGALRM, handler)
    signal.alarm(timeout)
    try:
        return vu._hypercharges(V, col, lro)
    finally:
        signal.alarm(0)


# ------------------------------------------------------------------ stabiliser
@functools.cache
def _gens():
    chains = tf._chains()
    roots = list(root_index())
    gens = [("E", r) for r in roots] + [("H", a) for ch in chains for a in ch]
    gens += [("H", tuple(u)) for u in _nullspace([list(qg(a)) for ch in chains for a in ch], 22)]
    assert len(gens) == 130
    return roots, gens


def stabiliser(cls, em, vecs):
    """(dim, rank of torus, root-component sizes, H-character peel) of the complex stabiliser of
    sum(vecs) (as v3._stabiliser, any class, any embedding with exact ops)."""
    roots, gens = _gens()
    rows = {}
    for g, (kind, x) in enumerate(gens):
        for v in vecs:
            out = E(cls, x, v) if kind == "E" else {q: c * ip(q, x) for q, c in v.items() if ip(q, x)}
            for q, c in out.items():
                rows.setdefault(q, [F(0)] * len(gens))[g] += c
    dim = len(_nullspace(list(rows.values()), len(gens)))
    torus = _nullspace([list(qg(q)) for v in vecs for q in v], 22)
    def wt(r):
        g = qg(r)
        return tuple(sum(g[j] * h[j] for j in range(22) if h[j]) for h in torus)
    by = defaultdict(list)
    for r in roots:
        by[wt(r)].append(r)
    zero = (F(0),) * len(torus)
    kept = {}
    for lam, cols in by.items():
        if lam == zero:
            continue
        eq = {}
        for a, r in enumerate(cols):
            for v in vecs:
                for q, c in E(cls, r, v).items():
                    eq.setdefault(q, [F(0)] * len(cols))[a] += c
        k = len(_nullspace(list(eq.values()), len(cols))) if eq else len(cols)
        if k:
            kept[lam] = (k, cols)
    maximal = len(torus) + sum(k for k, _ in kept.values()) == dim
    # H-character of the stabiliser (only valid if the torus is maximal and contains H's Cartan)
    char = Counter({(0, 0, 0): len(torus)})
    for k, cols in kept.values():
        r = cols[0]
        char[tuple(int(ip(r, h)) for h in em.h)] += k
    return dim, len(torus), maximal, dict(tf._peel(char))


def generic_vecs(em):
    return [{q: c * F(2 * a + 1, 3 * a + 7) for q, c in v.items()} for a, (_, _, v) in enumerate(em.eff)]


def conflicts(cls, em):
    """Pairs of effective fields of one multiplet with an off-diagonal D-term <v_a|E_r|v_b> != 0."""
    by = defaultdict(list)
    for r in root_index():
        by[em.tc(r)].append(r)
    out = []
    eff = em.eff
    for a, b in itertools.combinations(range(len(eff)), 2):
        (ka, ma, va), (kb, mb, vb) = eff[a], eff[b]
        d = tuple(x - y for x, y in zip(ma, mb))
        if ka != kb or not any(d):
            continue
        if any(v3._overlap(va, E(cls, r, vb)) for r in by.get(d, ())) or any(
                v3._overlap(vb, E(cls, r, va)) for r in by.get(_neg(d), ())):
            out.append((a, b))
    return out


def milp_support(em, pairs, cost=None, cuts=(), forbid=()):
    """Float MILP: conflict-free effective fields with w >= 0, sum w mu = -L on t'. Returns the
    support (indices) or None."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    n = len(em.eff)
    A = np.array([[float(x) for x in mu] for _, mu, _ in em.eff]).T
    b = -np.array([float(x) for x in em.L])
    cons = [LinearConstraint(np.hstack([A, np.zeros_like(A)]), b, b),
            LinearConstraint(np.hstack([np.eye(n), -1e4 * np.eye(n)]), -np.inf, 0)]
    if pairs:
        P = np.zeros((len(pairs), 2 * n))
        for i, (a, c) in enumerate(pairs):
            P[i, n + a] = P[i, n + c] = 1
        cons.append(LinearConstraint(P, -np.inf, 1))
    for cut in cuts:  # no-good: not all of `cut` together
        row = np.zeros(2 * n)
        row[[n + i for i in cut]] = 1
        cons.append(LinearConstraint(row[None, :], -np.inf, len(cut) - 1))
    ub = np.r_[np.full(n, np.inf), np.ones(n)]
    for i in forbid:
        ub[n + i] = 0
    c = np.r_[np.zeros(n), np.ones(n) if cost is None else cost]
    res = milp(c, constraints=cons, integrality=np.r_[np.zeros(n), np.ones(n)],
               bounds=Bounds(np.zeros(2 * n), ub), options={'time_limit': 60})
    if res.status != 0 or res.x is None:
        return 'timeout' if res.status == 1 else None
    return [i for i in range(n) if res.x[i] > 1e-7]


def exact_weights(em, sup):
    """Exact w >= 0 on the support with sum w mu = -L (t'), if the mu's are independent."""
    mus = [em.eff[i][1] for i in sup]
    d = len(em.t)
    rows = [[mus[k][j] for k in range(len(sup))] + [-em.L[j]] for j in range(d)]
    R, piv = _rref(rows, len(sup) + 1)
    if len(sup) in piv or len(piv) < len(sup):
        return None
    w = [F(0)] * len(sup)
    for r, p in zip(R, piv):
        w[p] = r[-1]
    return w if all(x > 0 for x in w) else None


def stab_char(cls, em, vecs):
    """Exact H-character of the complex stabiliser of sum(vecs), for H-invariant vecs: the map
    X -> X.v is H-equivariant, so its kernel splits by H-weight; generators (roots, Cartan) are
    H-weight vectors. Returns (dim, peel)."""
    roots, gens = _gens()
    byw = defaultdict(list)
    for g, (kind, x) in enumerate(gens):
        w = tuple(int(ip(x, h)) for h in em.h) if kind == "E" else (0, 0, 0)
        byw[w].append(g)
    char = Counter()
    for w, gs in byw.items():
        if min(w) < 0 and w != (0, 0, 0):
            pass
        rows = {}
        for a, g in enumerate(gs):
            kind, x = gens[g]
            for v in vecs:
                out = E(cls, x, v) if kind == "E" else {q: c * ip(q, x) for q, c in v.items() if ip(q, x)}
                for q, c in out.items():
                    rows.setdefault(q, [F(0)] * len(gs))[a] += c
        k = len(_nullspace(list(rows.values()), len(gs))) if rows else len(gs)
        if k:
            char[w] = k
    return sum(char.values()), dict(tf._peel(char))


def sm_only(peel):
    """Stabiliser = SU(3) x SU(2) x (H-singlets): adjoint once, everything else singlets."""
    return peel.get((1, 1, 0)) == 1 and peel.get((0, 0, 2)) == 1 and all(
        k in ((1, 1, 0), (0, 0, 2), (0, 0, 0)) for k in peel)


def ysearch(cls, em, vevs=(), singlets=True, budget=200000, extra=()):
    """Exact DFS of vi_u1._hypercharges, generalised: Y in t' (orthogonal to every root of H),
    to the vev weights and to `extra`. singlets=False drops the SM-singlet conditions (a
    relaxation: no solution then means no hypercharge at all). Returns (solutions, complete)."""
    import test_rigid_vi_u1 as vu
    _Aff, _targets, _net_sm = vu._Aff, vu._targets, vu._net_sm
    allstates = data(cls)[0]
    basis = _nullspace([list(qg(r)) for r in list(em.allroots) + list(vevs) + list(extra)], 22)
    d = len(basis)
    raw = Counter()
    vs = set(vevs)
    for q in allstates:
        if q in vs:
            continue
        t = em.tau(q)
        raw[(t[0], t[1], F(t[2], 2)), tuple(ip(q, b) for b in basis)] += 1
    net = Counter()
    for (tau, x), m in raw.items():
        net[tau, x] += m
        net[(-tau[0], -tau[1], -tau[2]), _neg(x)] -= m
    states = [(k, m) for k, m in net.items() if m > 0 and (any(k[0]) or (singlets and any(k[1])))]
    bytau = defaultdict(list)
    for i, ((tau, _), _) in enumerate(states):
        bytau[tau].append(i)
    out, found = [], set()
    nodes = [0]
    complete = True

    def conj(tau):
        return (-tau[0], -tau[1], -tau[2])

    for sign, tg in enumerate(_targets(1)):
        allowed = defaultdict(set)
        for a, b, t, y in tg:
            allowed[a, b, t].add(y)
        A0 = _Aff(d)
        ok = True
        for w in (lambda t: 1, lambda t: t[2] ** 2, lambda t: t[0] ** 2):
            vec = [sum(m * w(tau) * x[i] for (tau, x), m in net.items() if m > 0) for i in range(d)]
            ok = ok and A0.add(vec, F(0))
        if not ok:
            continue

        def options(i):
            (tau, x), _ = states[i]
            opts = [(x, y) for y in allowed.get(tau, ())]
            if tau == (0, 0, 0):
                opts.append((x, F(0)))
            opts += [(_add(x, states[j][0][1]), F(0)) for j in bytau.get(conj(tau), [])]
            return opts

        visited = set()

        def check(A):
            p = A.generic_point()
            nc = _net_sm(states, p)
            if not singlets:
                nc = {k: v for k, v in nc.items() if any(k[:3])}
                tgt = {k: v for k, v in tg.items() if any(k[:3])}
            else:
                tgt = tg
            for n in range(1, 13):
                if nc == {k: n * m for k, m in tgt.items()}:
                    y = tuple(sum(pk * b[i] for pk, b in zip(p, basis)) for i in range(22))
                    if y not in found:
                        found.add(y)
                        out.append((n, 1 - 2 * sign, y))

        def rec(A):
            nonlocal complete
            if A.key() in visited:
                return
            nodes[0] += 1
            if nodes[0] > budget:
                complete = False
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
    return out, complete


def ymilp(cls, em, pairs, B=60.0, maxiter=200, tcap=900, log=print):
    """Joint search: a conflict-free FI support S and a Y in the exact first-moment affine space
    with Y orthogonal to S (float MILP, big-M). Each proposed S is checked by the complete exact
    DFS (ysearch with vevs = S); failing supports are cut (no superset). Returns (status, found,
    tried): status 'none' = MILP infeasible after the cuts (no conflict-free vacuum compatible with
    the first moments has a hypercharge, |coefficients| <= B), 'found', or 'cap'."""
    import time
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    t0 = time.time()
    R, basis, st = first_moments(cls, em)
    if R is None:
        return 'first-moments', [], []
    d = len(basis)
    piv = [next(j for j in range(d) if row[j]) for row in R]
    free = [j for j in range(d) if j not in piv]
    p0 = [F(0)] * d
    for row, pv in zip(R, piv):
        p0[pv] = row[-1]
    N = []
    for f in free:
        col = [F(0)] * d
        col[f] = F(1)
        for row, pv in zip(R, piv):
            col[pv] = -row[f]
        N.append(col)
    eff = em.eff
    n, r = len(eff), len(N)
    X = [[ip(next(iter(v)), b) for b in basis] for _, _, v in eff]
    a0 = np.array([float(sum(x * p for x, p in zip(xi, p0))) for xi in X])
    A1 = (np.array([[float(sum(x * nk for x, nk in zip(xi, col))) for col in N] for xi in X])
          if r else np.zeros((n, 0)))
    mus = np.array([[float(x) for x in mu] for _, mu, _ in eff]).T
    b = -np.array([float(x) for x in em.L])
    Mc = float(np.max(np.abs(a0)) + (B * np.max(np.sum(np.abs(A1), axis=1)) if r else 0) + 1)
    nv = 2 * n + r

    def blk(W=None, Z=None, C=None, rows=1):
        out = np.zeros((rows, nv))
        if W is not None:
            out[:, :n] = W
        if Z is not None:
            out[:, n:2 * n] = Z
        if C is not None and r:
            out[:, 2 * n:] = C
        return out
    tol = 1e-6
    cons = [LinearConstraint(blk(W=mus, rows=mus.shape[0]), b, b),
            LinearConstraint(blk(W=np.eye(n), Z=-1e4 * np.eye(n), rows=n), -np.inf, 0),
            LinearConstraint(blk(Z=Mc * np.eye(n), C=A1, rows=n), -np.inf, Mc - a0 + tol),
            LinearConstraint(blk(Z=Mc * np.eye(n), C=-A1, rows=n), -np.inf, Mc + a0 + tol)]
    if pairs:
        P = np.zeros((len(pairs), n))
        for k, (i, j) in enumerate(pairs):
            P[k, i] = P[k, j] = 1
        cons.append(LinearConstraint(blk(Z=P, rows=len(pairs)), -np.inf, 1))
    lb = np.r_[np.zeros(2 * n), np.full(r, -B)]
    ub = np.r_[np.full(n, np.inf), np.ones(n), np.full(r, B)]
    integ = np.r_[np.zeros(n), np.ones(n), np.zeros(r)]
    cost = np.r_[np.zeros(n), np.ones(n), np.zeros(r)]
    tried, found = [], []
    for it in range(maxiter):
        if time.time() - t0 > tcap:
            return 'cap', found, tried
        res = milp(cost, constraints=cons, integrality=integ, bounds=Bounds(lb, ub),
                   options={'time_limit': 120})
        if res.x is None:
            return ('none' if res.status == 2 else f'milp-status-{res.status}'), found, tried
        sup = [i for i in range(n) if res.x[n + i] > 0.5 and res.x[i] > 1e-9]
        vevs = [next(iter(eff[j][2])) for j in sup]
        ys, comp = ysearch(cls, em, vevs=vevs, singlets=True, budget=20000)
        tried.append((sup, len(ys), comp))
        log(f'    iter {it} support {len(sup)} Y {len(ys)} complete {comp}')
        if ys:
            found.append((sup, ys))
            return 'found', found, tried
        row = np.zeros((1, nv))
        row[0, [n + i for i in sup]] = 1
        cons.append(LinearConstraint(row, -np.inf, len(sup) - 1))
    return 'maxiter', found, tried
