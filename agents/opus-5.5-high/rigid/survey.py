# ruff: noqa  -- exploratory scratch script (session 21, vacuum survey; notes/rigid-vacuum-survey.md)
"""Systematic survey of Fayet-Iliopoulos vacua of the rigid A8^3 Z6-II classes IV-VII.

Exact arithmetic (fractions.Fraction) throughout; floats only in the LP sampler, whose supports
are re-checked exactly.

  survey.py fields  CLS                      cache the massless fields of the class representative
  survey.py sample  CLS SEED NTRIALS         root-difference-free sampler (indep.py), supports pickle
  survey.py analyse CLS                      exact D-flatness, unbroken group, chiral irreps, F-test
  survey.py sm      CLS                      hypercharge search on every F-safe vacuum
  survey.py table                            summary over all classes

Output under $VS (default local/scratch/vacsurvey)."""
import itertools
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
VS = os.environ.get('VS', os.path.join(ROOT, 'local', 'scratch', 'vacsurvey'))
os.makedirs(VS, exist_ok=True)

SHIFTS = {
    'V': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0),
    'VI': (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0),
    'VII': (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0),
    'IV': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0),
}


def shift_of(cls):
    if cls in SHIFTS:
        return SHIFTS[cls]
    return tuple(int(x) for x in cls.split(','))


def tag_of(cls):
    return cls if cls in SHIFTS else 'a' + ''.join(str(int(x)) for x in cls.split(','))


# ---------------------------------------------------------------- exact linear algebra
def rref(rows, ncols):
    """Row-reduced echelon form of a list of Fraction rows; returns (rows, pivots)."""
    M = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def nullspace(rows, ncols):
    R, piv = rref(rows, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [F(0)] * ncols
        v[f] = F(1)
        for i, p in enumerate(piv):
            v[p] = -R[i][f]
        basis.append(v)
    return basis


def solve(A, b):
    """Unique solution x of A x = b (A square, invertible), Fractions."""
    n = len(A)
    R, piv = rref([list(A[i]) + [b[i]] for i in range(n)], n + 1)
    assert piv == list(range(n))
    return [R[i][n] for i in range(n)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


# ---------------------------------------------------------------- model data
def load(cls):
    path = os.path.join(VS, f'fields_{tag_of(cls)}.pkl')
    if os.path.exists(path):
        return pickle.load(open(path, 'rb'))
    sys.path.insert(0, os.path.join(ROOT, 'tests'))
    import test_rigid_non_chiral as t
    from strings4d.z6ii_chirality import invariant_basis
    _, sh = t._rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()
    gi = [[F(int(gi[i, j].p), int(gi[i, j].q)) for j in range(22)] for i in range(22)]
    raw = t._rigid_fields(shift_of(cls))
    fr = lambda x: F(int(x.p), int(x.q)) if hasattr(x, 'p') else F(x)
    fields = []
    for (q, tw, rb), n in raw.items():
        fields.append((tuple(fr(x) for x in q), int(tw), tuple(fr(x) for x in rb), int(n)))
    R = t._root_charges()
    pos = [tuple(int(x) for x in R.row(i)) for i in range(R.rows)]
    roots = pos + [tuple(-x for x in r) for r in pos]
    data = dict(cls=cls, a=shift_of(cls), gi=gi, fields=fields, roots=roots)
    pickle.dump(data, open(path, 'wb'))
    return data


def prep(data):
    gi = data['gi']
    QG = {}
    for q, _, _, _ in data['fields']:
        if q not in QG:
            QG[q] = tuple(sum(q[i] * gi[i][j] for i in range(22)) for j in range(22))
    data['QG'] = QG
    data['RG'] = {r: tuple(sum(r[i] * gi[i][j] for i in range(22)) for j in range(22)) for r in data['roots']}
    data['rootset'] = set(data['roots'])
    data['L'] = tuple(sum(q[i] * n for q, _, _, n in data['fields']) for i in range(22))
    return data


# ---------------------------------------------------------------- sampler (indep.py, generalized)
def sample(cls, seed, ntrials):
    import numpy as np
    from scipy.optimize import linprog
    d = prep(load(cls))
    rootset = d['rootset']
    qs = sorted(set(q for q, _, _, _ in d['fields']))
    L = np.array([float(x) for x in d['L']])
    n = len(qs)
    conf = [set() for _ in qs]
    for i in range(n):
        for j in range(i + 1, n):
            if tuple(x - y for x, y in zip(qs[i], qs[j])) in rootset:
                conf[i].add(j)
                conf[j].add(i)
    rng = np.random.default_rng(seed)
    sups = Counter()
    ok = 0
    for _ in range(ntrials):
        order = rng.permutation(n)
        chosen, banned = [], set()
        for i in order:
            if i in banned:
                continue
            chosen.append(i)
            banned |= conf[i]
            banned.add(i)
        S = np.array([[float(x) for x in qs[i]] for i in chosen]).T
        res = linprog(np.r_[rng.exponential(size=len(chosen)), 0], A_eq=np.hstack([S, L[:, None]]),
                      b_eq=np.zeros(22), bounds=[(0, None)] * len(chosen) + [(1, 1)], method='highs')
        if res.status == 0:
            ok += 1
            sups[tuple(sorted(qs[chosen[k]] for k in range(len(chosen)) if res.x[k] > 1e-9))] += 1
    out = os.path.join(VS, f'sup_{tag_of(cls)}_{seed}.pkl')
    pickle.dump(dict(trials=ntrials, feasible=ok, sups=sups), open(out, 'wb'))
    print(cls, 'seed', seed, 'trials', ntrials, 'feasible', ok, 'distinct', len(sups), flush=True)


# ---------------------------------------------------------------- SU(N) characters
def kostka(lam, mu):
    """Number of SSYT of shape lam and content mu (both tuples)."""
    return _kostka(tuple(x for x in lam if x), tuple(mu))


_KC = {}


def _kostka(lam, mu):
    key = (lam, mu)
    if key in _KC:
        return _KC[key]
    if not mu:
        r = 1 if not lam else 0
    else:
        m = mu[-1]
        r = 0
        # remove a horizontal strip of size m: lam' with lam'_i in [lam_{i+1}, lam_i]
        def rec(i, rem, cur):
            nonlocal r
            if i == len(lam):
                if rem == 0:
                    r += _kostka(tuple(x for x in cur if x), mu[:-1])
                return
            lo = lam[i + 1] if i + 1 < len(lam) else 0
            for x in range(lam[i], lo - 1, -1):
                if lam[i] - x > rem:
                    break
                rec(i + 1, rem - (lam[i] - x), cur + [x])
        rec(0, m, [])
    _KC[key] = r
    return r


def partitions(n, k, maxpart=None):
    if maxpart is None:
        maxpart = n
    if k == 0:
        if n == 0:
            yield ()
        return
    for first in range(min(n, maxpart), -1, -1):
        for rest in partitions(n - first, k - 1, first):
            yield (first,) + rest


def lab2part(a):
    N = len(a) + 1
    return tuple(sum(a[j] for j in range(i, N - 1)) for i in range(N))


def part2lab(p):
    return tuple(p[i] - p[i + 1] for i in range(len(p) - 1))


_DC = {}


def dominant_char(a):
    """{dominant Dynkin labels: multiplicity} of the SU(N) irrep with highest weight labels a."""
    if a in _DC:
        return _DC[a]
    lam = lab2part(a)
    N = len(lam)
    out = {}
    for mu in partitions(sum(lam), N):
        if all(sum(mu[:i + 1]) <= sum(lam[:i + 1]) for i in range(N)):
            k = kostka(lam, mu)
            if k:
                out[part2lab(mu)] = k
    _DC[a] = out
    return out


def height(a):
    p = lab2part(a)
    N = len(p)
    return sum((N - 1 - 2 * i) * p[i] for i in range(N))


def dim(a):
    p = lab2part(a)
    N = len(p)
    num = prod(F(p[i] - p[j] + j - i) for i in range(N) for j in range(i + 1, N))
    den = prod(F(j - i) for i in range(N) for j in range(i + 1, N))
    return int(num / den)


def irrep_name(a):
    if not a:
        return '1'
    d = dim(a)
    if d == 1:
        return '1'
    rev = tuple(reversed(a))
    return f'{d}' + ('b' if rev > a else '')


# ---------------------------------------------------------------- one vacuum
def components(unb, rootset_unb):
    par = {r: r for r in unb}

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for r in unb:
        mr = tuple(-x for x in r)
        if mr in par:
            par[f(r)] = f(mr)
        for s in unb:
            if tuple(x + y for x, y in zip(r, s)) in rootset_unb:
                par[f(r)] = f(s)
    comp = defaultdict(list)
    for r in unb:
        comp[f(r)].append(r)
    return list(comp.values())


def simple_chain(comp, d):
    """Simple roots of an A_n component, ordered along the Dynkin chain."""
    import random
    rnd = random.Random(12345)
    fvec = [rnd.randint(1, 10**9) for _ in range(22)]
    pos = [r for r in comp if dot(r, fvec) > 0]
    ps = set(pos)
    simple = [r for r in pos if not any(tuple(x - y for x, y in zip(r, s)) in ps for s in pos)]
    ip = lambda x, y: dot(d['RG'][x], y)
    adj = {s: [t for t in simple if t != s and ip(s, t) != 0] for s in simple}
    if len(simple) == 1:
        return simple
    end = next(s for s in simple if len(adj[s]) == 1)
    chain = [end]
    while len(chain) < len(simple):
        nxt = [t for t in adj[chain[-1]] if t not in chain]
        chain.append(nxt[0])
    assert len(pos) == len(simple) * (len(simple) + 1) // 2
    return chain


def analyse(d, sup):
    """Exact analysis of one support. Returns None if not D-flat (non-unique or non-positive
    weights, or a root difference), 'dependent' if the rows are dependent, else a dict."""
    QG, rootset = d['QG'], d['rootset']
    k = len(sup)
    B = [tuple(q) for q in sup]
    if len(rref(B, 22)[1]) < k:
        return 'dependent'
    if any(tuple(x - y for x, y in zip(p, q)) in rootset for p in B for q in B if p != q):
        return None
    BG = [QG[b] for b in B]
    M = [[dot(BG[i], B[j]) for j in range(k)] for i in range(k)]
    L = d['L']
    w = solve(M, [-dot(BG[i], L) for i in range(k)])
    if any(sum(w[i] * B[i][j] for i in range(k)) != -L[j] for j in range(22)):
        return None
    if not all(x > 0 for x in w):
        return None
    unb = [r for r in d['roots'] if all(dot(bg, r) == 0 for bg in BG)]
    us = set(unb)
    comps = components(unb, us)
    comps.sort(key=lambda c: (-len(c), sorted(c)))
    chains = [simple_chain(c, d) for c in comps]
    K = nullspace(BG, 22)  # Cartan of the unbroken group (v with B gi v = 0)
    U = nullspace(BG + [d['RG'][r] for r in unb], 22)  # its abelian part
    ckey = {}
    for q in QG:
        ckey[q] = tuple(dot(QG[q], v) for v in K)
    P = Counter()
    rep = {}
    for q, _, _, n in d['fields']:
        P[ckey[q]] += n
        rep.setdefault(ckey[q], q)
    S = Counter()  # signed net weight multiset: P - conj(P)
    for c, n in P.items():
        S[c] += n
        S[tuple(-x for x in c)] -= n
    S = {c: n for c, n in S.items() if n}
    for c in S:
        if c not in rep:
            mc = tuple(-x for x in c)
            rep[c] = ('neg', rep[mc])

    def qg(c):
        r = rep[c]
        if isinstance(r, tuple) and r and r[0] == 'neg':
            return tuple(-x for x in QG[r[1]])
        return QG[r]
    labels = {}
    for c in S:
        g = qg(c)
        labels[c] = (tuple(tuple(int(dot(g, a)) for a in ch) for ch in chains), tuple(dot(g, u) for u in U))
    # virtual decomposition into irreps of the unbroken group
    dom = Counter()
    for c, n in S.items():
        lab, ab = labels[c]
        if all(x >= 0 for l in lab for x in l):
            dom[(lab, ab)] += n
    irreps = Counter()
    while dom:
        dom = Counter({k_: v for k_, v in dom.items() if v})
        if not dom:
            break
        top = max(dom, key=lambda k_: sum(height(l) for l in k_[0]))
        c = dom[top]
        lab, ab = top
        irreps[(lab, ab)] += c
        chars = [dominant_char(l) for l in lab]
        for combo in itertools.product(*[list(ch.items()) for ch in chars]):
            key = (tuple(x[0] for x in combo), ab)
            dom[key] -= c * prod(x[1] for x in combo)
        dom = Counter({k_: v for k_, v in dom.items() if v})
    pos_irreps = {k_: v for k_, v in irreps.items() if v > 0}
    nchiral = sum(n for n in S.values() if n > 0)
    return dict(sup=B, w=w, comps=[len(c) for c in comps], chains=chains, Ns=[len(ch) + 1 for ch in chains],
                rank=22 - k, nU=len(U), K=K, U=U, S=S, rep=rep, labels=labels,
                irreps=pos_irreps, virtual=dict(irreps), nchiral=nchiral, ckey=ckey)


def fcheck(d, r):
    """F-flatness charge test of fsafe.py: lowest degree of a psi * prod phi^n candidate,
    maximized over the (twist, r) labels of fields sharing a vev weight; 99 = none."""
    sup = r['sup']
    info = defaultdict(set)
    for q, tt, rb, _ in d['fields']:
        info[q].add((tt, rb))
    k = len(sup)
    BG = [d['QG'][b] for b in sup]
    M = [[dot(BG[i], sup[j]) for j in range(k)] for i in range(k)]
    zero = tuple(F(0) for _ in r['K'])
    cands = []
    for q, tt, rb, _ in d['fields']:
        if q in sup or r['ckey'][q] != zero:
            continue
        n = solve(M, [-dot(BG[i], q) for i in range(k)])
        assert all(sum(n[i] * sup[i][j] for i in range(k)) == -q[j] for j in range(22))
        if all(x.denominator == 1 and x >= 0 for x in n) and sum(n) >= 2:
            cands.append((q, tt, rb, [int(x) for x in n]))
    best, detail = -1, None
    for choice in itertools.product(*[sorted(info[v]) for v in sup]):
        low, why = 99, None
        for q, tt, rb, n in cands:
            if (tt + sum(c * ch[0] for c, ch in zip(n, choice))) % 6:
                continue
            deg = 1 + sum(n)
            if deg == 3:
                rs = [rb[j] + sum(c * ch[1][j] for c, ch in zip(n, choice)) for j in range(3)]
                if rs != [1, 1, 1]:
                    continue
            if deg < low:
                low, why = deg, (q, tt, rb, n)
        if low > best:
            best, detail = low, (choice, why)
    return best, detail


# ---------------------------------------------------------------- pattern label
def pattern(r):
    """Canonical label: group, chiral irreps (non-abelian part, U(1)-charged or not)."""
    Ns = r['Ns']
    items = []
    for (lab, ab), n in r['irreps'].items():
        items.append((lab, any(ab), n))
    best = None
    flippable = [i for i, N in enumerate(Ns) if N >= 3]
    blocks = defaultdict(list)
    for i, N in enumerate(Ns):
        blocks[N].append(i)
    perms = [list(itertools.permutations(b)) for b in blocks.values()]
    keys = list(blocks.values())
    for flips in itertools.product((0, 1), repeat=len(flippable)):
        fl = set(i for i, f in zip(flippable, flips) if f)
        for pp in itertools.product(*perms):
            order = list(range(len(Ns)))
            for blk, p in zip(keys, pp):
                for src, dst in zip(blk, p):
                    order[dst] = src
            rows = []
            for lab, charged, n in items:
                nl = tuple((tuple(reversed(lab[i])) if i in fl else lab[i]) for i in order)
                rows.append((nl, charged, n))
            rows.sort()
            if best is None or rows < best:
                best = rows
    grp = ' x '.join(f'SU({N})' for N in Ns) + (f' x U(1)^{r["nU"]}' if r['nU'] else '')
    txt = []
    for lab, charged, n in best:
        names = [irrep_name(l) for l in lab]
        nm = '(' + ','.join(names) + ')' if any(x != '1' for x in names) else '1'
        txt.append(f'{n}x{nm}' + ('_q' if charged else '_0'))
    return grp, ' + '.join(txt)


# ---------------------------------------------------------------- hypercharge search
SM = {  # dominant SU(3) x SU(2) weights (a1, a2, t) of one family, with Y (signed: + family)
    ((1, 0, 1), F(1, 6)): 1, ((0, 1, 0), F(-2, 3)): 1, ((0, 1, 0), F(1, 3)): 1,
    ((0, 0, 1), F(-1, 2)): 1, ((0, 0, 0), F(1)): 1,
}


def sm_target():
    T = Counter()
    for (s, y), n in SM.items():
        T[(s, y)] += n
        T[((s[1], s[0], s[2]), -y)] -= n
    return {k_: v for k_, v in T.items() if v}


TARGET = sm_target()
TVALS = defaultdict(set)
for (s_, y_) in TARGET:
    TVALS[s_].add(y_)


def hypercharge_search(d, r, color, weak, limit=200000, extra=()):
    """color: (alpha1, alpha2) adjacent simple roots; weak: a root commuting with both.
    Finds every Y (a Cartan element of the unbroken group commuting with SU(3) x SU(2)) such that
    the net chiral content is n SM families (sign +1) or n conjugate families (sign -1), n >= 1.
    Exact: (i) the count of net weights of each dominant SU(3) x SU(2) shape does not depend on Y and
    must match (this fixes n); (ii) the first Y-moment of each shape is linear in Y and must match;
    (iii) a depth-first search assigns to each weight group a Y that is either an SM value of its
    shape or equal to that of an opposite-sign group of the same shape (so that they cancel); every
    leaf is checked weight by weight. Returns (solutions, status)."""
    QG = d['QG']
    K = r['K']
    a1, a2 = color
    weaks = [weak] if isinstance(weak[0], int) else list(weak)  # several roots: diagonal SU(2)
    RG = d['RG']
    cons = [[dot(RG[al], kv) for kv in K] for al in [a1, a2] + weaks + list(extra)]  # extra: roots Y must commute with
    V = nullspace(cons, len(K))  # basis of the commutant Cartan, in K coordinates
    S = r['S']

    def qg(c):
        rp = r['rep'][c]
        if isinstance(rp, tuple) and rp and rp[0] == 'neg':
            return tuple(-x for x in QG[rp[1]])
        return QG[rp]
    groups = Counter()
    for c, n in S.items():
        g = qg(c)
        s = (int(dot(g, a1)), int(dot(g, a2)), int(sum(dot(g, e) for e in weaks)))
        if s[0] < 0 or s[1] < 0 or s[2] < 0:
            continue
        cv = tuple(dot(c, vx) for vx in V)
        groups[(s, cv)] += n
    groups = [(s, cv, n) for (s, cv), n in groups.items() if n]
    D = len(V)
    Z = Counter()
    for s, cv, n in groups:
        Z[s] += n
    Z = {k_: v for k_, v in Z.items() if v}
    ZT = Counter()
    T1 = Counter()
    for (s, y), n in TARGET.items():
        ZT[s] += n
        T1[s] += n * y
    ZT = {k_: v for k_, v in ZT.items() if v}
    q = Z.get((1, 0, 1), 0)
    if q == 0:
        return [], 'no (3,2)'
    sign = 1 if q > 0 else -1
    nf = abs(q)
    if Z != {k_: sign * nf * v for k_, v in ZT.items()}:
        return [], 'shape counts'
    rows = []
    shapes = set(s for s, _, _ in groups) | set(T1)
    for s in shapes:
        row = [F(0)] * D
        for s2, cv, n in groups:
            if s2 == s:
                row = [x + n * y for x, y in zip(row, cv)]
        rows.append(row + [sign * nf * T1.get(s, 0)])
    R0, piv0 = rref(rows, D + 1)
    if D in piv0:
        return [], 'first moments'
    byshape = defaultdict(list)
    for i, (s, cv, n) in enumerate(groups):
        byshape[s].append(i)
    tvals = {s: set(y for (s2, y) in TARGET if s2 == s) for s in shapes}
    sols = []
    seen = set()
    calls = [0]

    def normal(cv, R, piv):
        v = list(cv)
        acc = F(0)
        for row, p in zip(R, piv):
            if v[p] != 0:
                f = v[p]
                acc += f * row[D]
                v = [x - f * y for x, y in zip(v, row[:D])]
        return tuple(v), acc

    target = {k_: sign * nf * v for k_, v in TARGET.items()}

    def rec(R, piv):
        calls[0] += 1
        if calls[0] > limit:
            return
        key = tuple(map(tuple, R))
        if key in seen:
            return
        seen.add(key)
        merged = Counter()
        for s, cv, n in groups:
            merged[(s,) + normal(cv, R, piv)] += n
        merged = [(k_, n) for k_, n in merged.items() if n]
        bys = defaultdict(list)
        for k_, n in merged:
            bys[k_[0]].append((k_, n))
        bestopts = None
        for (s, res, acc), n in merged:
            free = any(res)
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2 != (s, res, acc)]
            if not free:
                if acc in tvals[s] or any(any(k2[1]) for k2 in partners):
                    continue
                return
            opts = [('v', res, acc, t) for t in tvals[s]] + [('p', res, acc, k2) for k2 in partners]
            if bestopts is None or len(opts) < len(bestopts):
                bestopts = opts
        if bestopts is None:
            net = {(k_[0], k_[2]): n for k_, n in merged}
            if net == target:
                sols.append((nf, sign, [list(x) for x in R], net))
            return
        for kind, res, acc, x in bestopts:
            if kind == 'v':
                row = list(res) + [x - acc]
            else:
                row = [p - q_ for p, q_ in zip(res, x[1])] + [x[2] - acc]
            RR, pv = rref(R + [row], D + 1)
            if D in pv:
                continue
            rec(RR, pv)
    rec(R0, piv0)
    status = f'n={nf} sign={sign} dim={D}->{D - len(piv0)} groups={len(groups)} calls={calls[0]}'
    if calls[0] > limit:
        status += ' LIMIT'
    return sols, status


def sm_choices(r):
    """Representatives of the regular SU(3) x SU(2) embeddings, up to the Weyl group."""
    chains = r['chains']
    out = []
    for f, ch in enumerate(chains):
        if len(ch) < 2:
            continue
        col = (ch[0], ch[1])
        for g, ch2 in enumerate(chains):
            if g == f:
                if len(ch) >= 4:
                    out.append((f, g, col, ch[3]))
            else:
                out.append((f, g, col, ch2[0]))
        # diagonal weak SU(2) in two or three whole SU(2) factors
        su2 = [g for g, ch2 in enumerate(chains) if len(ch2) == 1]
        for k in (2, 3):
            for combo in itertools.combinations(su2, k):
                out.append((f, 'diag' + ''.join(str(g) for g in combo), col, tuple(chains[g][0] for g in combo)))
    return out


# ---------------------------------------------------------------- drivers
def run_analyse(cls):
    d = prep(load(cls))
    tag = tag_of(cls)
    sups = Counter()
    trials = feas = 0
    for fn in sorted(os.listdir(VS)):
        if fn.startswith(f'sup_{tag}_') and fn.endswith('.pkl'):
            s = pickle.load(open(os.path.join(VS, fn), 'rb'))
            sups.update(s['sups'])
            trials += s['trials']
            feas += s['feasible']
    outp = os.path.join(VS, f'res_{tag}.pkl')
    done = pickle.load(open(outp, 'rb')) if os.path.exists(outp) else {}
    print(cls, 'trials', trials, 'feasible', feas, 'distinct supports', len(sups), 'cached', len(done), flush=True)
    t0 = time.time()
    for i, sup in enumerate(sups):
        if sup in done:
            continue
        r = analyse(d, sup)
        if isinstance(r, dict):
            if r['nchiral']:
                r['fdeg'], r['why'] = fcheck(d, r)
            else:
                r['fdeg'] = None
            r['pattern'] = pattern(r)
            for big in ('ckey',):
                r.pop(big)
        done[sup] = r
        if i % 25 == 0:
            print('  ', i, len(sups), f'{time.time() - t0:.0f}s', flush=True)
            pickle.dump(done, open(outp, 'wb'))
    pickle.dump(done, open(outp, 'wb'))
    summarize(cls, done, sups, trials, feas)


def summarize(cls, done, sups, trials, feas):
    st = Counter()
    pats = defaultdict(list)
    for sup, r in done.items():
        if r is None:
            st['not D-flat'] += 1
        elif r == 'dependent':
            st['dependent'] += 1
        elif not r['nchiral']:
            st['D-flat, vector-like'] += 1
        else:
            st['D-flat chiral'] += 1
            if r['fdeg'] == 99:
                st['F-safe'] += 1
                pats[r['pattern']].append(sup)
            st[f'fdeg {r["fdeg"]}'] += 1
    print(f'== class {cls}: trials {trials}, feasible {feas}, distinct supports {len(done)}', dict(st))
    for (g, c), l in sorted(pats.items(), key=lambda x: -len(x[1])):
        print(f'   F-safe pattern x{len(l)}: {g} | {c}')


def run_sm(cls):
    d = prep(load(cls))
    tag = tag_of(cls)
    done = pickle.load(open(os.path.join(VS, f'res_{tag}.pkl'), 'rb'))
    smres = {}
    by = defaultdict(list)
    for sup, r in done.items():
        if isinstance(r, dict) and r['nchiral'] and r['fdeg'] == 99:
            by[r['pattern']].append(sup)
    for pat, sl in by.items():
        print('PATTERN', pat[0], '|', pat[1], '| supports', len(sl), flush=True)
        for sup in sl:
            # recompute ckey-free pieces needed (S, rep, K are stored)
            r = done[sup]
            hits = []
            for f, g, col, e in sm_choices(r):
                sols, status = hypercharge_search(d, r, col, e)
                hits.append(((f, g), len(sols), sorted(set((n, s) for n, s, _, _ in sols)), status, sols[:3]))
            smres[sup] = hits
            print('   sup', len(sup), 'vevs:', [(h[0], h[1], h[2], h[3]) for h in hits], flush=True)
    pickle.dump(smres, open(os.path.join(VS, f'sm_{tag}.pkl'), 'wb'))


def compact(content):
    c = Counter()
    for item in content.split(' + '):
        n, rest = item.split('x', 1)
        c[rest] += int(n)
    return ' + '.join(f'{n}x{k}' for k, n in sorted(c.items(), key=lambda x: (x[0] == '1_q', x[0])))


def table(classes):
    for cls in classes:
        tag = tag_of(cls)
        rp = os.path.join(VS, f'res_{tag}.pkl')
        if not os.path.exists(rp):
            continue
        done = pickle.load(open(rp, 'rb'))
        smp = os.path.join(VS, f'sm_{tag}.pkl')
        sm = pickle.load(open(smp, 'rb')) if os.path.exists(smp) else {}
        st = Counter()
        pats = defaultdict(list)
        fd = Counter()
        for sup, r in done.items():
            if not isinstance(r, dict):
                st['rejected'] += 1
                continue
            if not r['nchiral']:
                st['vector-like'] += 1
                continue
            st['chiral'] += 1
            fd[r['fdeg']] += 1
            if r['fdeg'] == 99:
                pats[r['pattern']].append(sup)
        print(f'## {cls}: distinct supports {len(done)}; {dict(st)}; fdeg {dict(sorted(fd.items()))}')
        for (g, c), sl in sorted(pats.items(), key=lambda x: -len(x[1])):
            hits = Counter()
            for sup in sl:
                for (f, g2), ns, kinds, status, _ in sm.get(sup, []):
                    if ns:
                        Ns = done[sup]['Ns']
                        for n, sg in kinds:
                            wk = f'diagonal SU(2) of factors {g2[4:]}' if isinstance(g2, str) else f'SU(2)<SU({Ns[g2]})#{g2}'
                            hits[(f'SU(3)<SU({Ns[f]})#{f}', wk, n)] += 1
            print(f'  x{len(sl)} | {g} | {compact(c)}')
            for k, v in sorted(hits.items()):
                print(f'      SM: colour {k[0]}, weak {k[1]}: {k[2]} families (on {v} supports)')


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'fields':
        d = load(sys.argv[2])
        print(sys.argv[2], len(d['fields']), 'fields; multiplicities', Counter(n for *_, n in d['fields']))
    elif cmd == 'sample':
        sample(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    elif cmd == 'analyse':
        run_analyse(sys.argv[2])
    elif cmd == 'table':
        table(sys.argv[2:] or ['V', 'VI', 'VII', 'IV'])
    elif cmd == 'sm':
        run_sm(sys.argv[2])
