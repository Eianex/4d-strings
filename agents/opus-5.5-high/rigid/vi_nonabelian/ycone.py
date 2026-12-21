# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Joint MILP (no conflict constraint: non-abelian vevs allowed): Y in t' with the first-moment
equations and L.Y = 0, a Y-neutral support S with -L in its cone. Each proposal S is tested exactly with
the depth-first hypercharge search on null(S); a failing S is cut (no superset of it works either).
Optional exact family encoding on chosen shapes (as ypair.py)."""
import vi, sys, time, pickle, os
from embs import EMBS
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, vstack
import ymilp, ypair

CC = [None]

PERMS = {}

def reflections(e, cc):
    """Each reflection in a positive centraliser root as a permutation of the effective fields."""
    if id(cc) in PERMS: return PERMS[id(cc)]
    from fractions import Fraction as F
    Gm = [[vi.ip(a, b) for b in e.H] for a in e.H]
    D = len(e.H)
    Gi = [r[D:] for r in vi.rref([Gm[i] + [F(int(i == j)) for j in range(D)] for i in range(D)], 2 * D)[0]]
    dot = lambda x, y: sum(x[i] * Gi[i][j] * y[j] for i in range(D) for j in range(D) if x[i] and y[j])
    key = {(k, mu): i for i, (k, mu, v) in enumerate(e.eff)}
    perms = []
    for l in cc:
        if not l > tuple(-x for x in l): continue
        ll = dot(l, l); p = []
        for k, mu, v in e.eff:
            img = (k, tuple(a - 2 * dot(mu, l) / ll * b for a, b in zip(mu, l)))
            p.append(key.get(img, -1))
        perms.append(p)
    PERMS[id(cc)] = perms
    return perms

def weyl_orbit(e, core, cc, cap=5000):
    """All images of a set of effective fields under the Weyl group of the centraliser."""
    perms = reflections(e, cc)
    start = frozenset(core); seen = {start}; todo = [start]
    while todo and len(seen) < cap:
        cur = todo.pop()
        for p in perms:
            img = frozenset(p[i] for i in cur)
            if -1 in img: continue
            if img not in seen:
                seen.add(img); todo.append(img)
    return [tuple(sorted(o)) for o in seen]

def build(e, pair_shapes=(), kmax=100.0, Mw=1e4, dominant=True, glue=True):
    M = 2 * kmax ** 0.5 + 2
    n = len(e.eff); D = len(e.H)
    rows, rhs, nf, sign = ymilp.moment_rows(e)
    var = [('c', k) for k in range(D)] + [('w', i) for i in range(n)] + [('z', i) for i in range(n)]
    G = []; A_ = []; P_ = []
    if pair_shapes:
        from collections import defaultdict
        import survey as sv
        G = [x for x in ypair.groups_of(e) if x[0] in pair_shapes]
        q = sum(s for h, mu, s in G if h == (1, 0, 1));
        tv = defaultdict(dict)
        for (s, y), c in sv.TARGET.items():
            if s in pair_shapes: tv[s][y] = q * c
        A_ = [(gi, t) for gi, (h, mu, s) in enumerate(G) for t in tv[h]]
        P_ = [(i, j) for i, (h, mu, s) in enumerate(G) for j, (h2, mu2, s2) in enumerate(G) if i < j and h == h2 and s != s2]
        var += [('a', x) for x in A_] + [('p', x) for x in P_]
    vid = {v: k for k, v in enumerate(var)}; N = len(var)
    R = []; lo = []; hi = []
    def add(d, l, h): R.append(d); lo.append(l); hi.append(h)
    for r, b in zip(rows, rhs): add({vid[('c', k)]: float(x) for k, x in enumerate(r) if x}, float(b), float(b))
    Lc = e.Lc
    if dominant:
        import cent, spemb
        # Y = sum c_k H_k; a centraliser root lam = tc(r) pairs with Y as lam . c (Weyl chamber of c)
        cc = spemb.centraliser_float(e) if isinstance(e, spemb.SpEmb) else cent.centraliser(e)
        print('centraliser roots', sum(cc.values()), flush=True)
        CC[0] = cc
        for lam in cent.simple_roots(e, cc):
            add({vid[('c', k)]: float(x) for k, x in enumerate(lam) if x}, 0, np.inf)
    add({vid[('c', k)]: float(x) for k, x in enumerate(Lc) if x}, 0, 0)  # placeholder, fixed below
    R.pop(); lo.pop(); hi.pop()
    for j in range(D):
        add({vid[('w', i)]: float(e.eff[i][1][j]) for i in range(n) if e.eff[i][1][j]}, -float(Lc[j]), -float(Lc[j]))
    for i in range(n):
        mu = {vid[('c', k)]: float(x) for k, x in enumerate(e.eff[i][1]) if x}
        d = dict(mu); d[vid[('z', i)]] = M; add(d, -np.inf, M)
        d = {k: -x for k, x in mu.items()}; d[vid[('z', i)]] = M; add(d, -np.inf, M)
        add({vid[('w', i)]: 1, vid[('z', i)]: -Mw}, -np.inf, 0)
    if pair_shapes:
        from collections import defaultdict
        opts = defaultdict(list)
        for x in A_: opts[x[0]].append(vid[('a', x)])
        for (i, j) in P_: opts[i].append(vid[('p', (i, j))]); opts[j].append(vid[('p', (i, j))])
        for gi in range(len(G)): add({k: 1 for k in opts[gi]}, 1, 1)
        for h in pair_shapes:
            for t, c in tv[h].items():
                add({vid[('a', (gi, t))]: G[gi][2] for gi in range(len(G)) if G[gi][0] == h}, c, c)
        def yrow(gi, s=1): return {vid[('c', k)]: s * float(x) for k, x in enumerate(G[gi][1]) if x}
        for (gi, t) in A_:
            d = yrow(gi); d[vid[('a', (gi, t))]] = M; add(d, -np.inf, float(t) + M)
            d = yrow(gi, -1); d[vid[('a', (gi, t))]] = M; add(d, -np.inf, -float(t) + M)
        from collections import Counter
        for (i, j) in P_:
            d = Counter(yrow(i))
            for k, x in yrow(j, -1).items(): d[k] += x
            d = dict(d); d[vid[('p', (i, j))]] = M; add(d, -np.inf, M)
            d2 = {k: -x for k, x in d.items() if k != vid[('p', (i, j))]}; d2[vid[('p', (i, j))]] = M; add(d2, -np.inf, M)
    if glue and hasattr(e, 'weak') and len(e.weak) == 3:
        # gluing of the three weak doublet blocks: the block-T3 vectors t(q) (q a component of a chosen
        # field) must span the plane orthogonal to the diagonal, else sum x_a T_a (x not diagonal)
        # stays unbroken and drags extra SU(2)_L triplets. For each line l in that plane spanned by some
        # t(q): at least one chosen (z = 1) field has a component off l.
        from fractions import Fraction as F
        tv = [{tuple(vi.ip(q, r) for r in e.wk) for q in v} for k, mu, v in e.eff]
        def onl(t, l):  # t on the line through l (2D cross products in the 3-vector space)
            return all(t[a] * l[b] - t[b] * l[a] == 0 for a in range(3) for b in range(3))
        lines = {t for ts in tv for t in ts if any(t)}
        seen = []
        for l in lines:
            if any(onl(l, m) for m in seen): continue
            seen.append(l)
            add({vid[('z', i)]: 1 for i in range(n) if any(not onl(t, l) for t in tv[i])}, 1, np.inf)
        add({vid[('z', i)]: 1 for i in range(n) if any(any(t) for t in tv[i])}, 1, np.inf)
        print('gluing lines', len(seen), flush=True)
    # orthonormal coordinates u on t' (metric ip): c = B^T u, so a c-row r becomes B r
    Gm = np.array([[float(vi.ip(a, b)) for b in e.H] for a in e.H])
    B = np.linalg.inv(np.linalg.cholesky(Gm))
    cidx = [vid[('c', k)] for k in range(D)]
    Am = lil_matrix((len(R), N))
    for r, d in enumerate(R):
        rc = np.array([d.get(k, 0.0) for k in cidx])
        if rc.any():
            for k, x in zip(cidx, B @ rc):
                if abs(x) > 1e-12: Am[r, k] = x
        for k, x in d.items():
            if k not in cidx: Am[r, k] = x
    integ = np.array([0 if v[0] in ('c', 'w') else 1 for v in var])
    umax = (kmax / 2) ** 0.5
    lb = np.array([-umax if v[0] == 'c' else 0 for v in var])
    ub = np.array([umax if v[0] == 'c' else (np.inf if v[0] == 'w' else 1) for v in var])
    cost = np.array([1.0 if v[0] == 'z' else 0 for v in var])
    return dict(B=B, A=Am.tocsr(), lo=np.array(lo), hi=np.array(hi), integ=integ, lb=lb, ub=ub, cost=cost, vid=vid, n=n, D=D)

def judge(e, S):
    """Every Y on null(S) is isolated (affine dim 0) and the generic stabiliser of its Y-neutral span has
    SM-charged extra generators -> 'all excluded'. Otherwise a description of the survivor."""
    import ysm, vac, random
    from fractions import Fraction as F
    D = len(e.H)
    G = ysm.groups_of(vi.data()['states'], lambda q: tuple(int(x) for x in e.hw(q)), e.tc)
    sols, st = ysm.search(G, D, [list(e.eff[i][1]) + [F(0)] for i in S], 100000)
    if 'LIMIT' in st: return 'limit'
    for R in sols:
        Rr, piv = ysm.rref(R, D + 1)
        if len(piv) < D: return ('affine', len(D - len(piv)) if False else D - len(piv))
        c = [F(0)] * D
        for i, p in enumerate(piv): c[p] = Rr[i][D]
        Y = [sum(c[k] * e.H[k][j] for k in range(D)) for j in range(22)]
        N = [i for i in range(len(e.eff)) if sum(a * b for a, b in zip(e.eff[i][1], c)) == 0]
        rnd = random.Random(1)
        vecs = [{q: x * F(rnd.randint(1, 97), rnd.randint(1, 89)) for q, x in e.eff[i][2].items()} for i in N]
        out, peel = vac.graded_stab(e, vecs, Y)
        if set(peel) <= {(1, 1, 0), (0, 0, 2), (0, 0, 0)} and peel.get((1, 1, 0)) == 1 and peel.get((0, 0, 2)) == 1:
            return ('survivor', [str(x) for x in c], peel, len(N))
        BAD.append(c)
        COVERS.append(tuple(N))
    return 'all excluded'

COVERS = []
COVERX = []
COVERX_SRC = []

BAD = []

def solve2(B, cuts, bads, tl, delta=1e-3, covers=()):
    """As ypair.solve, plus: u differs from every bad point by >= delta in some coordinate."""
    from scipy.sparse import hstack as sh, csr_matrix
    A = B['A']; lo = list(B['lo']); hi = list(B['hi']); N0 = A.shape[1]; D = B['D']
    vid = B['vid']; umax = B['ub'][vid[('c', 0)]]; big = 2 * umax + 1
    nb = 2 * D * len(bads)
    rows = []
    for S in cuts:
        r = np.zeros(N0 + nb)
        for i in S: r[vid[('z', i)]] = 1
        rows.append(r); lo.append(-np.inf); hi.append(len(S) - 1)
    for N in covers:
        r = np.zeros(N0 + nb); Ns = set(N)
        for i in range(B['n']):
            if i not in Ns: r[vid[('z', i)]] = 1
        rows.append(r); lo.append(1); hi.append(np.inf)
    for j, ub_ in enumerate(bads):
        tot = np.zeros(N0 + nb)
        for k in range(D):
            for sgn, off in ((1, 0), (-1, 1)):
                b = N0 + 2 * D * j + 2 * k + off
                r = np.zeros(N0 + nb); r[vid[('c', k)]] = sgn; r[b] = -big
                rows.append(r); lo.append(sgn * ub_[k] + delta - big); hi.append(np.inf)
                tot[b] = 1
        rows.append(tot); lo.append(1); hi.append(np.inf)
    A2 = sh([A, csr_matrix((A.shape[0], nb))]).tocsr()
    if rows: A2 = vstack([A2, csr_matrix(np.array(rows))]).tocsr()
    return milp(np.r_[B['cost'], np.zeros(nb)], constraints=[LinearConstraint(A2, np.array(lo), np.array(hi))],
                integrality=np.r_[B['integ'], np.ones(nb)], bounds=Bounds(np.r_[B['lb'], np.zeros(nb)], np.r_[B['ub'], np.ones(nb)]),
                options=dict(time_limit=tl))

if __name__ == '__main__':
    name = sys.argv[1]; maxit = int(sys.argv[2]); tl = int(sys.argv[3])
    shapes = [tuple(int(x) for x in s.split(',')) for s in sys.argv[4:]]
    import spemb
    e = spemb.SpEmb(name) if name.startswith('S') else vi.Emb(EMBS[name]); B = build(e, shapes)
    print(name, 'vars', len(B['cost']), 'rows', B['A'].shape[0], flush=True)
    cuts = []; log = []
    out = f'{os.path.dirname(vi.CACHE)}/ycone_{name}_{len(shapes)}.pkl'
    for it in range(maxit):
        t0 = time.time()
        Binv = np.linalg.inv(B['B'].T)
        bads = [Binv @ np.array([float(x) for x in c]) for c in BAD]
        r = solve2(B, cuts, [], tl, covers=COVERX)  # covers subsume the bad points
        if r.status != 0 or r.x is None:
            print(it, 'END', r.status, r.message[:80], round(time.time() - t0, 1), flush=True); log.append(('end', r.status)); break
        vid = B['vid']; n = B['n']
        S = tuple(i for i in range(n) if r.x[vid[('z', i)]] > 0.5)
        sols, yst, K = vi.ysearch(e, S, 20000)
        print(it, 'S', len(S), 'Y', len(sols), yst, round(time.time() - t0, 1), flush=True)
        log.append((S, len(sols), yst))
        pickle.dump(dict(log=log, cuts=cuts), open(out, 'wb'))
        if sols:
            verdict = judge(e, S)
            print('   judge', verdict, flush=True)
            if verdict != 'all excluded': break
            for N in COVERS[len(COVERX_SRC):]:
                COVERX_SRC.append(N)
                for o in (weyl_orbit(e, N, CC[0], cap=400) if CC[0] else [N]):
                    if o not in COVERX: COVERX.append(o)
            print('   bad Y so far', len(BAD), 'cover cuts', len(COVERX), flush=True)
            continue
        core = list(S)
        if 'LIMIT' not in yst:
            for k in list(S):
                trial = [x for x in core if x != k]
                s2, st2, _ = vi.ysearch(e, tuple(trial), 300)
                if not s2 and 'LIMIT' not in st2: core = trial
        print('   core', len(core), tuple(core), flush=True)
        orb = weyl_orbit(e, core, CC[0]) if CC[0] else [tuple(core)]
        print('   orbit', len(orb), flush=True)
        for o in orb:
            if o not in cuts: cuts.append(o)
