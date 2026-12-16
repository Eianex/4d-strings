# ruff: noqa  (scratch)
"""For every SM-compatible Y in other_<model>_K<K>.pkl (generalises g14.py): randomised maximal
sets of the D-alive candidates that are conflict-free (no two vevs of one field differ by a root)
and contain no cubic source pair; D-flat support with the target stabiliser; trim; exact
FI-cancelling positive weights; charge test (twist, H, block rule) of psi.phi^n and vev-only
monomials up to degree DMAX; first surviving source degree (>= 3). Saves other_vac_<model>.pkl.
argv: model, tag (other_<tag>.pkl), DMAX, [trials], [emb]."""
import sys, pickle, random, itertools, time
from collections import Counter
from fractions import Fraction as Fr
from math import lcm
import numpy as np
import sympy as sp
from scipy.optimize import linprog
_argv = list(sys.argv)
sys.argv = ['pipeline.py', _argv[1], '0']
exec(open(__file__.replace('other_vac.py', 'pipeline.py')).read().split('summary = Counter()')[0])
TAG, DMAX = _argv[2], int(_argv[3])
TRIALS = int(_argv[4]) if len(_argv) > 4 else 300
recs = pickle.load(open(HERE / f'other_{TAG}.pkl', 'rb'))
EMB = tuple(map(int, _argv[5].split(','))) if len(_argv) > 5 else None
FI = L if anom else None
out = []
seen = set()
for rec in recs:
    if rec.get('outcome') != 'SM' or (EMB and rec['emb'] != EMB):
        continue
    e = embs[rec['emb']]
    Y = rec['Y']
    if (rec['emb'], Y) in seen:
        continue
    seen.add((rec['emb'], Y))
    S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
    C0 = [q for q in S_all if M.ip(q, Y) == 0]
    ok, C, _ = T.d_flat_support(M, C0, FI)
    target = T.stabiliser(M, e, C)
    print('== emb', rec['emb'], 'free', rec['free'], 'k_Y', rec['kY'], 'alive', len(C), 'target', target,
          flush=True)
    n = len(C)
    adj = {i: set() for i in range(n)}
    selfbad = set()
    for i in range(n):
        for j in range(i, n):
            conflict = (j > i and tuple(x - y for x, y in zip(C[i], C[j])) in rs
                        and twist[C[i]] == twist[C[j]] and hmom[C[i]] == hmom[C[j]])
            q = tuple(-(x + y) for x, y in zip(C[i], C[j]))
            cub = q in fset and rules([q, C[i], C[j]]) == 'pass'
            if cub and i == j:
                selfbad.add(i)
            elif conflict or cub:
                adj[i].add(j); adj[j].add(i)
    rng = random.Random(0)
    best = Counter()
    hit = None
    for trial in range(TRIALS):
        order = [i for i in range(n) if i not in selfbad]
        rng.shuffle(order)
        S = []
        for i in order:
            if not adj[i] & set(S):
                S.append(i)
        ok2, al, _ = T.d_flat_support(M, [C[i] for i in S], FI)
        st = T.stabiliser(M, e, al) if ok2 and al else None
        best[st] += 1
        if st == target:
            hit = al
            print('  FOUND trial', trial, len(hit), flush=True)
            break
    if hit is None:  # MILP fallback: D-flat (FI), conflict- and cubic-pair-free, breaks all roots outside target
        from scipy.optimize import milp, LinearConstraint, Bounds
        keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in C))
        RATIO, nv = 1000.0, 2 * n
        A_, lo, hi = [], [], []
        G = np.array([[float(x) for x in M.gvec(c)] for c in C]).T
        rhs = -np.array([float(x) for x in M.gvec(FI)]) if FI is not None else np.zeros(22)
        for row, b_ in zip(G, rhs):
            A_.append(np.r_[np.zeros(n), row]); lo.append(b_); hi.append(b_)
        for i in range(n):
            r = np.zeros(nv); r[i] = -1; r[n + i] = 1; A_.append(r); lo.append(0); hi.append(np.inf)
            r = np.zeros(nv); r[i] = -RATIO; r[n + i] = 1; A_.append(r); lo.append(-np.inf); hi.append(0)
        for i in range(n):
            for j in adj[i]:
                if j > i:
                    r = np.zeros(nv); r[i] = 1; r[j] = 1; A_.append(r); lo.append(-np.inf); hi.append(1)
        seenr = set()
        for rt in M.roots:
            if rt in keep: continue
            idx = tuple(i for i in range(n) if M.ip(rt, C[i]) != 0)
            if idx in seenr: continue
            seenr.add(idx)
            r = np.zeros(nv); r[list(idx)] = 1; A_.append(r); lo.append(1); hi.append(np.inf)
        xb = np.array([0.0 if i in selfbad else 1.0 for i in range(n)])
        res_ = milp(np.r_[np.ones(n), np.zeros(n)], constraints=LinearConstraint(np.array(A_), lo, hi),
                    integrality=np.r_[np.ones(n), np.zeros(n)],
                    bounds=Bounds(np.zeros(nv), np.r_[xb, RATIO * np.ones(n)]), options=dict(time_limit=float(__import__('os').environ.get('MILP_T', 400))))
        print('  MILP status', res_.status, res_.message, flush=True)
        if res_.x is not None:
            Sx = [C[i] for i in range(n) if res_.x[i] > 0.5]
            ok2, al, _ = T.d_flat_support(M, Sx, FI)
            if ok2 and al and T.stabiliser(M, e, al) == target:
                hit = al
                print('  FOUND by MILP', len(hit), flush=True)
    if hit is None:
        print('  none in', TRIALS, 'trials', best.most_common(4), flush=True)
        out.append(dict(rec=rec, S=None, best=best))
        pickle.dump(out, open(HERE / f'other_vac_{TAG}.pkl', 'wb'))
        continue

    def good(S_):
        ok_, al_, _ = T.d_flat_support(M, S_, FI)
        return ok_ and len(al_) == len(S_) and T.stabiliser(M, e, S_) == target

    S = list(hit)
    for trial in range(5):
        cur = list(hit)
        order = list(cur)
        rng.shuffle(order)
        for c in order:
            tr = [x for x in cur if x != c]
            if good(tr):
                cur = tr
        if len(cur) < len(S):
            S = cur
    Gm = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in M.gvec(c)] for c in S]).T
    bb = (-sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in M.gvec(FI)]) if FI is not None
          else sp.zeros(22, 1))
    sol, params = Gm.gauss_jordan_solve(bb)
    P = list(params)
    m_ = len(S)
    w0 = np.array([float(x) for x in sol.subs({p: 0 for p in P})])
    A_ = np.array([[float(sol[i].diff(p)) for p in P] for i in range(m_)]) if P else np.zeros((m_, 0))
    lp = linprog(np.r_[np.zeros(len(P)), -1.0], A_ub=np.hstack([-A_, np.ones((m_, 1))]), b_ub=w0,
                 bounds=[(-1e3, 1e3)] * len(P) + [(None, 1 if FI is not None else 1)], method='highs')
    w = None
    for den in (1, 2, 6, 12, 60, 420, 2520, 10 ** 4):
        t = [Fr(float(x)).limit_denominator(den) for x in lp.x[:-1]]
        w_ = list(sol.subs({p: sp.Rational(x.numerator, x.denominator) for p, x in zip(P, t)}))
        if all(x > 0 for x in w_):
            w = w_
            break
    assert w is not None and Gm * sp.Matrix(w) == bb
    if FI is None:  # scale to integers
        dd = lcm(*(sp.Rational(x).q for x in w))
        w = [x * dd for x in w]
    stab = T.stabiliser(M, e, S)
    print('  trimmed', len(S), 'kernel', len(P), 'w', [str(x) for x in w], 'stab', stab,
          'twists', dict(Counter(twist[c] for c in S)), flush=True)
    assert stab == target and all(M.ip(Y, c) == 0 for c in S)
    den = lcm(*(x.denominator for q in M.fields for x in M.gvec(q)))
    iv = lambda q: tuple(int(x * den) for x in M.gvec(q))
    SI = [iv(c) for c in S]
    sums = {}
    for k in range(0, DMAX // 2 + 1):
        for ms in itertools.combinations_with_replacement(range(len(S)), k):
            v = tuple(map(sum, zip(*(SI[i] for i in ms)))) if ms else (0,) * 22
            sums.setdefault(v, []).append(ms)

    def monomials(tg):
        o = set()
        for v, lst in sums.items():
            w2 = tuple(a_ - b_ for a_, b_ in zip(tg, v))
            if w2 in sums:
                for m1 in lst:
                    for m2 in sums[w2]:
                        if 0 < len(m1) + len(m2) <= DMAX:
                            o.add(tuple(sorted(m1 + m2)))
        return o

    res = Counter()
    first = None
    for q in set(M.fields) - set(S):
        for ms in monomials(tuple(-x for x in iv(q))):
            r = rules([q] + [S[i] for i in ms])
            res['psi', len(ms) + 1, r] += 1
            if r == 'pass' and len(ms) >= 2:
                first = min(first or 99, len(ms) + 1)
    for ms in monomials((0,) * 22):
        r = rules([S[i] for i in ms])
        res['vev-only', len(ms), r] += 1
        if r == 'pass' and len(ms) >= 3:
            first = min(first or 99, len(ms))
    for k in sorted(res):
        print('   ', k, res[k])
    print('  FIRST SOURCE DEGREE', first if first else f'> {DMAX}', flush=True)
    out.append(dict(rec=rec, S=S, idx=[S_all.index(c) for c in S], w=[str(x) for x in w], kernel=len(P),
                    stab=stab, res=res, first=first, DMAX=DMAX))
    pickle.dump(out, open(HERE / f'other_vac_{TAG}.pkl', 'wb'))
print('done', f'{time.time()-t0:.0f}s')
