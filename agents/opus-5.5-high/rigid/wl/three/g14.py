# ruff: noqa
"""Model 14 (A8 A5 A5, anomalous U(1)), embedding (1, 2), face (9, 11): the SM-compatible
hypercharge found by pipeline.py (its F-MILP hit the time limit). Exact Y, 3 families, then
randomised maximal conflict-free sets of the D-alive candidates (no cubic source pair exists
among them), exact FI-cancelling weights, stabiliser, trim, charge test to degree DMAX."""
import sys, pickle, random, itertools
from collections import Counter
from fractions import Fraction as Fr
from math import lcm
import sympy as sp
from scipy.optimize import linprog
DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
sys.argv = ['pipeline.py', '14', '0']
exec(open(__file__.replace('g14.py', 'pipeline.py')).read().split('summary = Counter()')[0])
e = embs[1, 2]
F = T.Frame(M, e); F.index = {q: i for i, q in enumerate(M.fields)}
basis, its = T.items(M, e)
col = Counter()
for rho, x, m_ in its:
    if rho[:2] != (0, 0): col[rho] += m_
n3 = col[(1, 0, 1)]
tgt = T.target(3, 1 if n3 > 0 else -1)
S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
coords, it2, ineq = F.items((9, 11))
sols, _ = T.hypercharges(it2, tgt, len(coords), ineq=ineq)
Ys = []
for Sp in T.maximal(sols):
    for p in flats(F, coords, Sp.point(), Sp.directions(), S_all):
        Ys.append(F.y(coords, p))
out = []
for Y in sorted(set(Ys)):
    C0 = [q for q in S_all if M.ip(q, Y) == 0]
    ok, C, _ = T.d_flat_support(M, C0, L)
    sd = T.stabiliser(M, e, C) if ok else None
    raw = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y)) for q in M.fields)
    net = {k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw}
    net = {k: v for k, v in net.items() if v > 0}
    print('Y', [str(x) for x in Y], 'k_Y', 2 * M.ip(Y, Y), 'cand', len(C0), 'D', sd,
          'net', sum(net.values()), sorted(set(net.values())), flush=True)
    if not (sd and sd[:3] == (6, 2, 1)):
        continue
    target = sd
    n = len(C)
    conf = [(i, j) for i in range(n) for j in range(i + 1, n)
            if tuple(x - y for x, y in zip(C[i], C[j])) in rs and twist[C[i]] == twist[C[j]] and hmom[C[i]] == hmom[C[j]]]
    adj = {i: set() for i in range(n)}
    for i, j in conf:
        adj[i].add(j); adj[j].add(i)
    rng = random.Random(0); best = Counter(); hit = None
    for trial in range(200):
        order = list(range(n)); rng.shuffle(order)
        S = []
        for i in order:
            if not adj[i] & set(S): S.append(i)
        ok2, al, _ = T.d_flat_support(M, [C[i] for i in S], L)
        st = T.stabiliser(M, e, al) if ok2 and al else None
        best[st] += 1
        if st == target:
            hit = al; print('  FOUND trial', trial, len(hit), flush=True); break
    if hit is None:
        print('  none', best.most_common(4)); continue
    def good(S_):
        ok_, al_, _ = T.d_flat_support(M, S_, L)
        return ok_ and len(al_) == len(S_) and T.stabiliser(M, e, S_) == target
    S = list(hit)
    for trial in range(10):
        cur = list(hit); order = list(cur); rng.shuffle(order)
        for c in order:
            tr = [x for x in cur if x != c]
            if good(tr): cur = tr
        if len(cur) < len(S): S = cur
    Gm = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in M.gvec(c)] for c in S]).T
    bb = -sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in M.gvec(L)])
    sol, params = Gm.gauss_jordan_solve(bb)
    P = list(params); m_ = len(S)
    w0 = np.array([float(x) for x in sol.subs({p: 0 for p in P})])
    A_ = np.array([[float(sol[i].diff(p)) for p in P] for i in range(m_)]) if P else np.zeros((m_, 0))
    lp = linprog(np.r_[np.zeros(len(P)), -1.0], A_ub=np.hstack([-A_, np.ones((m_, 1))]), b_ub=w0,
                 bounds=[(-1e3, 1e3)] * len(P) + [(None, 1)], method='highs')
    for den in (1, 2, 6, 12, 60, 420, 2520, 10 ** 4):
        t = [sp.Rational(Fr(float(x)).limit_denominator(den).numerator, Fr(float(x)).limit_denominator(den).denominator) for x in lp.x[:-1]]
        w = list(sol.subs(dict(zip(P, t))))
        if all(x > 0 for x in w): break
    assert Gm * sp.Matrix(w) == bb
    print('  trimmed', len(S), 'kernel', len(P), 'w>0', all(x > 0 for x in w), 'w', [str(x) for x in w])
    print('  stab', T.stabiliser(M, e, S), 'Y-neutral', all(M.ip(Y, c) == 0 for c in S), 'twists', Counter(twist[c] for c in S))
    print('  idx', [S_all.index(c) for c in S])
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
    for q in set(M.fields) - set(S):
        for ms in monomials(tuple(-x for x in iv(q))):
            res['psi', len(ms) + 1, rules([q] + [S[i] for i in ms])] += 1
    for ms in monomials((0,) * 22):
        res['vev-only', len(ms), rules([S[i] for i in ms])] += 1
    for k in sorted(res): print('  ', k, res[k])
    out.append(dict(Y=Y, S=S, w=w, stab=target))
pickle.dump(out, open(HERE / 'g14.pkl', 'wb'))
