# ruff: noqa
"""Model 13 (A8 A5 A5, anomalous U(1)): randomised maximal conflict-free sets among the D-alive
candidates of the k_Y = 17/3 vacuum; keep one whose D-flat part (FI included) leaves exactly
SU(3) x SU(2) x U(1)_Y. Then exact weights, stabiliser, conflicts."""
import sys, pickle, random
from collections import Counter
import sympy as sp
from scipy.optimize import linprog
TRIALS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
sys.argv = ['pipeline.py', '13', '0']
exec(open(__file__.replace('g13.py', 'pipeline.py')).read().split('summary = Counter()')[0])
recs = pickle.load(open(HERE / 'pipe_13_K2.pkl', 'rb'))
target = (6, 2, 1, (2, 6))
res = []
for r in recs:
    if r.get('fmilp') != 0:
        continue
    e, Y = embs[r['emb']], r['Y']
    S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
    C0 = [q for q in S_all if M.ip(q, Y) == 0]
    ok, C, _ = T.d_flat_support(M, C0, L)
    n = len(C)
    bad = [(i, j) for i in range(n) for j in range(i, n)
           if (q := tuple(-(x + y) for x, y in zip(C[i], C[j]))) in fset and rules([q, C[i], C[j]]) == 'pass']
    conf = [(i, j) for i in range(n) for j in range(i + 1, n)
            if tuple(x - y for x, y in zip(C[i], C[j])) in rs and twist[C[i]] == twist[C[j]] and hmom[C[i]] == hmom[C[j]]]
    print('emb', r['emb'], 'alive', n, 'cubic-bad', len(bad), 'conflicts', len(conf), 'stab(alive)', T.stabiliser(M, e, C), flush=True)
    adj = {i: set() for i in range(n)}
    for i, j in conf:
        adj[i].add(j); adj[j].add(i)
    rng = random.Random(0); best = Counter(); hit = None
    for trial in range(TRIALS):
        order = list(range(n)); rng.shuffle(order)
        S = []
        for i in order:
            if not adj[i] & set(S): S.append(i)
        ok2, al, _ = T.d_flat_support(M, [C[i] for i in S], L)
        st = T.stabiliser(M, e, al) if ok2 and al else None
        best[st] += 1
        if st == target:
            hit = al; print('  FOUND trial', trial, 'support', len(al), flush=True); break
    if hit is None:
        print('  none', best.most_common(4)); continue
    # exact weights: interior point of {w > 0: sum w c = -L} by averaging LP vertices is fiddly;
    # instead: minimal-norm solution in the exact affine space, shifted by an LP interior point
    G = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in M.gvec(c)] for c in hit]).T
    b = -sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in M.gvec(L)])
    sol, params = G.gauss_jordan_solve(b)
    P = list(params); m = len(hit)
    w0 = np.array([float(x) for x in sol.subs({p: 0 for p in P})])
    A = np.array([[float(sol[i].diff(p)) for p in P] for i in range(m)])
    lp = linprog(np.r_[np.zeros(len(P)), -1.0], A_ub=np.hstack([-A, np.ones((m, 1))]), b_ub=w0,
                 bounds=[(-1e3, 1e3)] * len(P) + [(None, 1)], method='highs')
    t = [sp.Rational(round(x * 8), 8) for x in lp.x[:-1]]
    w = sol.subs(dict(zip(P, t)))
    assert G * w == b
    pos = all(x > 0 for x in w)
    st = T.stabiliser(M, e, hit)
    print('  exact w>0', pos, 'kernel', len(P), 'stab', st, 'Y-neutral', all(M.ip(q, Y) == 0 for q in hit),
          'twists', Counter(twist[q] for q in hit))
    res.append(dict(emb=r['emb'], Y=Y, S=hit, w=[sp.Rational(x) for x in w], pos=pos, stab=st, nbad=len(bad)))
pickle.dump(res, open(HERE / 'g13.pkl', 'wb'))
