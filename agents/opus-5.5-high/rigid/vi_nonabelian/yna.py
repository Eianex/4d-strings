# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Y-first for the non-abelian route: hypercharge candidates on the commutant torus t' (before vevs),
L.Y = 0, Y-neutral effective fields, FI cone LP on them (no conflict constraint), generic stabiliser."""
import vi, sys, time, pickle, random, os
from embs import EMBS
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

D0 = os.path.dirname(vi.CACHE)

def ysols(name, lim):
    p = f'{D0}/ysna_{name}_{lim}.pkl'
    if os.path.exists(p): return pickle.load(open(p, 'rb'))
    e = vi.Emb(EMBS[name])
    sols, st, K = vi.ysearch(e, (), lim)
    pickle.dump((sols, st, K), open(p, 'wb'))
    return sols, st, K

def affine_Y(e, K, R):
    """Y affine space in 22-dim coordinates for one solution (rows R in V coords), with L.Y = 0."""
    cons = [[vi.ip(al, kv) for kv in K] for al in e.col + e.wk]
    V = vi.nullspace(cons, len(K)); D = len(V)
    Vvec = [[sum(v[k] * K[k][j] for k in range(len(K))) for j in range(22)] for v in V]
    Rr, piv = vi.rref([list(r) for r in R], D + 1)
    y0 = [F(0)] * D
    for i, p in enumerate(piv): y0[p] = Rr[i][D]
    dirs = vi.nullspace([r[:D] for r in Rr], D)
    vec = lambda y: [sum(y[i] * Vvec[i][j] for i in range(D)) for j in range(22)]
    Lv = vi.L()
    Ly0 = vi.ip(Lv, vec(y0)); Ld = [vi.ip(Lv, vec(d)) for d in dirs]
    if all(x == 0 for x in Ld):
        if Ly0 != 0: return None
        return vec(y0), [vec(d) for d in dirs]
    j = next(i for i, x in enumerate(Ld) if x)
    base = [a - Ly0 / Ld[j] * b for a, b in zip(y0, dirs[j])]
    dd = [[a - Ld[i] / Ld[j] * b for a, b in zip(dirs[i], dirs[j])] for i in range(len(dirs)) if i != j]
    return vec(base), [vec(d) for d in dd]

def cone(e, idx):
    if not idx: return False, None
    A = np.array([[float(x) for x in e.eff[i][1]] for i in idx]).T
    b = -np.array([float(x) for x in e.Lc])
    r = linprog(np.zeros(len(idx)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(idx), method='highs')
    return r.status == 0, (None if r.status else r.x)

if __name__ == '__main__':
    name = sys.argv[1]; lim = int(sys.argv[2])
    e = vi.Emb(EMBS[name]); t0 = time.time()
    sols, st, K = ysols(name, lim)
    print(name, 'Y pieces', len(sols), st, round(time.time() - t0, 1), flush=True)
    rep = [next(iter(v)) for k, mu, v in e.eff]
    out = []
    random.seed(0)
    for s, (nf, sign, R, net) in enumerate(sols):
        a = affine_Y(e, K, R)
        if a is None:
            print(s, 'L.Y != 0 forced'); continue
        base, dd = a
        # fields that can be neutral somewhere on the affine space: mu.(base + sum t dd) = 0 solvable
        Y = [x + sum(F(random.randint(-50, 50), random.randint(1, 30)) * d[j] for d in dd) for j, x in enumerate(base)]
        neutral = [i for i in range(len(e.eff)) if vi.ip(rep[i], Y) == 0]
        ok, w = cone(e, neutral)
        print(s, 'affdim', len(dd), 'neutral', len(neutral), 'cone', ok, flush=True)
        out.append(dict(s=s, base=base, dd=dd, Y=Y, neutral=neutral, cone=ok))
    pickle.dump(out, open(f'{D0}/yna_{name}.pkl', 'wb'))
