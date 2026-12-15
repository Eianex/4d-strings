# ruff: noqa  (scratch)
"""Kernel-1 Standard-Model supports by exact Caratheodory reduction (no FI term).

A D-flat support S (w > 0, sum w s = 0) breaks exactly the roots not orthogonal to span(S). If
d is a kernel vector, w + t d stays D-flat; at the first t where some w_j hits 0, j lies in the
support of d, so dropping it keeps span(S) (hence the unbroken group) and leaves w > 0 on the
rest. Repeating ends at kernel dimension 1. Random conflict-free starting sets and random kernel
directions give many such supports; each is scored by its exact all-order source towers (number
of fields psi with some gauge-invariant psi * prod phi^n, then the lowest degree).
argv: tag K record-index restarts [seed]."""
import sys, time, itertools, pickle, random
from collections import Counter
from fractions import Fraction as Fr
from math import lcm, gcd, ceil
import numpy as np
from scipy.optimize import linprog
from cv import *
t0 = time.time()
tag, K, ri, NR = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 0
R = pickle.load(open(HERE / f'hyp_{tag}_K{K}.pkl', 'rb'))[ri]
X = Census(*MODELS[tag]); M = X.M
e, Y, Calive = X.embs[R['emb']], R['Y'], R['alive']
target = T.stabiliser(M, e, Calive)
rank_t = T.rank([M.gvec(c) for c in Calive], 22)
print('==', tag, 'record', ri, 'k_Y', R['kY'], 'alive', len(Calive), 'target', target, 'rank', rank_t, flush=True)
n = len(Calive)
conf = {i: set() for i in range(n)}
for i, j in itertools.combinations(range(n), 2):
    a_, b_ = Calive[i], Calive[j]
    if tuple(x - y for x, y in zip(a_, b_)) in X.rs and X.twist[a_] == X.twist[b_] and X.hmom[a_] == X.hmom[b_]:
        conf[i].add(j); conf[j].add(i)
CUBIC = int(sys.argv[7]) if len(sys.argv) > 7 else 0
selfbad = set()
if CUBIC:                     # also avoid every pair (or square) with a rule-passing cubic source
    nb = 0
    for i in range(n):
        for j in range(i, n):
            q = tuple(-(x + y) for x, y in zip(Calive[i], Calive[j]))
            if q in X.fset and X.rules([q, Calive[i], Calive[j]]) == 'pass':
                nb += 1
                if i == j: selfbad.add(i)
                else: conf[i].add(j); conf[j].add(i)
    print('cubic-bad pairs', nb, 'squares', len(selfbad), flush=True)


def kern(S):
    return T.nullspace([list(col) for col in zip(*S)], len(S))


def start(rng):
    order = list(range(n)); rng.shuffle(order)
    pick = []
    for i in order:
        if i not in selfbad and not conf[i] & set(pick):
            pick.append(i)
    S = [Calive[i] for i in pick]
    ok, alive, _ = T.d_flat_support(M, S, None)
    if not ok or T.rank([M.gvec(c) for c in alive], 22) < rank_t:
        return None
    return alive


def pos_weights(S):
    Kb = kern(S)
    lp = linprog(np.zeros(len(Kb)), A_ub=-np.array([[float(k[i]) for k in Kb] for i in range(len(S))]),
                 b_ub=-np.ones(len(S)), bounds=[(None, None)] * len(Kb), method='highs')
    if lp.status != 0:
        return None
    for den in (1, 6, 60, 840, 10 ** 4, 10 ** 6, None):
        t = [Fr(x).limit_denominator(den) if den else Fr(x) for x in lp.x]
        w = [sum(tk * k[i] for tk, k in zip(t, Kb)) for i in range(len(S))]
        if all(x > 0 for x in w):
            return w
    print('    exact rounding failed', min(w), flush=True)
    return None


def reduce(S, w, rng):
    """Drop one vev at a time: j must lie in the support of the kernel (so the span is kept) and
    S minus j must still carry strictly positive D-flat weights."""
    S = list(S)
    while True:
        Kb = kern(S)
        if len(Kb) == 1:
            k = Kb[0]
            if k[0] < 0: k = [-x for x in k]
            L_ = lcm(*[x.denominator for x in k]); k = [x * L_ for x in k]
            g = 0
            for x in k: g = gcd(g, int(x))
            return S, [int(x) // g for x in k]
        order = [j for j in range(len(S)) if any(b[j] for b in Kb)]
        rng.shuffle(order)
        for j in order:
            S2 = S[:j] + S[j + 1:]
            if pos_weights(S2) is not None:
                S = S2
                break
        else:
            return S, None                # several disjoint positive circuits: kernel > 1


def tower(S, n0, q):
    eqs = [(tuple(s[j] for s in S), -q[j]) for j in range(22)]
    sol = T.solve_affine(eqs, len(S))
    if sol is None:
        return None
    npart, nb = sol
    j = min(range(len(S)), key=lambda i: n0[i])
    for m in range(n0[j]):
        t = (m - npart[j]) / n0[j]
        if all((a + t * b).denominator == 1 for a, b in zip(npart, n0)):
            tmin = max(-a / b for a, b in zip(npart, n0))
            tt = t + ceil(tmin - t)
            return [int(a + tt * b) for a, b in zip(npart, n0)]
    return None


def min_source(S, q):
    """Lowest-degree n >= 0 integer with sum n s = -q (MILP, then exact check), or None."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    A = np.array([[float(s[j]) for s in S] for j in range(22)])
    b = -np.array([float(x) for x in q])
    res = milp(np.ones(len(S)), constraints=LinearConstraint(A, b - 1e-9, b + 1e-9),
               integrality=np.ones(len(S)), bounds=Bounds(0, 200), options=dict(time_limit=20))
    if res.status != 0 or res.x is None:
        return None
    nn = [int(round(x)) for x in res.x]
    if all(sum(k * s[j] for k, s in zip(nn, S)) == -q[j] for j in range(22)):
        return nn
    return None


def score(S, n0):
    Sset = set(S)
    srcs = []
    for q in M.fields:
        if q in Sset:
            continue
        if n0 is not None:
            n1 = tower(S, n0, q)
        else:
            if T.solve_affine([(tuple(s[j] for s in S), -q[j]) for j in range(22)], len(S)) is None:
                continue
            n1 = min_source(S, q)
        if n1 is not None:
            srcs.append((1 + sum(n1), q, n1))
    return srcs


def circuit(rng):
    """Kernel-1 support: a random conflict-free D-flat set (max support), a strictly positive
    D-flat point on it, then conic Caratheodory with one vev c kept: -c = sum_b w_b b, drop the
    b's one at a time along kernel directions of B until B is independent. Float search, exact
    verification (B independent of rank = target rank, -c strictly inside cone(B))."""
    S0 = start(rng)
    if S0 is None:
        tries['start'] += 1
        return None
    G = np.array([[float(x) for x in M.gvec(q)] for q in S0]).T
    lp = linprog(np.zeros(len(S0)), A_eq=G, b_eq=np.zeros(22), bounds=[(1, None)] * len(S0), method='highs')
    if lp.status != 0:
        tries['interior'] += 1
        return None
    ci = rng.randrange(len(S0))
    c = S0[ci]
    B = [q for i, q in enumerate(S0) if i != ci]
    w = np.array([lp.x[i] / lp.x[ci] for i in range(len(S0)) if i != ci])
    while True:
        A = np.array([[float(x) for x in M.gvec(q)] for q in B]).T
        u, sv, vt = np.linalg.svd(A)
        rk = int((sv > 1e-9 * sv[0]).sum())
        if rk < len(B):
            ker = vt[rk:]
            d = rng_np.normal(size=len(ker)) @ ker
            neg = d < -1e-12
            if not neg.any():
                d = -d; neg = d < -1e-12
            ratios = np.where(neg, w / np.where(neg, -d, 1), np.inf)
            j = int(np.argmin(ratios))
            w = w + ratios[j] * d
            w[j] = 0
            keep = [i for i in range(len(B)) if w[i] > 1e-9 * w.max()]
            B = [B[i] for i in keep]; w = w[keep]
            continue
        break
    if len(B) != rank_t:
        tries['rank' + str(len(B))] += 1
        return None
    S = [c] + B
    Kb = kern(S)
    if len(Kb) != 1:
        tries['kernel'] += 1
        return None
    k = Kb[0]
    if k[0] < 0: k = [-x for x in k]
    if min(k) <= 0:
        tries['boundary'] += 1
        return None
    L_ = lcm(*[x.denominator for x in k]); k = [x * L_ for x in k]
    g = 0
    for x in k: g = gcd(g, int(x))
    return S, [int(x) // g for x in k]


rng = random.Random(SEED)
rng_np = np.random.default_rng(SEED)
MODE = sys.argv[6] if len(sys.argv) > 6 else 'hom'
best, seen = [], set()
tries = Counter()
for it in range(NR):
    if MODE == 'circ':
        r = circuit(rng)
    else:
        S0 = start(rng)
        if S0 is None:
            tries['start'] += 1; continue
        w0 = pos_weights(S0)
        r = reduce(S0, w0, rng)
    tries[r is not None] += 1
    if r is None:
        continue
    S, n0 = r
    key = frozenset(S)
    if key in seen:
        continue
    seen.add(key)
    kd = len(kern(S))
    assert T.rank([M.gvec(x) for x in S], 22) == rank_t and X.conflict_free(S)
    assert T.stabiliser(M, e, S) == target
    srcs = [x for x in score(S, n0) if x[0] >= 3]          # bilinears psi.phi are absent
    degs = sorted(d for d, _, _ in srcs)
    print(f'  {it}: support {len(S)}, kernel {kd}, fields with sources {len(srcs)}, lowest degrees {degs[:8]} {time.time()-t0:.0f}s', flush=True)
    best.append((kd, len(srcs), -(degs[0] if degs else 999), S, n0, srcs))
print('attempts', dict(tries))
best.sort(key=lambda x: (x[0], x[1], x[2]))
pickle.dump([dict(kernel=b[0], S=b[3], n0=b[4], srcs=b[5]) for b in best[:200]], open(str(HERE / f'vac2_{tag}_{ri}_s{SEED}.pkl'), 'wb'))  # noqa
print('best (kernel, towers, lowest degree):', [(b[0], b[1], -b[2]) for b in best[:10]])
print('done', f'{time.time()-t0:.0f}s')
