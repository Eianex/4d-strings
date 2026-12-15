# ruff: noqa
"""Trim the F-cubic-safe support of the k_Y = 5/3 vacuum, exact D-flat weights, conflicts, and the
charge test (twist, H at cubic order, block rule) for vev-only and psi.phi^n terms up to DMAX."""
import sys, pickle, time, random, itertools
from collections import Counter
from fractions import Fraction as Fr
from math import lcm
import numpy as np
from scipy.optimize import linprog
DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
sys.argv = ['pipeline.py', '12', '0']
exec(open(__file__.replace('hl_verify.py', 'pipeline.py')).read().split('summary = Counter()')[0])
e = embs[0, 4]
H_ = pickle.load(open(HERE / 'hl.pkl', 'rb'))
Y, C = H_['Y'], H_['alive']
target = (6, 2, 1, (2, 6, 6))
idx = pickle.load(open(HERE / 'hl_greedy.pkl', 'rb'))[0]
S = [C[i] for i in idx]


def good(S):
    ok, alive, h = T.d_flat_support(M, S, None)
    return ok and len(alive) == len(S) and T.stabiliser(M, e, S) == target


assert good(S)
rng = random.Random(0)
best = S
for trial in range(20):
    cur = list(S); order = list(cur); rng.shuffle(order)
    for c in order:
        tr = [x for x in cur if x != c]
        if good(tr): cur = tr
    if len(cur) < len(best): best = cur
S = best
print('trimmed support', len(S), f'{time.time()-t0:.0f}s', flush=True)
K = T.nullspace([list(col) for col in zip(*[M.gvec(c) for c in S])], len(S))
lp = linprog(np.zeros(len(K)), A_ub=-np.array([[float(k[i]) for k in K] for i in range(len(S))]),
             b_ub=-np.ones(len(S)), bounds=[(None, None)] * len(K), method='highs')
for den in (1, 2, 6, 12, 60, 420, 2520, 10 ** 4, 10 ** 6):
    t = [Fr(x).limit_denominator(den) for x in lp.x]
    w = [sum(tk * k[i] for tk, k in zip(t, K)) for i in range(len(S))]
    if all(x > 0 for x in w): break
g = lcm(*(x.denominator for x in w)); w = [x * g for x in w]
print('kernel dim', len(K), 'exact w > 0', all(x > 0 for x in w), 'D-flat exact',
      all(sum(wi * M.gvec(c)[j] for wi, c in zip(w, S)) == 0 for j in range(22)))
print('w', [int(x) for x in w])
print('conflict-free', not any(tuple(x - y for x, y in zip(a_, b_)) in rs and twist[a_] == twist[b_] and hmom[a_] == hmom[b_]
                              for a_, b_ in itertools.combinations(S, 2)))
print('stabiliser', T.stabiliser(M, e, S), 'Y neutral', all(M.ip(Y, c) == 0 for c in S))
print('twists', Counter(twist[c] for c in S))
singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
pickle.dump(dict(S=S, w=w, idx=[singlets.index(c) for c in S]), open(HERE / 'hl_final.pkl', 'wb'))
print('support indices in sorted singlets', [singlets.index(c) for c in S])
# charge test
den = lcm(*(x.denominator for q in M.fields for x in M.gvec(q)))
iv = lambda q: tuple(int(x * den) for x in M.gvec(q))
SI = [iv(c) for c in S]
half = DMAX // 2 + 1
sums = {}
for k in range(0, half + 1):
    for ms in itertools.combinations_with_replacement(range(len(S)), k):
        v = tuple(map(sum, zip(*(SI[i] for i in ms)))) if ms else (0,) * 22
        sums.setdefault(v, []).append(ms)
print('half sums', len(sums), f'{time.time()-t0:.0f}s', flush=True)
def monomials(tg):
    out = set()
    for v, lst in sums.items():
        w2 = tuple(a_ - b_ for a_, b_ in zip(tg, v))
        if w2 in sums:
            for m1 in lst:
                for m2 in sums[w2]:
                    if 0 < len(m1) + len(m2) <= DMAX:
                        out.add(tuple(sorted(m1 + m2)))
    return out
res = Counter(); ex = {}
for ms in monomials((0,) * 22):
    r = rules([S[i] for i in ms]); res['vev-only', len(ms), r] += 1
    if r == 'pass': ex.setdefault(('vev-only', len(ms)), ms)
Sset = set(S)
for q in set(M.fields) - Sset:
    for ms in monomials(tuple(-x for x in iv(q))):
        r = rules([q] + [S[i] for i in ms]); res['psi', len(ms) + 1, r] += 1
        if r == 'pass': ex.setdefault(('psi', len(ms) + 1), (q, ms))
for k in sorted(res): print(k, res[k])
for k, v in sorted(ex.items()): print('first passing', k)
print(f'{time.time()-t0:.0f}s')
