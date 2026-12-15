# ruff: noqa
"""F-term charge test (gauge + twist sum = 0 mod 6 + H at cubic order) and astra's block rule
(factor_allowed) on a minimal conflict-free D-flat support of the model-12 SM vacuum."""
import pickle, random, sys, itertools, time
from collections import Counter, namedtuple
from fractions import Fraction as Fr
from math import lcm
import sympy as sp
from common import *
from strings4d.class_v_sources import factor_allowed
t0 = time.time()
M, d = load(*THREE[12])
chains, embs = M.embeddings()
e = embs[0, 4]
D_ = pickle.load(open(HERE / 'sm12.pkl', 'rb'))
C, Y = D_['C'], D_['Y']
best = pickle.load(open(HERE / 'sm12_support.pkl', 'rb'))
target = (6, 2, 1, (2, 6, 6))
rs = set(M.roots)
twist = {tuple(fr(x) for x in q): t for (q, t, r), n in d['fields'].items()}
hmom = {tuple(fr(x) for x in q): tuple(fr(x) for x in r) for (q, t, r), n in d['fields'].items()}
V = namedtuple('V', 'left right scalar_h')
vraw = pickle.load(open(HERE / 'verts12.pkl', 'rb'))
vert = {q: V(l, tuple(sp.Rational(x) for x in r), tuple(sp.Rational(x) for x in h)) for q, [(k, l, r, h)] in vraw.items()}


def good(S):
    ok, alive, h = T.d_flat_support(M, S, None)
    return ok and len(alive) == len(S) and T.stabiliser(M, e, S) == target


# minimal support by greedy removal (several random orders)
S0 = [C[i] for i in best]
assert good(S0)
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
bestS = S0
for trial in range(30):
    S = list(S0); order = list(range(len(S))); rng.shuffle(order)
    for i in order:
        T_ = [x for x in S if x != S0[i]]
        if good(T_):
            S = T_
    if len(S) < len(bestS):
        bestS = S
        print('support', len(S), f'{time.time()-t0:.0f}s', flush=True)
S = bestS
ker = T.nullspace([list(col) for col in zip(*[M.gvec(c) for c in S])], len(S))
print('support size', len(S), 'rank', T.rank([M.gvec(c) for c in S], 22), 'kernel dim', len(ker))
print('twists of vevs', Counter(twist[c] for c in S))
pickle.dump(S, open(HERE / 'sm12_min.pkl', 'wb'))

# integer coordinates for the meet-in-the-middle enumeration
den = lcm(*(x.denominator for q in M.fields for x in M.gvec(q)))
def iv(q):
    return tuple(int(x * den) for x in M.gvec(q))
SI = [iv(c) for c in S]
DMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8   # vev insertions
half = DMAX // 2 + 1
sums = {}
for k in range(0, half + 1):
    for ms in itertools.combinations_with_replacement(range(len(S)), k):
        v = tuple(map(sum, zip(*(SI[i] for i in ms)))) if ms else (0,) * 22
        sums.setdefault(v, []).append(ms)
print('half sums', len(sums), f'{time.time()-t0:.0f}s', flush=True)


def monomials(tgt):
    """All multisets of vev indices (size <= DMAX) with charge sum tgt."""
    out = set()
    for v, lst in sums.items():
        w = tuple(a - b for a, b in zip(tgt, v))
        if w in sums:
            for m1 in lst:
                for m2 in sums[w]:
                    if len(m1) + len(m2) <= DMAX:
                        out.add(tuple(sorted(m1 + m2)))
    return out


def rules(fields):
    tw_ok = sum(twist[q] for q in fields) % 6 == 0
    if not tw_ok:
        return 'twist'
    if len(fields) == 3:
        hs = tuple(map(sum, zip(*(hmom[q] for q in fields))))
        if hs != (1, 1, 1):
            return 'H'
    if len(fields) >= 3 and not factor_allowed([vert[q] for q in fields]):
        return 'block'
    return 'pass'


res = Counter(); low = {}
# vev-only monomials
for ms in monomials((0,) * 22):
    if not ms: continue
    r = rules([S[i] for i in ms])
    res['vev-only', len(ms), r] += 1
# psi sources: psi not a vev
Sset = set(S)
for q in set(M.fields) - Sset:
    for ms in monomials(tuple(-x for x in iv(q))):
        if not ms: continue
        r = rules([q] + [S[i] for i in ms])
        res['psi', len(ms) + 1, r] += 1
for k in sorted(res): print(k, res[k])
print(f'{time.time()-t0:.0f}s')
