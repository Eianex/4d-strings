# ruff: noqa
"""Search conflict-free D-flat supports (stabiliser SU(3)xSU(2)xSU(3)_hid x U(1)_Y) with no cubic
source (psi.phi.phi or phi.phi.phi passing twist, H and block rule); then the full source count up
to degree DMAX on each survivor."""
import pickle, random, sys, itertools, time
from collections import Counter, namedtuple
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
target = (6, 2, 1, (2, 6, 6))
rs = set(M.roots)
twist = {tuple(fr(x) for x in q): t for (q, t, r), n in d['fields'].items()}
hmom = {tuple(fr(x) for x in q): tuple(fr(x) for x in r) for (q, t, r), n in d['fields'].items()}
V = namedtuple('V', 'left right scalar_h')
vraw = pickle.load(open(HERE / 'verts12.pkl', 'rb'))
vert = {q: V(l, tuple(sp.Rational(x) for x in r), tuple(sp.Rational(x) for x in h)) for q, [(k, l, r, h)] in vraw.items()}
fset = set(M.fields)


def rules(fields):
    if sum(twist[q] for q in fields) % 6:
        return 'twist'
    if len(fields) == 3 and tuple(map(sum, zip(*(hmom[q] for q in fields)))) != (1, 1, 1):
        return 'H'
    if len(fields) >= 3 and not factor_allowed([vert[q] for q in fields]):
        return 'block'
    return 'pass'


n = len(C)
bad = set()
for i in range(n):
    for j in range(i, n):
        q = tuple(-(a + b) for a, b in zip(C[i], C[j]))
        if q in fset and rules([q, C[i], C[j]]) == 'pass':
            bad.add((i, j))
conf = set((i, j) for i in range(n) for j in range(i + 1, n)
           if tuple(a - b for a, b in zip(C[i], C[j])) in rs and twist[C[i]] == twist[C[j]] and hmom[C[i]] == hmom[C[j]])
selfbad = {i for i, j in bad if i == j}
print('cubic-bad pairs', len(bad), 'self', len(selfbad), 'conflicts', len(conf), f'{time.time()-t0:.0f}s', flush=True)
adj = {i: set() for i in range(n)}
for i, j in bad | conf:
    if i != j: adj[i].add(j); adj[j].add(i)


def good(S):
    ok, alive, h = T.d_flat_support(M, S, None)
    return ok and len(alive) == len(S) and T.stabiliser(M, e, S) == target


rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
found = []
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 300):
    order = [i for i in range(n) if i not in selfbad]; rng.shuffle(order)
    S = []
    for i in order:
        if not adj[i] & set(S): S.append(i)
    ok, alive, h = T.d_flat_support(M, [C[i] for i in S], None)
    if not ok: continue
    A = [C.index(a) for a in alive]
    if T.stabiliser(M, e, [C[i] for i in A]) == target:
        # trim
        for i in list(A):
            B = [x for x in A if x != i]
            if good([C[x] for x in B]): A = B
        key = tuple(sorted(A))
        if key not in found:
            found.append(key)
            print('trial', trial, 'F-cubic-safe SM support of size', len(A), f'{time.time()-t0:.0f}s', flush=True)
pickle.dump(found, open(HERE / 'sm12_fsafe3.pkl', 'wb'))
print('found', len(found))
