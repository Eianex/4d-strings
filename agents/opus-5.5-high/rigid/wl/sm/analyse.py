# ruff: noqa
"""Full analysis of one vacuum: all-order sources with rules; vector-like mass matrices (generic
rank, lowest degree); Higgs, mu, top Yukawa, R-parity-violating and proton-decay operators;
one-loop beta coefficients of the massless SM-charged spectrum.
argv: model which supportfile|old [dmax]"""
import sys, time, pickle
from collections import Counter, defaultdict
import networkx as nx
from smv import *
mi, which, src = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
dmax = int(sys.argv[4]) if len(sys.argv) > 4 else 8
t0 = time.time()
V = Vac(mi, which)
M = V.M
S = V.S0 if src == 'old' else pickle.load(open(src, 'rb'))['S']
vac = Vacuum(V, S, dmax)
print('model', mi, 'support', len(S), 'kernel', len(vac.ker), 'stab', V.stab(S), 'conflict-free', V.conflict_free(S), flush=True)
# ---- F-terms
res = Counter(); passing = []
for q in M.fields:
    if q in vac.Sset: continue
    for n in vac.solutions(q):
        full = [q] + [s for s, k in zip(S, n) for _ in range(k)]
        r = V.rules(full)
        res[sum(n) + 1, r] += 1
        if r == 'pass': passing.append((sum(n) + 1, q, n))
vevonly = Counter()
if vac.ker:
    for n in vac.solutions(tuple(Fr(0) for _ in range(22))):
        if sum(n):
            vevonly[sum(n), V.rules([s for s, k in zip(S, n) for _ in range(k)])] += 1
print('psi sources (degree, rule):', sorted(res.items()))
print('vev-only (degree, rule):', sorted(vevonly.items()), f'{time.time()-t0:.0f}s', flush=True)
# ---- multiplets
lab = {q: V.sm(q) for q in vac.mult}
byrep = defaultdict(list)
for q in vac.mult:
    if q in vac.Sset: continue
    a, b, c, y = lab[q]
    byrep[(a, b, c), y].append(q)
print('SM multiplets by (rep, Y):', sorted(((NAMES[r], str(y)), len(v)) for (r, y), v in byrep.items() if r != (0, 0, 0) or y != 0))
# ---- vector-like masses
light = {}
report = []
for (r, y), xs in sorted(byrep.items(), key=str):
    rb = (r[1], r[0], r[2])
    if (r, y) == ((0, 0, 0), 0):
        continue
    if ((rb, -y) < (r, y)) and ((rb, -y) in byrep):
        continue
    xbs = byrep.get((rb, -y), [])
    selfconj = (rb, -y) == (r, y)
    G = nx.Graph()
    G.add_nodes_from(('a', i) for i in range(len(xs)))
    if not selfconj:
        G.add_nodes_from(('b', j) for j in range(len(xbs)))
    degs = Counter(); blocked = Counter()
    for i, x in enumerate(xs):
        for j, xb in enumerate(xbs):
            if selfconj and j <= i: continue
            d, n, rule = vac.term([x, xb], min_vevs=1)
            if d is not None:
                G.add_edge(('a', i), ('a', j) if selfconj else ('b', j)); degs[d] += 1
            elif n is not None:
                blocked[rule] += 1
    mt = nx.bipartite.maximum_matching(G, top_nodes=[('a', i) for i in range(len(xs))]) if not selfconj else nx.max_weight_matching(G, maxcardinality=True)
    rk = (len(mt) // 2) if not selfconj else len(mt)
    # lowest degree at which the matching is reached
    report.append(((NAMES[r], str(y)), len(xs), len(xbs), rk, dict(sorted(degs.items())), dict(blocked)))
    print('  ', NAMES[r], 'Y', y, 'n', len(xs), 'nbar', len(xbs), 'generic mass rank', rk, 'allowed by degree', dict(sorted(degs.items())), 'blocked', dict(blocked), flush=True)
print(f'{time.time()-t0:.0f}s', flush=True)
pickle.dump(dict(S=S, passing=passing, res=res, report=report), open(HERE / f'analyse_{mi}_{which}_{Path(src).stem}.pkl', 'wb'))
# ---- SM operators
net = Counter()
for (r, y), xs in byrep.items():
    net[r, y] += len(xs)
c3 = (1, 0) if net[(1, 0, 1), Fr(1, 6)] - net[(0, 1, 1), Fr(-1, 6)] == 3 else (0, 1)
c3b = (c3[1], c3[0])
TYPES = {'Q': ((*c3, 1), Fr(1, 6)), 'u': ((*c3b, 0), Fr(-2, 3)), 'd': ((*c3b, 0), Fr(1, 3)),
         'L': ((0, 0, 1), Fr(-1, 2)), 'e': ((0, 0, 0), Fr(1)), 'Hu': ((0, 0, 1), Fr(1, 2))}
F_ = {k: byrep.get(v, []) for k, v in TYPES.items()}
print('field counts', {k: len(v) for k, v in F_.items()}, 'colour 3 =', c3)
import itertools as it
OPS = {'top Yukawa Q u Hu': ('Q', 'u', 'Hu'), 'bottom Q d Hd': ('Q', 'd', 'L'), 'lepton L e Hd': ('L', 'e', 'L'),
       'RPV Q L d': ('Q', 'L', 'd'), 'RPV u d d': ('u', 'd', 'd'), 'RPV L L e': ('L', 'L', 'e'),
       'dim-5 Q Q Q L': ('Q', 'Q', 'Q', 'L'), 'dim-5 u u d e': ('u', 'u', 'd', 'e')}
ops = {}
for name, tys in OPS.items():
    best = Counter(); nall = 0; blockedc = Counter(); example = None
    lists = [F_[t] for t in tys]
    seen = set()
    for combo in it.product(*lists):
        key = tuple(sorted(zip(tys, combo)))
        if key in seen: continue
        seen.add(key)
        nall += 1
        d, n, rule = vac.term(list(combo))
        if d is not None:
            best[d] += 1
            if example is None or d < example[0]: example = (d, combo)
        elif n is not None:
            blockedc[rule] += 1
    ops[name] = (nall, dict(sorted(best.items())), dict(blockedc))
    print('  ', name, 'combinations', nall, 'allowed by degree', dict(sorted(best.items())), 'charge-allowed but blocked', dict(blockedc), flush=True)
# ---- beta coefficients and sin^2 theta_W (one loop, heuristic)
import math
e = V.e
def bcoef(fields):
    b3 = sum(Fr(M.ip(q, e[0])) ** 2 for q in fields) / 4 - 9
    b2 = sum(Fr(M.ip(q, e[2])) ** 2 for q in fields) / 4 - 6
    bY = sum(M.ip(q, V.Y) ** 2 for q in fields)
    return b3, b2, bY
kY = 2 * M.ip(V.Y, V.Y)
def run(b3, b2, bY, Ms=5e17, MZ=91.1876, aem=1 / 127.95):
    Lg = math.log(Ms / MZ) / (2 * math.pi)
    s2 = 1 / (1 + kY) - aem * Lg * (float(bY) - float(kY) * float(b2)) / (1 + float(kY))
    ainv = (1 / aem - (float(b2) + float(bY)) * Lg) / (1 + float(kY))
    a3inv = ainv + float(b3) * Lg
    return s2, ainv, a3inv
full = bcoef([q for q in M.fields if q not in vac.Sset])
print('k_Y', kY, 'full massless spectrum b3, b2, bY =', [str(x) for x in full], 'sin2, 1/alpha_string, 1/alpha3(MZ) =', run(*full))
# light spectrum after the generic mass matrices (counts per type)
DIM = {(0, 0, 0): (1, 1), (0, 0, 1): (1, 2), (1, 0, 0): (3, 1), (0, 1, 0): (3, 1), (1, 0, 1): (3, 2), (0, 1, 1): (3, 2)}
lb3 = lb2 = lbY = Fr(0)
inv = {v: k for k, v in NAMES.items()}
for (nm, ys), nx_, nb_, rk, _, _ in report:
    r = inv[nm]; y = Fr(ys); c, w2 = DIM[r]
    selfc = ((r[1], r[0], r[2]), -y) == (r, y)
    nlight = (nx_ - 2 * rk) if selfc else (nx_ + nb_ - 2 * rk)
    lb3 += nlight * (Fr(1, 2) * w2 if c == 3 else 0)
    lb2 += nlight * (Fr(1, 2) * c if w2 == 2 else 0)
    lbY += nlight * c * w2 * y * y
light = (lb3 - 9, lb2 - 6, lbY)
print('light spectrum (generic masses) b3, b2, bY =', [str(x) for x in light], 'sin2, 1/alpha_string, 1/alpha3(MZ) =', run(*light))
need = (1 / (1 + float(kY)) - 0.2312) * (1 + float(kY)) / (math.log(5e17 / 91.1876) / (2 * math.pi) / 127.95)
print('b_Y - k_Y b_2 needed for 0.2312:', need, 'MSSM has', 11 - float(kY))
print('MSSM only (3 families + 1 Higgs pair) b = (-3, 1, 11):', run(-3, 1, 11))
pickle.dump(dict(S=S, passing=passing, res=res, report=report, ops=ops, full=full, kY=kY, light=light),
            open(HERE / f'analyse_{mi}_{which}_{Path(src).stem}.pkl', 'wb'))
print(f'{time.time()-t0:.0f}s')
