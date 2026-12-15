# ruff: noqa  -- scratch: PS -> SM obstruction and the 15+15bar extension (session 21)
import sys, pickle, itertools, sympy as sp
from collections import Counter, defaultdict
D = pickle.load(open(sys.argv[1], 'rb')); E = pickle.load(open(sys.argv[2], 'rb'))
fields, gi, pos, vev = D['fields'], D['gi'], D['pos'], D['vev']
roots = set(pos) | {tuple(-x for x in r) for r in pos}
ip = lambda x, y: (sp.Matrix([x]) * gi * sp.Matrix(y))[0]
sub = lambda x, y: tuple(p - q for p, q in zip(x, y))
add = lambda x, y: tuple(p + q for p, q in zip(x, y))
neg = lambda x: tuple(-p for p in x)
PQ, s6, h6, su2, mus, chiral = E['PQ'], E['s6'], E['h6'], E['su2'], E['mus'], E['chiral']
P = Counter(PQ.values())
info = {q: (t, r) for q, t, r, _ in fields}
for ie in (0, 1):
    e, yv = E['res'][ie]
    eo = [x for x in su2 if x != e][0]
    c = E['out'][ie]
    ps = [x for x in c if x['dim6'] > 1 or x['T3R'] != 0]
    print('SU2R', ie, 'PS-charged SM-singlet Y=0 fields:', len(ps))
    byp = defaultdict(list)
    for x in ps: byp[x['pq']].append(x)
    for pq, xs in byp.items():
        print('  pq mult', P[pq], 'conj', P.get(neg(pq), 0), 'dim6', xs[0]['dim6'], 'T3R', xs[0]['T3R'],
              'Toth', [x['Tother'] for x in xs], 'tw', [x['t'] for x in xs], 'n fields', len(xs))
    # all fields (any) with SM-singlet Y=0 and T3R != 0
    print('  T3R values over all SM-singlet Y=0 fields:', Counter(x['T3R'] for x in c))
# decomposition of the light spectrum under SU(6)_PS x SU(2) x SU(2) x SU(6)_h
groups = [s6, [su2[0], neg(su2[0])], [su2[1], neg(su2[1])], h6]
allr = [r for g in groups for r in g]
seen, reps = set(), Counter()
for pq in P:
    if pq in seen: continue
    o, todo = {pq}, [pq]
    while todo:
        x = todo.pop()
        for r in allr:
            y = add(x, r)
            if y in P and y not in o: o.add(y); todo.append(y)
    seen |= o
    dims = []
    for g in groups:
        oo, td = {pq}, [pq]
        while td:
            x = td.pop()
            for r in g:
                y = add(x, r)
                if y in o and y not in oo: oo.add(y); td.append(y)
        dims.append(len(oo))
    # orientation for 6 vs 6bar etc: sign of a cubic index on s6
    reps[(tuple(dims), P[pq])] += 1
for k, v in sorted(reps.items()): print(k, v)
