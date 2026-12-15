# ruff: noqa  (scratch: Standard-Model-like reading of one model)
"""Usage: python report.py NAME PLANE_INDEX(1-based) 'a tuple' [embedding index]
Prints the gauge group, the field content under the chosen regular three-family embedding
SU(3)_c x SU(2)_w (all left-handed fields P and the net content N, by SU(3) x SU(2) irreps), where
the families sit (twisted sector), and what else is charged."""
import pickle, sys, ast
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import sympy as sp
import strings4d.rigid_lattice_census as C
from strings4d.rigid_wilson_lines import invariant_data

here = Path(__file__).parent
name, pi, a = sys.argv[1], int(sys.argv[2]), ast.literal_eval(sys.argv[3])
ei = int(sys.argv[4]) if len(sys.argv) > 4 else 0
tag = name.replace('^', '')
p = pickle.load(open(here / f'census_{tag}.pkl', 'rb'))['planes'][pi - 1]
d = pickle.load(open(here / f'models_{tag}.pkl', 'rb'))[(pi - 1, a)]
u, w = np.array(p['u']), np.array(p['w'])
m = C.background(name, u, w)
_, g1 = invariant_data(m)
_, rq = C.i_root_charges(name, m, u, w)
gi = np.array([[float(x) for x in row] for row in g1.inv().tolist()])
print(name, 'background', pi, 'roots of I:', p['label'], '+ U(1)^%d' % (22 - p['gauge_rank']), '|O(I)| =', p['O_I'])
print('shift a =', a, '| fields', d['nfields'], '| chiral', d['chiral'], '| GS', d['gs'], '| anomalous U(1):', d['anomalous'])
print('regular family numbers', dict(sorted(d['reg'].items())), '| diagonal-weak', dict(sorted(d['dia'].items())))
facs = C.factors_of(rq.astype(float), gi)
print('factors:', [C.dynkin_label(C.dynkin_type(np.array(f), np.eye(22))) if False else len(f) for f in facs], '(positive roots per factor)')
embs = [e for e in d['three'] if e[0] == 'regular']
print('three-family regular embeddings:', len(embs))
e = embs[ei]
al, be, ga = (np.array(x, dtype=float) for x in (e[2], e[3], e[4][0]))
fi = e[1]
print('colour in factor', fi, '(positive roots %d)' % len(facs[fi]), '| weak root in factor',
      next(j for j, f in enumerate(facs) if any(np.allclose(r, ga) or np.allclose(r, -ga) for r in f)))
qs = [(q, t, rb, n) for (q, t, rb), n in d['fields'].items()]
Q = np.array([[float(sp.Rational(x)) for x in q] for q, _, _, _ in qs])
la = np.rint(Q @ gi @ al).astype(int); lb = np.rint(Q @ gi @ be).astype(int); lc = np.rint(Q @ gi @ ga).astype(int)
names = {(1, 0, 1): '(3,2)', (0, 1, 1): '(3b,2)', (1, 0, 0): '(3,1)', (0, 1, 0): '(3b,1)', (0, 0, 1): '(1,2)', (0, 0, 0): '(1,1)'}


def decompose(sel, sign_net=False):
    mm = Counter()
    for i, (q, t, rb, n) in enumerate(qs):
        if sel(i):
            mm[(la[i], lb[i], lc[i])] += n
            if sign_net:
                mm[(-la[i] - 0, -lb[i], -lc[i])] += 0
    out = {}
    for (x, y, z) in list(mm):
        if x >= 0 and y >= 0 and z >= 0:
            k = C._rs_mult(mm, x, y, z)
            if k:
                out[(x, y, z)] = k
    return out


allp = decompose(lambda i: True)
print('\nall left-handed fields P under SU(3)c x SU(2)w:')
for k, v in sorted(allp.items(), key=lambda kv: -sum(kv[0])):
    print('  ', names.get(k, k), v)
for t in sorted({t for _, t, _, _ in qs}):
    dd = decompose(lambda i, t=t: qs[i][1] == t)
    col = {names.get(k, k): v for k, v in dd.items() if k[0] or k[1]}
    print('  twist label t =', t, ': coloured', col)
# net
net = C.net_content(d['fields'])
keys = list(net); NQ = np.array([[float(sp.Rational(x)) for x in k] for k in keys]); NV = np.array([net[k] for k in keys])
cols = C._coloured(np.rint(NQ @ gi @ al).astype(int), np.rint(NQ @ gi @ be).astype(int), np.rint(NQ @ gi @ ga).astype(int), NV)
print('net coloured content N:', {names.get(k, k): v for k, v in cols.items()})
f = C.wall_flags(d['fields'], g1, rq, e[2], e[3], e[4])
print('wall flags:', f)
