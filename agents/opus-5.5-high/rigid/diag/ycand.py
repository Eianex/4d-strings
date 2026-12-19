# ruff: noqa  -- scratch: analyse the (support, Y) pairs found without the conflict rule
import sys, pickle, time
from collections import Counter
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import dlib
res = pickle.load(open('local/scratch/diag/yall_VI_n3_first6.pkl', 'rb'))
states, L = dlib.data('VI')
out = []
for a in res:
    if a['status'] != 'found':
        continue
    em = dlib.Emb('VI', a['c'])
    eff = em.eff
    sup, ys = a['found'][0]
    print('== subgroup', a['i'], 'n', a['o']['n'], 'levels', a['o']['lv'], 'support', sup, 'nY', len(ys), flush=True)
    for n, s, y in ys[:4]:
        yn = dlib.ip(y, y)
        k3, k2 = a['o']['lv']
        kY = 2 * yn
        print('  Y n', n, 'sign', s, '|Y|^2', yn, 'kY', kY, 'sin2', F(k2) / (k2 + kY))
        cand = [i for i, (_, mu, v) in enumerate(eff) if dlib.ip(next(iter(v)), y) == 0]
        A = np.array([[float(x) for x in eff[i][1]] for i in cand]).T
        b = -np.array([float(x) for x in em.L])
        lp = linprog(np.zeros(len(cand)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(cand), method='highs')
        vecs = [{q: c * F(2 * k + 1, 3 * k + 7) for q, c in eff[i][2].items()} for k, i in enumerate(cand)]
        dim, peel = dlib.stab_char('VI', em, vecs)
        print('    candidates', len(cand), 'FI cone', lp.status == 0, 'generic stabiliser of C(Y):', dim, peel, flush=True)
        out.append(dict(i=a['i'], c=a['c'], o=a['o'], sup=sup, y=y, cand=cand, cone=lp.status == 0, dim=dim, peel=peel))
pickle.dump(out, open('local/scratch/diag/ycand.pkl', 'wb'))
