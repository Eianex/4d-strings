# ruff: noqa  -- scratch: the VI three-family candidate (colour diag SU(7) x SU(6)_2, weak root of SU(7))
import sys, pickle, time
from collections import Counter
from fractions import Fraction as F
import dlib
r = pickle.load(open('local/scratch/diag/yjoint_VI_n3_0_99.pkl', 'rb'))
x = [a for a in r if a['status'] == 'cap'][0]
c = x['c']
em = dlib.Emb('VI', c)
eff = em.eff
states, L = dlib.data('VI')
print('neff', len(eff), 'dim t', len(em.t))
for k, (sup, ny, comp) in enumerate(x['tried'][:3]):
    w = dlib.exact_weights(em, sup)
    print('support', sup, 'exact weights', w)
    vecs = [eff[j][2] for j in sup]
    # full 22-dim Cartan check
    cart = [F(0)] * 22
    for wi, v in zip(w, vecs):
        nrm = sum(cc * cc for cc in v.values())
        for q, cc in v.items():
            cart = [a + wi * cc * cc * b / nrm for a, b in zip(cart, q)]
    print('  Cartan == -L:', tuple(cart) == tuple(-a for a in L))
    roots = list(dlib.root_index())
    off = any(dlib.v3._overlap(va, dlib.E('VI', rr, vb)) for va in vecs for vb in vecs for rr in roots)
    print('  off-diagonal D-terms:', off)
    vw = [{q: cc for q, cc in v.items()} for v in vecs]
    dim, peel = dlib.stab_char('VI', em, vw)
    print('  stabiliser dim', dim, 'peel', peel)
    vevs = [next(iter(v)) for v in vecs]
    ys, comp = dlib.ysearch('VI', em, vevs=vevs, singlets=True, budget=100000)
    ys2, comp2 = dlib.ysearch('VI', em, vevs=vevs, singlets=False, budget=100000)
    print('  Y full', len(ys), comp, ' Y relaxed (no singlet conditions)', len(ys2), comp2, [(n, s) for n, s, _ in ys2][:5])
    R, basis, st = dlib.first_moments('VI', em, extra=vevs)
    print('  first moments on the torus:', st, len(basis))
    pickle.dump(dict(c=c, sup=sup, w=w, vecs=vecs, ys2=ys2), open(f'local/scratch/diag/cand_{k}.pkl', 'wb'))
