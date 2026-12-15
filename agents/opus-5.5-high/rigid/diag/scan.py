# ruff: noqa  -- exploratory scratch (notes/rigid-diag-colour.md); PYTHONPATH=src:tests
"""Step 1-2: every family-type embedding of SU(3) x SU(2) with NON-REGULAR colour in classes
V, VI, VII: family number n, levels k3, k2, and the FI cone test on Cartan-neutral weights."""
import sys, time, pickle, itertools
sys.path.insert(0, 'tests')
import test_rigid_family_number as tf
from collections import Counter
import numpy as np
from scipy.optimize import linprog

SHIFTS = {'V': tf._A_V, 'VI': (2,4,2,2,4,0,0,0,0,0,3,1,2,3,4,5,0,0,1,4,0,0), 'VII': tf._A_VII}
IDX3 = {(0, 0): 0, (1, 0): 1, (0, 1): 1, (2, 0): 5, (0, 2): 5}

def idx2(k):
    return k * (k * k - 1) // 6

def levels(emb):
    k3 = sum(IDX3[c] * k for rep in emb for c, k in rep)
    k2 = sum(len(tf._su3_weights(*c)) * idx2(k) for rep in emb for c, k in rep)
    return k3, k2

def colour_type(emb):
    """'regular' if colour is one 3 or 3bar of one factor (times an SU(2) singlet)."""
    copies = sum(k for rep in emb for c, k in rep if c in ((1, 0), (0, 1)))
    sext = sum(k for rep in emb for c, k in rep if c in ((2, 0), (0, 2)))
    facs = tuple(f for f, rep in enumerate(emb) if any(c != (0, 0) for c, _ in rep))
    return copies, sext, facs

def occ(part):
    for n1 in (0, 1):
        n = [n1]
        for l in part: n.append(n[-1] - l)
        if all(x in (0, 1) for x in n): return n

def main(cls):
    t0 = time.time()
    a = SHIFTS[cls]
    f = tf._fields(a)
    net = tf._net_irreps(f)
    states = sorted({q for q, t in f})
    L = [sum(q[i] * n for (q, t), n in f.items()) for i in range(22)]
    OCC = {q: [occ(p) for p in tf._labels(q)] for q in states}
    b = -np.array([float(x) for x in L])
    embs = list(tf._embeddings(net))
    if cls == 'V':  # N does not use the SU(6)s: add colour copies there by hand
        base = [e for e in embs if tf._family_number(net, e)[1]]
        ext = []
        six = [(((1, 0), 1),) + ((((0, 0), 1),) * 3), (((0, 1), 1),) + ((((0, 0), 1),) * 3),
               (((0, 0), 1),) * 6, (((2, 0), 1),), (((0, 2), 1),)]
        for e in base:
            for s1, s2 in itertools.product(six, six):
                ext.append((e[0], s1, s2) + e[3:])
        embs = ext
    out = []
    for emb in embs:
        n, ok = tf._family_number(net, emb)
        if not ok:
            continue
        copies, sext, facs = colour_type(emb)
        if copies == 1 and sext == 0:
            continue  # regular colour
        W = [[w for c, k in rep for w in tf._irrep_weights(c, k)] for rep in emb]
        neutral = [q for q in states if all(sum(W[fc][i][j] for fc, o in enumerate(OCC[q])
                                                 for i, x in enumerate(o) if x) == 0 for j in range(3))]
        A = np.array([[float(x) for x in q] for q in neutral]).T
        res = linprog(np.zeros(len(neutral)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(neutral), method='highs')
        out.append(dict(emb=emb, n=n, copies=copies, sext=sext, facs=facs, lv=levels(emb), cone=res.status == 0,
                        nneutral=len(neutral)))
    print(cls, 'non-regular colour family-type:', len(out), 'cone pass:', sum(o['cone'] for o in out), f'{time.time()-t0:.0f}s', flush=True)
    st = Counter((abs(o['n']), o['copies'], o['sext'], o['facs'], o['cone']) for o in out)
    for k, v in sorted(st.items()):
        print(' |n|=%d copies=%d sext=%d facs=%s cone=%s : %d' % (*k, v))
    pickle.dump(dict(out=out, L=L), open(f'local/scratch/diag/scan_{cls}.pkl', 'wb'))

if __name__ == '__main__':
    for c in sys.argv[1:]:
        main(c)
