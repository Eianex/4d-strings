# ruff: noqa  (scratch analysis script)
"""Regular family indices of the chiral Wilson-line models in spectra.pkl.
For each model: factors of G, and for every regular embedding (colour = one A2 per factor, weak =
any root orthogonal to it) the (3,2) multiplicity n of the net chiral content N = P - conj(P) and
whether the coloured content is exactly n families (family-type)."""
import sys, pickle
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sp
import strings4d.rigid_wilson_lines as W

here = Path(__file__).parent
D = pickle.load(open(here / 'spectra.pkl', 'rb'))

S3 = [  # Weyl group of SU(3) acting on Dynkin labels (a, b), with sign
    (lambda a, b: (a, b), 1), (lambda a, b: (-a, a + b), -1), (lambda a, b: (a + b, -b), -1),
    (lambda a, b: (-a - b, a), 1), (lambda a, b: (b, -a - b), 1), (lambda a, b: (-b, -a), -1)]


def mult(M, a, b, c):
    """Racah-Speiser multiplicity of the SU(3) x SU(2) irrep (a, b; c) in the signed weight
    multiset M {(a, b, c): n}."""
    tot = 0
    for f, s in S3:
        x, y = f(a + 1, b + 1)
        for cc, s2 in ((c + 1, 1), (-(c + 1), -1)):
            tot += s * s2 * M.get((x - 1, y - 1, cc - 1), 0)
    return tot


def analyse(m, name, fields):
    b1, g1 = W.invariant_data(m)
    gi = np.array([[float(x) for x in r] for r in g1.inv().tolist()])
    rq = np.array([[float(x) for x in r] for r in W.root_charges(name, m).tolist()])
    ip = rq @ gi @ rq.T
    rng = np.random.default_rng(3).normal(size=rq.shape[1])
    pos = rq[rq @ gi @ rng > 0]
    # factors
    n = len(pos)
    adj = np.abs(pos @ gi @ pos.T) > 1e-9
    comp = [-1] * n; c = 0
    for i in range(n):
        if comp[i] >= 0: continue
        st = [i]; comp[i] = c
        while st:
            x = st.pop()
            for y in np.nonzero(adj[x])[0]:
                if comp[y] < 0: comp[y] = c; st.append(int(y))
        c += 1
    Q = np.array([[float(x) for x in q] for q, _, _ in fields])
    net = Counter()
    for q, _, _ in fields:
        net[tuple(q)] += 1
        net[tuple(-x for x in q)] -= 1
    keys = [k for k, v in net.items() if v]
    NQ = np.array([[float(x) for x in k] for k in keys]); NV = np.array([net[k] for k in keys])
    res = Counter(); fam = Counter()
    for f in range(c):
        idx = [i for i in range(n) if comp[i] == f]
        P = pos[idx]
        # one colour A2 in this factor
        col = None
        for i in range(len(P)):
            for j in range(i + 1, len(P)):
                if abs(P[i] @ gi @ P[j] + 1) < 1e-9:
                    col = (P[i], P[j]); break
            if col: break
        if col is None:
            continue
        al, be = col
        weak = [r for r in pos if abs(r @ gi @ al) < 1e-9 and abs(r @ gi @ be) < 1e-9]
        la = np.rint(NQ @ gi @ al).astype(int); lb = np.rint(NQ @ gi @ be).astype(int)
        for ga in weak:
            lc = np.rint(NQ @ gi @ ga).astype(int)
            M = Counter()
            for x, y, z, v in zip(la, lb, lc, NV):
                M[(int(x), int(y), int(z))] += int(v)
            # coloured dominant irreps
            cols = {}
            for (x, y, z) in list(M):
                if x >= 0 and y >= 0 and z >= 0 and (x, y) != (0, 0):
                    mm = mult(M, x, y, z)
                    if mm: cols[(x, y, z)] = mm
            nq = cols.get((1, 0, 1), 0)
            ok = nq != 0 and cols == {(1, 0, 1): nq, (0, 1, 1): -nq, (0, 1, 0): 2 * nq, (1, 0, 0): -2 * nq}
            res[abs(nq)] += 1
            if ok: fam[abs(nq)] += 1
    return res, fam


if __name__ == '__main__':
    models = {}
    for (name, dyn, a), d in sorted(D.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        if not d['chiral']:
            continue
        key = (name, dyn)
        if key not in models:
            models[key] = W.model(name, d['u'], d['w'])
        res, fam = analyse(models[key], name, d['fields'])
        print(name, dyn, a, 'chiral', d['chiral'], 'GS', d['gs'], 'anom', d['anomalous'],
              '| family-type regular |n|:', dict(sorted(fam.items())), flush=True)
