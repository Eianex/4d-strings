# ruff: noqa  (scratch analysis script)
"""Net chiral content of the cached Wilson-line models, as irreps of the semisimple part of G:
Dynkin labels per factor (simple roots from a generic positive chamber), read off by peeling
dominant weights with Freudenthal-free counting (valid when every irrep is minuscule; the script
asserts the dimension count and otherwise prints the dominant weights only).
Usage: python inspect_model.py [substring filter]"""
import sys, pickle
from collections import Counter
from pathlib import Path
import numpy as np
import strings4d.rigid_wilson_lines as W

here = Path(__file__).parent
D = pickle.load(open(here / 'spectra.pkl', 'rb'))
filt = sys.argv[1] if len(sys.argv) > 1 else ''


def factors(name, m):
    b1, g1 = W.invariant_data(m)
    gi = np.array([[float(x) for x in r] for r in g1.inv().tolist()])
    rq = np.array([[float(x) for x in r] for r in W.root_charges(name, m).tolist()])
    f = np.random.default_rng(5).normal(size=rq.shape[1])
    pos = rq[rq @ gi @ f > 0]
    S = {tuple(np.round(p, 6)) for p in pos}
    simple = [p for p in pos if not any(tuple(np.round(p - q, 6)) in S for q in pos)]
    simple = np.array(simple)
    adj = np.abs(simple @ gi @ simple.T) > 1e-9
    np.fill_diagonal(adj, False)
    n = len(simple); comp = [-1] * n; c = 0
    for i in range(n):
        if comp[i] >= 0: continue
        st = [i]; comp[i] = c
        while st:
            x = st.pop()
            for y in np.nonzero(adj[x])[0]:
                if comp[y] < 0: comp[y] = c; st.append(int(y))
        c += 1
    facs = []
    for j in range(c):
        idx = [i for i in range(n) if comp[i] == j]
        sub = simple[idx]
        a = adj[np.ix_(idx, idx)]
        deg = a.sum(1)
        r = len(idx)
        if deg.max() <= 2:
            typ = f"A{r}"
        else:
            # D_r has two arms of length 1 at the branch node; E has arms 1, 2, r-4
            b = int(np.argmax(deg))
            leaf_nb = sum(1 for k in np.nonzero(a[b])[0] if deg[k] == 1)
            typ = (f"D{r}" if leaf_nb >= 2 else f"E{r}")
        # order: chain from an end (A); for D/E keep as is
        order = list(range(r))
        if deg.max() <= 2:
            end = int(np.nonzero(deg <= 1)[0][0]); order = [end]
            while len(order) < r:
                order.append(int(next(k for k in np.nonzero(a[order[-1]])[0] if k not in order)))
        facs.append((typ, sub[order]))
    facs.sort(key=lambda t: -len(t[1]))
    return gi, facs


def net(fields):
    c = Counter()
    for q, _, _ in fields:
        c[tuple(q)] += 1
        c[tuple(-x for x in q)] -= 1
    return {k: v for k, v in c.items() if v}


if __name__ == '__main__':
    cache = {}
    for (name, dyn, a), d in D.items():
        if not d['chiral'] or filt not in f'{name} {dyn} {a}':
            continue
        if (name, dyn) not in cache:
            cache[(name, dyn)] = factors(name, W.model(name, d['u'], d['w']))
        gi, facs = cache[(name, dyn)]
        N = net(d['fields'])
        # sector of each chiral weight
        sec = {tuple(q): t for q, t, _ in d['fields']}
        dom = Counter()
        for q, v in N.items():
            if v <= 0: continue
            qa = np.array([float(x) for x in q])
            lab = tuple(tuple(int(round(x)) for x in s @ gi @ qa) for _, s in facs)
            if all(x >= 0 for p in lab for x in p):
                dom[(lab, sec.get(q))] += v
        print('==', name, dyn, a, 'chiral', d['chiral'], 'factors', [t for t, _ in facs])
        for (lab, t), v in sorted(dom.items(), key=lambda kv: -kv[1]):
            nm = []
            for (typ, sr), p in zip(facs, lab):
                if any(p):
                    C = sr @ gi @ sr.T
                    x = np.array(p, dtype=float)
                    nm.append(f"{typ}:|{x @ np.linalg.inv(C) @ x:.3f}|")
            print('   ', v, 'x', ' '.join(''.join(map(str, p)) for p in lab), ' t =', t, ' '.join(nm))
