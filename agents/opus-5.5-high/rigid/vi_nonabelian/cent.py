# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Centraliser c of H in g (exact for doublet blocks): t'-root multiplicities and simple factors."""
import vi, sys
from embs import EMBS
from fractions import Fraction as F
from collections import Counter, defaultdict

def centraliser(e):
    roots = vi.all_roots()
    # c = t' + span of root vectors combos commuting with H. Grade by t'-weight lam = tc(r) (nonzero).
    by = defaultdict(list)
    for r in roots:
        lam = e.tc(r)
        if any(lam): by[lam].append(r)
    out = {}
    ops = [[c] for c0 in e.col for c in (c0, vi.neg(c0))] + [e.wk, [vi.neg(r) for r in e.wk]]
    for lam, rs in by.items():
        # X = sum a_r E_r ; [E_s, X] = sum a_r N_{s,r} E_{r+s}: compute via action on the rep (faithful)
        st = vi.data()['states']
        rows = {}
        for oi, op in enumerate(ops):
            for a, r in enumerate(rs):
                for q in st:
                    v = {q: F(1)}
                    for s in op:
                        # [E_s, E_r] v = E_s E_r v - E_r E_s v
                        for q2, c in vi.E(s, vi.E(r, v)).items():
                            rows.setdefault((oi, q, q2), [F(0)] * len(rs))[a] += c
                        for q2, c in vi.E(r, vi.E(s, v)).items():
                            rows.setdefault((oi, q, q2), [F(0)] * len(rs))[a] -= c
        k = len(vi.nullspace(list(rows.values()), len(rs))) if rows else len(rs)
        if k: out[lam] = k
    return out

def simple_roots(e, c):
    import random
    rnd = random.Random(7); f = [F(rnd.randint(1, 10**6), 10**6) for _ in e.H]
    pos = [l for l in c if sum(a * b for a, b in zip(l, f)) > 0]
    ps = set(pos)
    return [l for l in pos if not any(vi.add(l, m, -1) in ps for m in pos if m != l)]

if __name__ == '__main__':
    for name in sys.argv[1:]:
        e = vi.Emb(EMBS[name])
        c = centraliser(e)
        ks = list(c); par = {x: x for x in ks}
        def fd(x):
            while par[x] != x: x = par[x]
            return x
        zero = (F(0),) * len(e.H)
        for a in ks:
            for b in ks:
                s = vi.add(a, b)
                if s in c or s == zero: par[fd(a)] = fd(b)
        comps = Counter(fd(x) for x in ks)
        print(name, 'rank', len(e.H), 'roots', sum(c.values()), 'dim', len(e.H) + sum(c.values()), 'components', sorted(comps.values(), reverse=True), 'mult>1', sum(1 for v in c.values() if v > 1), flush=True)
