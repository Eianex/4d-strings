# ruff: noqa: E501, E741
"""Couplings of T3 of degree 6 and more as tensors of the hidden group, one simple factor at a time (task t3-small).

An invariant in a product of multiplets of SU(5) x SU(4) x SU(2)^3 is a combination of products of one invariant tensor for each factor.  Every neutral field is s(i) times a product of weight vectors
of the factors (Split); the invariant tensors of a factor on an ordered list of slots are the vectors of weight zero killed by its simple raising operators (small matrices).
Only the monomials with one source and the rest in S are written: the others do not enter F_x(S).  Base.primitive of t3_point_exact.py needs the whole orbit (millions of monomials at degree 7).
tensors(content, seeds) gives fixed combinations; add(...) stores one more independent coefficient in base.t.I.
"""

import itertools
from collections import defaultdict

import numpy as np


class Split:
    def __init__(self, base):
        m, self.base, ne = base.m, base, list(base.ne)
        q = np.array([m.v[i][:22] for i in ne], float) / 6 @ np.linalg.cholesky(m.gi)
        pos = base.pos
        act = []  # (root, {position: (position, coefficient)})
        for a in base.act:
            d = {pos[i]: (pos[l[0][0]], l[0][1]) for i, l in a.items()}
            assert all(len(l) == 1 for l in a.values())
            i, (j, _) = next(iter(d.items()))
            act.append((q[j] - q[i], d))
        r = np.array([x for x, _ in act])
        g = np.abs(r @ r.T) > 1e-6
        lab = -np.ones(len(r), int)
        n = 0
        for i in range(len(r)):
            if lab[i] < 0:
                st = [i]
                while st:
                    k = st.pop()
                    if lab[k] < 0:
                        lab[k] = n
                        st += np.flatnonzero(g[k]).tolist()
                n += 1
        self.nf, gen = n, r @ np.random.default_rng(5).normal(size=q.shape[1])
        self.act = []
        for k in range(n):
            up = [i for i in np.flatnonzero(lab == k) if gen[i] > 0]
            sim = [i for i in up if not any(np.abs(r[a] + r[b] - r[i]).max() < 1e-6 for a in up for b in up)]
            neg = [next(j for j in range(len(r)) if np.abs(r[j] + r[i]).max() < 1e-6) for i in sim]
            self.act.append(([act[i][1] for i in sim], [act[j][1] for j in neg]))
        # multiplets, weights under each factor
        par = list(range(len(ne)))

        def find(a):
            while par[a] != a:
                a = par[a]
            return a

        for _, d in act:
            for i, (j, _) in d.items():
                par[find(i)] = find(j)
        self.mult = np.array([find(i) for i in range(len(ne))])
        proj = []
        for k in range(n):
            _, s, vt = np.linalg.svd(r[lab == k], full_matrices=False)
            vt = vt[s > 1e-6]
            proj.append(np.round(q @ vt.T, 5) + 0.0)
        self.wt = [[tuple(x) for x in p.tolist()] for p in proj]
        # action of a simple root on the weight vectors of a factor, read along the reference line of the multiplet, and the signs s(i)
        self.rep, self.sign = [{} for _ in range(n)], np.ones(len(ne))
        for u in sorted(set(self.mult.tolist())):
            ii = np.flatnonzero(self.mult == u).tolist()
            at = {tuple(w[i] for w in self.wt): i for i in ii}
            assert len(at) == len(ii), "a weight twice in one multiplet"
            ref = [w[ii[0]] for w in self.wt]
            for k in range(n):
                line = [(at[tuple([*ref[:k], w, *ref[k + 1 :]])], w) for w in dict.fromkeys(self.wt[k][i] for i in ii)]
                self.rep[k][u] = [{w: (self.wt[k][d[i][0]], d[i][1]) for i, w in line if i in d} for d in self.act[k][0] + self.act[k][1]]
            seen, st = {ii[0]}, [ii[0]]
            while st:
                i = st.pop()
                for k in range(n):
                    for d, e in zip(self.act[k][0] + self.act[k][1], self.rep[k][u], strict=True):
                        if i in d:
                            j, c = d[i]
                            s = self.sign[i] * c / e[self.wt[k][i]][1]  # field = sign * product of weight vectors
                            if j not in seen:
                                seen.add(j)
                                self.sign[j] = s
                                st.append(j)
                            else:
                                assert abs(self.sign[j] - s) < 1e-9, "the multiplet is not a product"
            assert len(seen) == len(ii)
        self.memo = {}

    def factor(self, k, slots):
        """(tuples of weights, orthonormal rows) of the invariant tensors of factor k in the ordered slots (multiplets)."""
        key = (k, slots)
        if key in self.memo:
            return self.memo[key]
        ws = [sorted({self.wt[k][i] for i in np.flatnonzero(self.mult == u)}) for u in slots]
        half = len(ws) // 2
        a, b = [defaultdict(list) for _ in range(2)]
        for d, l in ((a, ws[:half]), (b, ws[half:])):
            for t in itertools.product(*l):
                d[tuple(np.round(np.sum(t, 0), 3) + 0.0)].append(t)
        tup = [x + y for s, l in a.items() for x in l for y in b.get(tuple(-np.array(s) + 0.0), [])]
        if not tup:
            self.memo[key] = ([], np.zeros((0, 0)))
            return self.memo[key]
        num, n = {t: i for i, t in enumerate(tup)}, len(self.act[k][0])
        rows = []
        for r in range(n):
            img = {}
            for t, i in num.items():
                for p, u in enumerate(slots):
                    e = self.rep[k][u][r].get(t[p])
                    if e:
                        v = (*t[:p], e[0], *t[p + 1 :])
                        img.setdefault(v, {})
                        img[v][i] = img[v].get(i, 0) + e[1]
            rows += list(img.values())
        m = np.zeros((len(rows), len(tup)))
        for i, r in enumerate(rows):
            for j, x in r.items():
                m[i, j] = x
        if len(m):
            ev, vec = np.linalg.eigh(m.T @ m)
            nl = vec[:, ev < 1e-8].T
        else:
            nl = np.eye(len(tup))
        self.memo[key] = (num, nl)
        return self.memo[key]

    def coefficients(self, mono, seed):
        """One fixed invariant tensor evaluated on monomials (positions) of one content; None if there is no invariant."""
        slots = tuple(sorted(self.mult[list(mono[0])].tolist()))
        rng, ten = np.random.default_rng(seed), []
        for k in range(self.nf):
            num, nl = self.factor(k, slots)
            if not len(nl):
                return None
            ten.append((num, rng.normal(size=len(nl)) @ nl))
        out = []
        for u in mono:
            by = defaultdict(list)
            for i in u:
                by[self.mult[i]].append(i)
            tot = 0.0
            for c in itertools.product(*[set(itertools.permutations(by[x])) for x in sorted(by)]):
                t, x = [i for l in c for i in l], 1.0
                for k, (num, v) in enumerate(ten):
                    j = num.get(tuple(self.wt[k][i] for i in t))
                    if j is None:
                        x = 0.0
                        break
                    x *= v[j]
                tot += x
            out.append(tot * np.prod(self.sign[list(u)]))
        return np.array(out)

    def add(self, monos, seeds=1):
        """monos: monomials (field numbers) of one content, one source and the rest in S.  Stores up to `seeds` invariants; returns how many are not zero there."""
        pos, n = self.base.pos, 0
        l = [tuple(pos[i] for i in u) for u in monos]
        for s in range(seeds):
            c = self.coefficients(l, 100 + s)
            if c is None or np.abs(c).max() < 1e-9:
                break
            self.base.t.add([tuple(u) for u in monos], c)
            n += 1
        return n
