"""Search of vacua of S5, S5b, S5c with as many vevs as broken U(1) (used by e6_model_s5.py).

With an anomalous U(1) the D-terms read sum n_i q_i = -Tr q. Each vertex of this polytope has
linearly independent charges: no product of the vevs is neutral, so W = 0 on it to all orders, and
every term (fields) x (vevs) is one definite monomial that a matrix inversion finds. The walk goes
from vertex to vertex and scores: F-term sources absorbed by fields that are off, heavy D d and
Hu L pairs, one light doublet pair, u d d of the light states, rank of the Yukawa matrices.
Only fields neutral under the hidden group are used. This is a sample, not a complete list.
Run: PYTHONPATH=... python FILE ORB5.pkl FIELDS.pkl CASE SECONDS [SEED]   (paths: e6_model_s5.py)
"""

import itertools
import pickle
import sys
import time
from pathlib import Path

import e6_model_s5 as s5
import e6_susy_shifts as ss
import numpy as np
import sympy as sp
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def rank(m):
    """Generic rank of a matrix of orders, -1 = forbidden."""
    return int((maximum_bipartite_matching(csr_matrix((m >= 0).astype(int))) >= 0).sum())


class Walk:
    def __init__(self, point, seed=0):
        gi, roots = point.st.gi, s5.hidden_roots(point)
        self.rng = np.random.default_rng(seed)
        self.src = [x for x in {x.key: x for x in point.fields}.values() if x.neutral
                    and not (x.zero and x.a == 0)
                    and all(abs(np.array(x.q) @ gi @ r) < 1e-6 for r in roots)]
        self.on = [x for x in self.src if not x.zero]
        self.b2s = np.array([i for i, x in enumerate(self.src) if not x.zero])
        self.c = list(sp.Matrix([x.q for x in self.on]).rref()[1])
        self.a = np.array([x.q for x in self.on], float)[:, self.c]
        self.t = np.array(point.T, float)[self.c]
        self.v = np.array([s5.Rules.vector(x) for x in self.on])
        g, _ = s5.matter(point)
        self.g = g | {"F": (self.src,), "N N": (self.src, self.src)}
        self.ops, self.rc = {}, {}
        for k in ("F", "N N", "D d", "Hu L", "Q u Hu", "Q d L", "L e L", "u d d"):
            ops = list(itertools.product(*self.g[k]))
            kd = np.array([[any(x.a in t for x in o) for t in ((1,), (2, 4), (3,))] for o in ops])
            v = np.array([np.sum([s5.Rules.vector(x) for x in o], 0) for o in ops])
            self.ops[k] = v, kd, ops
            shape = [len(x) for x in self.g[k]]
            self.rc[k] = self.rng.uniform(.5, 1.5, shape) * self.rng.choice([-1, 1], shape)

    def orders(self, b, name):
        """Number of vevs of every term on the vertex b, -1 if the rules forbid it."""
        v, kd, ops = self.ops[name]
        n = len(ops[0])
        m = -v[:, self.c] @ np.linalg.inv(self.a[b])
        k = np.round(m)
        tot, size = v + k @ self.v[b], n + k.sum(1)
        s1, s2 = -1 - tot[:, 14] / 6, -1 - tot[:, 15] / 6
        ok = (np.abs(m - k).max(1) < 1e-6) & (k.min(1) >= 0) & (s1 > -1e-6) & (s2 > -1e-6)
        ok &= (np.abs(s1 - np.round(s1)) < 1e-6) & (np.abs(s2 - np.round(s2)) < 1e-6)
        for j, (mod, w) in enumerate(zip(s5.Rules.MOD, (0, 0, 0, 0, 0, 1, 1), strict=True)):
            ok &= np.round(tot[:, 16 + j] - w) % (3 if j == 6 else mod) == 0      # moduli: R6 = 3
        a, on = np.array([self.on[i].a for i in b]), k > .5
        has = [kd[:, i] | on[:, np.isin(a, t)].any(1) for i, t in enumerate(((1,), (2, 4), (3,)))]
        out = np.where(ok & (has[0] | has[1] & has[2]) & (size >= 3), k.sum(1), -1)
        for i in np.flatnonzero(ok & (size == 3)):
            vevs = [self.on[x] for x, c in zip(b, k[i], strict=True) for _ in range(int(c))]
            out[i] = 3 - n if s5.any_cubic([*ops[i], *vevs]) else -1
        return out.reshape([len(x) for x in self.g[name]]).astype(int)

    def coef(self, name, o, v=.4):
        return np.where(o >= 0, self.rc[name] * v ** np.maximum(o, 0.), 0)

    def score(self, b):
        f, n = self.orders(b, "F"), self.orders(b, "N N")
        off = np.ones(len(self.src), bool)
        off[self.b2s[b]] = False
        j = np.flatnonzero((f >= 0) & off)
        lost = 0
        if len(j):
            m = np.where(off & (n[j] < f[j][:, None]), n[j], -1)
            lost = len(j) - rank(m)
        o = {k: self.orders(b, k) for k in self.ops if k not in ("F", "N N")}
        info = {"unabsorbed": lost, "sources": sorted(f[j].tolist()),
                "D d": rank(o["D d"]), "Hu L": rank(o["Hu L"])}
        nd, nh = len(self.g["D d"][0]), len(self.g["Hu L"][0])
        x, y = (np.linalg.svd(self.coef(k, o[k])) for k in ("D d", "Hu L"))
        i, k = (x[1] > 1e-9).sum(), (y[1] > 1e-9).sum()
        ld, ll = x[2][i:], y[2][k:]
        t = np.einsum("uab,ia,jb->uij", self.coef("u d d", o["u d d"]), ld, ld)
        info["u d d"] = udd = round(float(abs(t - t.transpose(0, 2, 1)).max()), 12)
        sc = -5 * lost - .3 * len(j) + 3 * info["D d"] + 3 * min(info["Hu L"], nh - 1)
        sc -= 1.2 * max(0, 10 + np.log10(udd + 1e-12)) if i == nd else 6
        if k == nh - 1:
            h = y[0][:, -1]
            w = np.arange(1, len(ll) + 1) / 2                  # some choice of Hd
            down = np.einsum("qdl,id,al,a->qi", self.coef("Q d L", o["Q d L"]), ld, ll, w)
            le = np.einsum("lem,al,bm->abe", self.coef("L e L", o["L e L"]), ll, ll)
            le = np.einsum("abe,a->be", le - le.transpose(1, 0, 2), w)
            up = np.einsum("quh,h->qu", self.coef("Q u Hu", o["Q u Hu"]), h)
            yuk = [np.linalg.svd(z)[1] for z in (up, down, le)]
            info["Yukawa ranks"] = [int((z > 1e-8).sum()) for z in yuk]
            info["top"] = float(yuk[0][0])
            two = np.array([z.a in (2, 4) for z in self.g["Hu L"][0]])
            info["Hu in theta^2, theta^4"] = round(float((h[two] ** 2).sum()), 3)
            sc += 3 + 3 * sum(info["Yukawa ranks"]) + 1.5 * max(-4, np.log10(yuk[0][0] + 1e-9))
        elif k == nh:
            sc -= 1
        return sc, info

    def start(self):
        while True:
            r = linprog(self.rng.random(len(self.on)), A_eq=self.a.T, b_eq=-self.t,
                        method="highs-ds")
            b = np.flatnonzero(r.x > 1e-9)
            if len(b) == len(self.c):
                return b.tolist()

    def pivot(self, b, j):
        """(neighbouring vertex with field j on, degenerate?) or None."""
        inv = np.linalg.inv(self.a[b])
        x, d = -self.t @ inv, self.a[j] @ inv
        t = np.where(d > 1e-9, x / np.where(d > 1e-9, d, 1), np.inf)
        if t.min() == np.inf:
            return None
        c = list(b)
        c[int(self.rng.choice(np.flatnonzero(t < t.min() + 1e-9)))] = j
        if len(set(c)) < len(c) or abs(np.linalg.det(self.a[c])) < 1e-6:
            return None
        return c, (-self.t @ np.linalg.inv(self.a[c])).min() < 1e-9

    def run(self, seconds):
        seen, t0 = {}, time.time()
        while time.time() - t0 < seconds:
            b = list(list(seen)[self.rng.integers(len(seen))]) if seen else self.start()
            cur, stale, temp = self.score(b)[0], 0, 4.
            while stale < 200 and time.time() - t0 < seconds:
                got = self.pivot(b, int(self.rng.integers(len(self.on))))
                if got is None:
                    stale += .2
                    continue
                key = tuple(sorted(got[0]))
                if not got[1] and key not in seen:
                    seen[key] = self.score(list(key))
                new = cur - 1.5 if got[1] else seen[key][0]
                if new > cur or self.rng.random() < np.exp((new - cur) / temp):
                    stale = 0 if new > cur else stale
                    b, cur = list(key), new
                else:
                    stale += 1
                temp = max(.3, temp * .995)
        return seen


def main(orb, fld, case, seconds, seed=0):
    st, data = ss.Start(orb), pickle.loads(Path(fld).read_bytes())[case]
    p = s5.Point(st, case, data)
    p = s5.Point(st, case, data, s5.spectrum_at(orb, p, case, [s5.higgs(p)]))
    w = Walk(p, int(seed))
    seen = w.run(float(seconds))
    print(case, "vertices", len(seen), "all sources absorbed",
          sum(not x[1]["unabsorbed"] for x in seen.values()))
    for b, (sc, info) in sorted(seen.items(), key=lambda x: -x[1][0])[:6]:
        print(round(sc, 1), b, info)
        print("   ", [(w.on[i].a, list(w.on[i].q), list(w.on[i].d)) for i in b])


if __name__ == "__main__":
    main(*sys.argv[1:])
