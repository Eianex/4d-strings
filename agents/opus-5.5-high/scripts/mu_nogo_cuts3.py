# ruff: noqa: E501
"""All sets of vevs at once: H_u protected by a covector, every pair massive, ranks 3, 3, 3, D = 0 (Cartan), every U(1) broken; exact cuts (mu-nogo, third part).

Master programme: which neutral components are on (z), their |v|^2 (a), the covector Y >= 0 on them that forbids H_u L for every L (pure light H_u), which entries exist (b),
a complete matching of every matrix. Cuts, each valid for every set of vevs:
  an entry with a covector Y' (Y' >= 0 on the set, Y'.entry > 0) needs a vev with Y' < 0;   an entry without a whole-number product on the set needs a vev outside it;
  a charge that stays unbroken needs a vev that carries it.
`impossible` closes the content for this H_u (floating point; smallest |v|^2 is EPS of the largest). `found` is a set with whole-number products (charges, torsion, m_i >= 0).
EVEN.json: names of the only components that may be on (a parity). Several components of a hidden multiplet may be on: D = 0 of the hidden roots is NOT asked here.
Run: python FILE CACHE.jsonl OUT.jsonl KEY SECONDS [H_u|-] [EVEN.json|-] [drop,drop] [one|-] [SEED] [H_d]     one: one component for each multiplet
"""

import json
import sys
import time

import numpy as np
import zero_scan as zs
from mu_nogo_necessary import Programme, split
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

EPS = 1e-3


class Master(Programme):
    def __init__(self, c, h, hd, even=None, drop=(), one=False, seed=0):
        super().__init__(c, False, drop)
        self.h, self.hd, self.rng = h, hd, np.random.default_rng(seed)
        self.on = [i for i in c.vev if even is None or c.name[i] in even]
        self.sums, self.cells, self.want = {}, [], {}
        for tag, (rows, cols, term, want) in c.matrices(h, hd).items():
            if tag in self.drop:
                continue
            self.want[tag] = want
            for a in rows:
                for b in cols:
                    t = term(a, b)
                    if t is not None and c.possible(t):
                        t = tuple(sorted(t))
                        k = (tuple(self.c.qi[list(t)].sum(0)), tuple(self.c.co[list(t)].sum(0) % self.c.div), tuple(self.c.ri[list(t)].sum(0)), len(t))
                        self.sums.setdefault(k, [len(self.sums), t])
                        self.cells.append((tag, a, b, self.sums[k][0]))
        self.ids = [t for _, t in self.sums.values()]
        self.cuts, self.memo = [], {}  # cut: (entry or None, set of positions in self.on)
        k, ns, nc, nv = self.x.shape[1], len(self.ids), len(self.cells), len(self.on)
        self.off = k, k + ns, k + ns + nc, k + ns + nc + nv
        self.size = self.off[3] + nv + 1
        self.fixed = self.rules(k, nv, one)

    def rules(self, k, nv, one):
        n0, n1, n2, n3 = self.off
        out, c = [], self.c
        for i, t in enumerate(self.ids):
            v = self.total(t)
            big = float(np.abs(v).sum())
            out.append(({**{q: v[q] for q in range(k) if v[q]}, n0 + i: big}, -np.inf, big))
        by = {}
        for i, (tag, a, b, s) in enumerate(self.cells):
            out.append(({n1 + i: 1.0, n0 + s: -1.0}, -np.inf, 0))
            for key in ((tag, "r", a), (tag, "c", b), (tag, "all")):
                by.setdefault(key, []).append(n1 + i)
        for key, ks in by.items():
            out.append((dict.fromkeys(ks, 1.0), *((self.want[key[0]], np.inf) if key[1] == "all" else (-np.inf, 1))))
        self.hopeless = [t for t, w in self.want.items() if w > 0 and (t, "all") not in by]
        for l in c.st(zs.L):  # noqa: E741
            v = self.total((self.h, l))
            out.append(({q: v[q] for q in range(k) if v[q]}, 0.01, np.inf))
        for i, f in enumerate(self.on):
            v = self.x[f] / self.scale
            big = float(np.abs(v).sum())
            out.append(({**{q: v[q] for q in range(k) if v[q]}, n2 + i: -big}, -big, np.inf))
            out.append(({n3 + i: 1.0, n2 + i: -1.0}, -np.inf, 0))
            out.append(({n3 + i: 1.0, n2 + i: -EPS}, 0, np.inf))
        for q in range(k - 3):
            s = self.scale[q]
            out.append(({**{n3 + i: self.x[f, q] / s for i, f in enumerate(self.on) if self.x[f, q]}, self.size - 1: c.t[q] / s}, 0, 0))
        if one:
            ms = {}
            for i, f in enumerate(self.on):
                ms.setdefault(c.mult[f], []).append(n2 + i)
            out += [(dict.fromkeys(ks, 1.0), -np.inf, 1) for ks in ms.values() if len(ks) > 1]
        return out

    def solve(self, seconds):
        """First any solution, then the largest set of vevs for the entries it uses."""
        n0, n1, n2, n3 = self.off
        z = self.milp(np.zeros(self.size), {}, seconds)
        if isinstance(z, str):
            return z, None, None
        used = sorted({self.cells[i][3] for i in range(n2 - n1) if z[n1 + i] > 0.5})
        cost = np.zeros(self.size)
        cost[n2:n3] = -1 - self.rng.random(n3 - n2)
        fix = {n0 + s: float(s in used) for s in range(n1 - n0)} | {i: float(z[i] > 0.5) for i in range(n1, n2)}
        y = self.milp(cost, fix, 20, 0.1)
        z = z if isinstance(y, str) else y
        return "candidate", [i for i in range(n3 - n2) if z[n2 + i] > 0.5], used

    def milp(self, cost, fix, seconds, gap=0.0):
        n0, n1, n2, n3 = self.off
        rows = self.fixed + [({**{n2 + i: 1.0 for i in vs}, **({n0 + s: -1.0} if s is not None else {})}, 0 if s is not None else 1, np.inf) for s, vs in self.cuts]
        r = [(i, q, x) for i, (d, _, _) in enumerate(rows) for q, x in d.items()]
        a = coo_matrix(([x for *_, x in r], ([i for i, *_ in r], [q for _, q, _ in r])), shape=(len(rows), self.size)).tocsr()
        lb, ub = np.zeros(self.size), np.ones(self.size)
        lb[: n0 - 3] = -1
        lb[-1] = 1e-3
        for i, x in fix.items():
            if x or i >= n1:
                lb[i] = ub[i] = x
        integ = np.zeros(self.size)
        integ[n0:n1] = integ[n2:n3] = 1
        z = milp(cost, integrality=integ, constraints=LinearConstraint(a, [x for _, x, _ in rows], [x for *_, x in rows]), bounds=Bounds(lb, ub), options={"time_limit": float(seconds), "mip_rel_gap": gap})
        return {2: "impossible", 1: "time"}.get(z.status, z.message) if z.x is None else z.x

    def look(self, s, used):
        """New cuts from the set s; every entry is looked at, not only the used ones."""
        c, new = self.c, 0
        fs = [self.on[i] for i in s]
        x = c.x[fs][:, :-3]
        _, sv, vh = np.linalg.svd(np.r_[x, np.zeros((x.shape[1], x.shape[1]))])
        if (sv > 1e-7).sum() < c.full:
            for y in vh[(sv > 1e-7).sum() :]:
                vs = [i for i, f in enumerate(self.on) if abs(c.x[f, :-3] @ y) > 1e-7]
                if vs:
                    self.cuts.append((None, vs))
                    new += 1
        good = set()
        for k, t in enumerate(self.ids):
            _, y = c.cone(c.target(t), fs)
            if y is not None:
                vs = [i for i, f in enumerate(self.on) if c.x[f] @ y < -1e-7]
                self.cuts.append((k, vs))
                new += k in used
                continue
            p = c.product(t, fs, seconds=3)
            if p:
                good.add(k)
            elif p == {}:
                good.add(k)
            elif p is None:
                self.cuts.append((k, [i for i in range(len(self.on)) if i not in set(s)]))
                new += k in used
            else:
                self.memo[k] = "undecided"
        return new, good


def run(c, h, hd, seconds, even=None, drop=(), one=False, seed=0, step=120):
    m, t0, n = Master(c, h, hd, even, drop, one, seed), time.time(), 0
    if m.hopeless:
        return {"answer": "impossible", "why": m.hopeless}
    while (left := seconds - (time.time() - t0)) > 1:
        n += 1
        a, s, used = m.solve(min(step, left))
        if s is None:
            return {"answer": a, "rounds": n, "cuts": len(m.cuts), "seconds": round(time.time() - t0)}
        new, good = m.look(s, set(used))
        print("   round", n, "on", len(s), "entries used", len(used), "good", len(set(used) & good), "cuts", len(m.cuts), round(time.time() - t0), "s", flush=True)
        if not new:
            fs = [m.on[i] for i in s]
            r = zs.score(c.matrices(h, hd), zs.ranks(c, h, hd, fs))
            return {"answer": "found", "score": r, "rounds": n, "seconds": round(time.time() - t0), "H_u": c.name[h], "H_d": c.name[hd], "names": [c.name[f] for f in fs], "undecided": len(m.memo)}
    return {"answer": "time", "rounds": n, "cuts": len(m.cuts), "seconds": round(time.time() - t0)}


def main(cache, out, key, seconds, hu="-", even="-", drop="", one="", seed="0", hd="-"):
    c = next(zs.cache(cache, {key}))
    hs = [c.name.index(hu)] if hu != "-" else sorted(c.top)
    ev = None if even == "-" else set(json.load(open(even, encoding="utf8")))
    for h in hs:
        for j in [x for x in c.st(zs.L) if hd in ('-', c.name[x])]:
            r = {"key": key, "even": even, "drop": drop, "one": one, "H_u": c.name[h], "H_d": c.name[j]} | run(c, h, j, float(seconds), ev, split(drop), one == "one", int(seed))
            print(json.dumps(r, default=lambda z: z.item()), flush=True)
            with open(out, "a", encoding="utf8") as f:
                f.write(json.dumps(r, default=lambda z: z.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
