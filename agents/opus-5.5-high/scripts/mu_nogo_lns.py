# ruff: noqa: E501
"""Local branching on the programme of mu_nogo_cuts3.py: from a protected D-flat set to a better one, at most K vevs changed, as many matched entries as possible (mu-nogo).

The cuts are valid for every set and are kept from step to step. Every count that is accepted uses whole-number products (charges, torsion, m_i >= 0) on the set itself.
Run: python FILE CACHE.jsonl OUT.jsonl KEY SECONDS START.jsonl [SEED] [EVEN.json|-] [drop]      START: lines with key, H_u, H_d, names (the line with the best score is used)
"""

import json
import sys
import time

import mu_nogo_cuts3 as mc
import numpy as np
import zero_scan as zs
from mu_nogo_necessary import split
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


class Local(mc.Master):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        n1, soft = self.off[1], []
        of = {}
        for i, (tag, *_) in enumerate(self.cells):
            of.setdefault(tag, set()).add(n1 + i)
        for d, lo, hi in self.fixed:  # the wanted ranks become bounds from above
            tag = next((t for t, s in of.items() if set(d) == s and lo == self.want[t]), None)
            soft.append((d, -np.inf, lo) if tag else (d, lo, hi))
        self.fixed = soft
        self.seen = {}

    def good(self, fs):
        """Entries with a product on fs; results on supersets and subsets are reused through the cuts."""
        s, out = set(fs), set()
        pos = {f: i for i, f in enumerate(self.on)}
        here = {pos[f] for f in fs}
        bad = {k for k, vs in self.cuts if k is not None and not here & set(vs)}
        for k, t in enumerate(self.ids):
            if k in bad:
                continue
            if any(p <= s for p in self.seen.get(k, [])):
                out.add(k)
                continue
            _, y = self.c.cone(self.c.target(t), fs)
            if y is not None:
                self.cuts.append((k, [i for i, f in enumerate(self.on) if self.c.x[f] @ y < -1e-7]))
                continue
            p = self.c.product(t, fs, seconds=2)
            if p is None:
                self.cuts.append((k, [i for i in range(len(self.on)) if i not in here]))
            elif p is not False:
                out.add(k)
                self.seen.setdefault(k, []).append(set(p))
        return out

    def count(self, fs):
        g, got = self.good(fs), {}
        for tag in self.want:
            r = sorted({a for t, a, _, _ in self.cells if t == tag})
            c = sorted({b for t, _, b, _ in self.cells if t == tag})
            ok = np.zeros((len(r), len(c)), bool)
            for t, a, b, s in self.cells:
                if t == tag and s in g:
                    ok[r.index(a), c.index(b)] = True
            got[tag] = min(self.want[tag], int((zs.matching(ok)[0] >= 0).sum())) if len(r) else 0
        return got

    def step(self, inc, k, seconds):
        n0, n1, n2, n3 = self.off
        here = {i for i, f in enumerate(self.on) if f in inc}
        rows = self.fixed + [({**{n2 + i: 1.0 for i in vs}, **({n0 + s: -1.0} if s is not None else {})}, 0 if s is not None else 1, np.inf) for s, vs in self.cuts]
        rows.append(({n2 + i: (-1.0 if i in here else 1.0) for i in range(len(self.on))}, -np.inf, k - len(here)))
        r = [(i, q, x) for i, (d, _, _) in enumerate(rows) for q, x in d.items()]
        a = coo_matrix(([x for *_, x in r], ([i for i, *_ in r], [q for _, q, _ in r])), shape=(len(rows), self.size)).tocsr()
        lb, ub = np.zeros(self.size), np.ones(self.size)
        lb[: n0 - 3] = -1
        lb[-1] = 1e-3
        integ, cost = np.zeros(self.size), np.zeros(self.size)
        integ[n0:n1] = integ[n2:n3] = 1
        cost[n1:n2] = -1
        cost[n2:n3] = -0.02 * self.rng.random(n3 - n2)
        z = milp(cost, integrality=integ, constraints=LinearConstraint(a, [x for _, x, _ in rows], [x for *_, x in rows]), bounds=Bounds(lb, ub), options={"time_limit": float(seconds), "mip_rel_gap": 1e-3})
        return None if z.x is None else [f for i, f in enumerate(self.on) if z.x[n2 + i] > 0.5]


def whole(c, fs):
    return int(np.linalg.matrix_rank(c.x[fs][:, :-3], tol=1e-7)) == c.full


def run(c, start, seconds, seed=0, even=None, drop=()):
    at = {n: i for i, n in enumerate(c.name)}
    h, hd = at[start["H_u"]], at[start["H_d"]]
    m, t0 = Local(c, h, hd, even, drop, False, seed), time.time()
    inc = [at[x] for x in start["names"]]
    want = sum(m.want.values())
    best = m.count(inc)
    print("start", len(inc), sum(best.values()), "of", want, best, flush=True)
    k, n, visited = 6, 0, {frozenset(inc)}
    top = inc, best
    while time.time() - t0 < seconds and sum(top[1].values()) < want:
        n += 1
        fs = m.step(set(inc), k, 45)
        if fs is None or frozenset(fs) in visited:
            k = k + 2 if k < 16 else 6
            if fs is None:
                continue
        if not whole(c, fs):
            m.look([m.on.index(f) for f in fs], set())
            continue
        visited.add(frozenset(fs))
        g = m.count(fs)
        a, b = sum(g.values()), sum(best.values())
        if a >= b or m.rng.random() < np.exp((a - b) / 0.7):
            inc, best = fs, g
            k = 6
        if a > sum(top[1].values()):
            top = fs, g
        print("  step", n, "K", k, "on", len(fs), "matched", a, "best", sum(top[1].values()), "of", want, {t: m.want[t] - x for t, x in g.items() if x < m.want[t]}, "cuts", len(m.cuts), round(time.time() - t0), "s", flush=True)
    fs, g = top
    s = zs.score(c.matrices(h, hd), zs.ranks(c, h, hd, fs))
    return {"key": c.key, "drop": list(drop), "H_u": c.name[h], "H_d": c.name[hd], "M": s[0], "P": s[1], "F": s[2], "massless": s[3], "ranks": s[4], "vevs": len(fs), "seconds": round(time.time() - t0), "names": [c.name[f] for f in fs]}


def main(cache, out, key, seconds, start, seed="0", even="-", drop=""):
    c = next(zs.cache(cache, {key}))
    rows = [x if "names" in x else x for x in map(json.loads, open(start, encoding="utf8")) if x["key"] == key and "names" in x]
    rows.sort(key=lambda x: x["M"] if "M" in x else x["score"][0])
    r = run(c, rows[int(seed) % len(rows)] if int(seed) >= 100 else rows[0], float(seconds), int(seed), None if even == "-" else set(json.load(open(even, encoding="utf8"))), split(drop))
    with open(out, "a", encoding="utf8") as f:
        f.write(json.dumps(r, default=lambda z: z.item()) + "\n")
    print({k: v for k, v in r.items() if k != "names"}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
