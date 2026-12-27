# ruff: noqa: E501
"""The count of F inside an integer programme, around a known complete set (protected-f).

Binaries: on_i.  Everything else follows from the products of vevs already known (the store of protected_f.py evolve), kept from step to step:
    an entry of a matrix counts if one known product of it lies in S;          eq_i >= 1 as soon as one known product of the field i lies in S;
    one covector y >= 0 on S forbids H_u L for every L;                        D = 0 (Cartan) with positive |v|^2 exactly on S.
Objective: most |S| - (conditions) - 1.5 (conditions with a single known product).  At most K vevs change at each step.  Every answer is recounted with whole-number products (Walk); the new
products are cuts for the next step, so a wrong answer is never given twice.
Run: python FILE CACHE.jsonl RESULTS.jsonl STORE KEY SECONDS [SEED] [MARGIN WANTED] [H_d,..]     reads and writes the format of protected_f.py evolve
"""

import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import protected_f as pf
import zero_scan as zs
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


class Master:
    def __init__(self, w, near=12, eps=0.02):
        self.w, self.c, self.near, self.eps = w, w.c, near, eps
        c = self.c
        s = np.abs(c.x[c.vev]).max(0)
        s[s == 0] = 1
        self.s, self.x = s, c.x[c.vev] / s
        self.at = {i: a for a, i in enumerate(c.vev)}

    def solve(self, inc, k, seconds, rng, single=1.5, seen=(), least=None):
        w, c, s, x = self.w, self.c, self.s, self.x
        n, d = len(c.vev), x.shape[1]
        rows, lo, hi = [], [], []

        def add(r, a, b):
            rows.append(r)
            lo.append(a)
            hi.append(b)

        size = d + 3 * n + n                                 # y | on | eq | a | lone
        V, Q, A, U = d, d + n, d + 2 * n, d + 3 * n
        cost = {}
        vec = lambda v: {j: float(z) for j, z in enumerate(v) if abs(z) > 1e-12}  # noqa: E731
        for v in c.slack / s:
            add(vec(v), 0, np.inf)
        for j in c.st(zs.L):
            add(vec(w.target(tuple(sorted((w.h, j)))) / s), -np.inf, -self.eps)
        for i in range(n):
            m = np.abs(x[i]).sum()
            add(vec(x[i]) | {V + i: -m}, -m, np.inf)
            add({A + i: 1, V + i: -60}, -np.inf, 0)
            add({A + i: 1, V + i: -0.002}, 0, np.inf)
        for q in range(d - 3):
            add({A + i: float(x[i, q]) for i in range(n) if abs(x[i, q]) > 1e-12}, -float(c.t[q] / s[q]), -float(c.t[q] / s[q]))
        here = np.array([inc >> i & 1 for i in c.vev])
        add({V + i: (-1.0 if here[i] else 1.0) for i in range(n)}, -np.inf, k - int(here.sum()))
        for t in {inc, *seen}:                               # sets already counted
            if (t ^ inc).bit_count() <= k + 1:
                v = [t >> i & 1 for i in c.vev]
                add({V + i: (-1.0 if v[i] else 1.0) for i in range(n)}, 1 - sum(v), np.inf)
        far = lambda p: (p & ~inc).bit_count()  # noqa: E731
        # conditions
        for a, i in enumerate(c.vev):
            ps = sorted({p for p in w.sup.get((i,), ())}, key=far)
            ps = [p for p in ps if far(p) <= k][:80]
            for p in ps:
                b = pf.ones(p)
                add({Q + a: 1} | {V + self.at[j]: -1 for j in b}, 1 - len(b), np.inf)
            some = {}
            for p in ps[: 2 * self.near]:                    # two different products, or the price of a single one
                z = size
                size += 1
                for j in pf.ones(p):
                    add({z: 1, V + self.at[j]: -1}, -np.inf, 0)
                some[z] = 1
            add(some | {U + a: 1, Q + a: -2}, 0, np.inf)
            cost[Q + a], cost[U + a] = 1.0, single
        # entries
        keyvar = {}
        for key, want, may in w.cells.values():
            cells = {}
            for a, r in enumerate(key):
                for b, t in enumerate(r):
                    if not may[a][b]:
                        continue
                    if t not in keyvar:
                        ps = [p for p in sorted(set(w.sup.get(t, ())), key=far) if far(p) <= k][: self.near]
                        if not ps:
                            keyvar[t] = None
                        elif not ps[0]:
                            keyvar[t] = 1
                        else:
                            keyvar[t] = size
                            size += 1
                            zz = {}
                            for p in ps:
                                for j in pf.ones(p):
                                    add({size: 1, V + self.at[j]: -1}, -np.inf, 0)
                                zz[size] = -1
                                size += 1
                            add({keyvar[t]: 1} | zz, -np.inf, 0)
                    if keyvar[t] is None:
                        continue
                    if keyvar[t] != 1:
                        add({size: 1, keyvar[t]: -1}, -np.inf, 0)
                    cells[a, b] = size
                    size += 1
            for side in (0, 1):
                line = {}
                for ab, z in cells.items():
                    line.setdefault(ab[side], {})[z] = 1
                for r in line.values():
                    add(r, -np.inf, 1)
            add(dict.fromkeys(cells.values(), 1), want, np.inf)
        if least is not None:                                # any set with at least this value, instead of the best one
            add({V + i: 1 for i in range(n)} | {j: -z for j, z in cost.items()}, least, np.inf)
        r = [(i, j, z) for i, q in enumerate(rows) for j, z in q.items()]
        a = coo_matrix(([z for *_, z in r], ([i for i, *_ in r], [j for _, j, _ in r])), shape=(len(rows), size)).tocsr()
        lb, ub, cc = np.zeros(size), np.ones(size), np.zeros(size)
        lb[:d], ub[A : A + n], ub[U : U + n] = -1, 60, 2
        for j, z in cost.items():
            cc[j] = z
        cc[V : V + n] = -1 + 0.02 * rng.normal(size=n)
        if least is not None:
            cc[:] = 0
            cc[V : V + n] = 0.001 * rng.normal(size=n)
        integ = np.zeros(size)
        integ[V : V + n] = 1
        z = milp(cc, integrality=integ, constraints=LinearConstraint(a, lo, hi), bounds=Bounds(lb, ub), options={"time_limit": float(seconds), "mip_rel_gap": 0.01})
        if z.x is None:
            return None, z.status
        return pf.bits(c.vev[i] for i in range(n) if z.x[V + i] > 0.5), round(-z.fun, 2)


def prize(v):
    return v[2]["margin"] - 1.5 * v[2]["single"] if v is not None and not v[0] else -99.0


def enrich(w, s, rng, seconds):
    """More products for the entries: near S, but with fields that are off allowed at a price."""
    t0, keys = time.time(), sorted({t for key, _, may in w.cells.values() for a, r in enumerate(key) for b, t in enumerate(r) if may[a][b]})
    ok = [i for i in w.vev if s >> i & 1 or w.protected(s | 1 << i)]
    n = 0
    while time.time() - t0 < seconds:
        t = keys[int(rng.integers(len(keys)))]
        some = [i for i in ok if s >> i & 1 or rng.random() < 0.6]
        cost = np.array([0.1 if s >> i & 1 else 2.0 for i in some]) * np.exp(rng.normal(size=len(some)))
        if any(not p & ~s for p in w.sup.get(t, ())) and rng.random() < 0.5:      # an entry that is there: another way to have it
            p = w.sup[t][int(rng.integers(len(w.sup[t])))]
            cost[[a for a, i in enumerate(some) if p >> i & 1]] += 5
        if w.c.cone(w.target(t), some)[1] is not None:
            continue
        z = w.product(t, some, cost)
        if z and pf.bits(z) not in w.sup.setdefault(t, []):
            w.sup[t].append(pf.bits(z))
            n += 1
    return n


def run(w, inc, seconds, seed=0, stop=1, log=True):
    rng, t0 = np.random.default_rng(seed), time.time()
    m = Master(w)
    best = cur = inc, pf.value(w, inc)
    goal = lambda v: v[2]["vevs"] - v[2]["F"] - 1.5 * v[2]["single"] + 0.4 if v is not None and not v[0] else None  # noqa: E731
    k, n, seen = 8, 0, {inc}
    while time.time() - t0 < seconds and prize(best[1]) < stop:
        if n % 6 == 0:
            print("   new products", enrich(w, cur[0], rng, 25 if n else 60), flush=True)
        n += 1
        t1 = time.time()
        s, obj = m.solve(cur[0], k, 100, rng, seen=seen, least=goal(cur[1]))
        t2 = time.time()
        if s is None or s in seen:
            k = k + 2 if k < 20 else 8
            if log:
                print("   step", n, "K", k, "nothing new", obj, f"{t2 - t1:.0f} s", flush=True)
            continue
        seen.add(s)
        for j in w.c.st(zs.L):
            w.has(tuple(sorted((w.h, j))), s)
        v = pf.value(w, s)
        if log:
            print("   step", n, "K", k, "programme", obj, "| recount", v and (v[0], v[2]["margin"], v[2]["single"], v[2]["vevs"], v[2]["F"]), f"{t2 - t1:.0f} + {time.time() - t2:.0f} s", flush=True)
        if prize(v) >= prize(cur[1]) - (rng.random() < 0.1):
            cur = s, v
            k = max(5, k - 1)
        if prize(v) > prize(best[1]):
            best = s, v
    return best, n


def main(cache, results, store, key, seconds, seed="0", stop="1", hds=""):
    c = next(zs.cache(cache, {key}))
    at = {n: i for i, n in enumerate(c.name)}
    pool = [r for r in map(json.loads, open(results, encoding="utf8")) if r["key"] == key and r.get("full")]
    pool.sort(key=lambda r: -(r["full"]["margin"] - 1.5 * r["full"].get("single", 0)))
    r = pool[int(seed) % min(len(pool), 3)]
    for hd in hds.split(",") if hds else [r["full"]["H_d"]]:
        w = pf.Walk(c, at[r["H_u"]], at[hd], int(seed))
        box = Path(store) / f"sup_{key}.pkl"
        if box.exists():
            w.sup = pickle.loads(box.read_bytes())
        s = pf.bits(at[n] for n in r["full"]["names"])
        print(key, hd, "start", pf.value(w, s), "known products", sum(map(len, w.sup.values())), flush=True)
        (s, v), n = run(w, s, float(seconds), int(seed), int(stop))
        o = {"key": key, "H_u": r["H_u"], "programme steps": n}
        if v is not None:
            tag = "full" if not v[0] else "best"
            o[tag] = {"H_d": hd, "missing": v[1], **v[2], "names": [c.name[i] for i in pf.ones(s)]}
            with open(results, "a", encoding="utf8") as f:
                f.write(json.dumps(o) + "\n")
            print(key, "steps", n, {k: q for k, q in o[tag].items() if k != "names"}, flush=True)
        box.write_bytes(pickle.dumps({k: list(set(q))[:600] for k, q in w.sup.items()}))


if __name__ == "__main__":
    main(*sys.argv[1:])
