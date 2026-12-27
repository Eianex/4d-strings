# ruff: noqa: E501
r"""Sets of vevs on which F = 0 and D = 0 can close, inside the class-0 fields of a character kept by relations3_hidden.py (task relations-3).

Mixed-integer programme, no coefficients drawn.  x_i field on, p_i = |vev|^2:
F       W has class t, the vevs class 0, so only fields X of class t give equations.  In each of them, no product stands alone: if one of degree k is on, so is another one of degree <= k + GAP (products to TOP vevs;
        those of up to 11 vevs are added when a solution switches them on, by an integer programme; later ones are ignored);
count   equations with a term <= fields on - broken charges;
D       charges with the anomalous term; every hidden generator is tested afterwards by least squares (relations3_hidden.dterms);
masses  every pair that must weigh has an entry fed by a product of at most KM vevs of the set (matching), tested afterwards; a failure becomes a cut on the largest set that fails.
Objective: as many vevs on as possible.
Run: python FILE DEFS.json CACHE.jsonl HIDDEN.jsonl OUT.jsonl SCRATCH KEY 'PATTERN' FIRST NUMBER KM TOP GAP SECONDS [FREE] [few] [OFF,OFF]      FREE: least number of free directions left over (default 0); few: as few vevs as possible; OFF: fields kept off, or NAME<0.02 for a vev kept below a size
"""

import itertools
import json
import sys
import time

import generic_count_rank as gr
import numpy as np
import scipy.sparse as sp
from relations3_follow import kind, lowest, pairs
from relations3_hidden import dterms, load
from relations3_order9 import FAM, HU, ONE, D, E, L, Q, U, bar
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

LATE = 11                                                                  # F to degree 12
FI = 1 / (48 * np.pi**2)


class Sets:
    def __init__(self, ct, lab, r, x, km, top, gap):
        self.ct, self.r, self.x, self.km, self.gap = ct, r, x, km, gap
        self.on0, self.X, self.co = x["zero"], x["class t"], np.array(r["co"])
        self.n, neu = len(self.on0), [int(j) for j in ct.neu]
        self.pos = [neu.index(j) for j in self.on0]
        t = gr.Terms(lab, 0, [ct.m.c.name[j] for j in self.on0])
        assert t.on == self.on0
        self.mon = {j: {} for j in self.X}                                   # X -> {support: least degree}
        for j in self.X:
            for k in range(1, top + 1):
                for w in t.rows([j], k):
                    self.mon[j].setdefault(tuple(sorted({int(i) for i in w})), k)
            self.mon[j] = self.least(self.mon[j])
        self.cuts, self.good, self.bad, self.solved = [], {}, {}, 0
        ty = [tuple(z) for z in r["type"]]
        need, self.kinds = pairs(r), []
        for k in dict.fromkeys(z if z in (*FAM, (1, 1, 0, 0)) or z == bar(z) else max(z, bar(z)) if bar(z) not in FAM else bar(z) for z in ty if z != ONE):
            w = need.get(k, need.get(bar(k), 0)) + (k == L) * (not x["mu from K"]) - next((v for a, v in x["from K"].items() if kind(a) in (k, bar(k))), 0)
            self.kinds.append((k, [i for i, z in enumerate(ty) if z == k], [i for i, z in enumerate(ty) if z == bar(k)], w))
        self.yuk = {"up": (Q, U, HU), "down": (Q, D, L), "lepton": (L, E, L)}
        self.ty = ty

    @staticmethod
    def least(ms):
        """A product stays alone or not by its support: of nested supports of the same degree both are kept; equal supports once."""
        return dict(sorted(ms.items(), key=lambda z: (z[1], z[0])))

    def solve(self, seconds, free=0, few=False):
        n, rows, var = self.n, [], 2 * self.n
        y, z = {}, {}
        for j, ms in self.mon.items():
            z[j] = var
            var += 1
            for s in ms:
                y[j, s] = var
                var += 1
        for (j, s), v in y.items():
            rows += [([(v, 1), (i, -1)], -np.inf, 0) for i in s]
            rows.append(([(i, 1) for i in s] + [(v, -1)], -np.inf, len(s) - 1))
            k = self.mon[j][s]
            rows.append(([(v, 1), *((y[j, o], -1) for o, q in self.mon[j].items() if o != s and q <= k + self.gap)], -np.inf, 0))
            rows.append(([(v, 1), (z[j], -1)], -np.inf, 0))
        q, d0 = self.ct.dq[self.pos].T, self.ct.dt * FI
        for a, b in zip(q, d0, strict=True):
            if np.abs(a).max() > 1e-12:
                rows.append(([(n + i, a[i]) for i in np.flatnonzero(np.abs(a) > 1e-12)], b, b))
        for i in range(n):
            rows += [([(n + i, 1), (i, -1)], -np.inf, 0), ([(i, 1e-4), (n + i, -1)], -np.inf, 0)]
        rank = int(np.linalg.matrix_rank(self.ct.dq, 1e-8))
        rows.append(([(v, 1) for v in z.values()] + [(i, -1) for i in range(n)], -np.inf, -rank - free))
        rows += [([(i, 1) for i in c], 1, np.inf) for c in self.cuts]
        R, C, V = zip(*((k, v, a) for k, (it, _, _) in enumerate(rows) for v, a in it), strict=True)
        A = sp.csr_matrix((V, (R, C)), shape=(len(rows), var))
        integ = np.ones(var)
        integ[n : 2 * n] = 0
        c = np.zeros(var)
        c[:n] = 1 if few else -1
        hi = np.ones(var)
        hi[getattr(self, "cuts0", [])] = 0
        for i, v in getattr(self, "small", {}).items():
            hi[n + i] = v
        s = milp(c, constraints=LinearConstraint(A, [a for _, a, _ in rows], [b for *_, b in rows]), integrality=integ, bounds=Bounds(0, hi), options={"time_limit": seconds, "mip_rel_gap": 0.01})
        self.status = s.status
        return None if s.x is None else [i for i in range(n) if s.x[i] > 0.5]

    def fed(self, labels, on):
        k, fs = tuple(int(v) for v in sum(labels)), frozenset(on)
        if any(g <= fs for g in self.good.setdefault(k, [])):
            return True
        if any(fs <= g for g in self.bad.setdefault(k, [])):
            return False
        v = lowest(self.r, [self.on0[i] for i in on], labels, self.km)
        self.solved += 1
        if v is None:
            self.bad[k].append(fs)
            return False
        self.good[k].append(frozenset(self.on0.index(j) for j in v[1]))
        return True

    def rank(self, a, b, on, extra=None):
        m = np.array([[self.fed([self.co[i], self.co[j]] + ([extra] if extra is not None else []), on) for j in b] for i in a], int).reshape(len(a), len(b))
        return int((maximum_bipartite_matching(csr_matrix(m)) >= 0).sum()) if m.size else 0

    def fail(self, on):
        """First kind of pair without enough masses."""
        for k, a, b, w in self.kinds:
            if w > 0 and self.rank(a, b, on) < w:
                return k
        return None

    def yukawas(self, on):
        """Largest generic rank of each Yukawa matrix over the choices of the Higgs field."""
        i = lambda t: [j for j, z in enumerate(self.ty) if z == t]  # noqa: E731
        return {n: max((self.rank(i(a), [j for j in i(b)], on, self.co[h]) for h in i(c)), default=0) for n, (a, b, c) in self.yuk.items()}

    def cut(self, on, bad):
        """Cut on a largest set that contains ON and still fails."""
        m = list(on)
        for i in np.random.default_rng(len(self.cuts)).permutation(self.n):
            if i not in m and bad(sorted([*m, int(i)])):
                m = sorted([*m, int(i)])
        self.cuts.append([i for i in range(self.n) if i not in m])

    def search(self, seconds, free=0, few=False):
        t0, tally = time.time(), {"mass": 0, "D": 0, "term": 0}
        while time.time() - t0 < seconds:
            on = self.solve(max(5, seconds - time.time() + t0), free, few)
            if on is None:
                return ("none" if self.status == 2 else "time"), tally, None
            new = 0
            for j in self.X:                                                 # products beyond TOP
                if not any(set(s) <= set(on) for s in self.mon[j]):
                    v = lowest(self.r, [self.on0[i] for i in on], [self.co[j]], LATE)
                    if v:
                        self.mon[j][tuple(sorted(self.on0.index(i) for i in v[1]))] = v[0]
                        new += 1
            tally["term"] += new
            if new:
                continue
            f = self.fail(on)
            if f:
                tally["mass"] += 1
                self.cut(on, lambda s, f=f: self.fail(s) is not None)
                continue
            b = dterms(self.ct, [self.pos[i] for i in on], 3)
            if b[0] > 1e-18:
                tally["D"] += 1
                self.cut(on, lambda s: dterms(self.ct, [self.pos[i] for i in s], 3)[0] > 1e-18)
                continue
            return "found", tally, on
        return "time", tally, None


def main(defs, cache, hidden, out, tmp, key, pattern, first, number, km, top, gap, seconds, free=0, few="", off=""):
    r = next(x for x in map(json.loads, open(cache)) if x["key"] == key)
    h = next(x for x in map(json.loads, open(hidden)) if x["key"] == key)
    ct = load(defs, key, tmp)
    xs, seen = sorted((x for x in h["kept"] if x["from K"] == json.loads(pattern) and x["D"] == "every charge broken"), key=lambda x: len(x["class t"]) - x["free"]), []
    for x in xs:
        if x["zero"] not in [z["zero"] for z in seen]:
            seen.append(x)
    for i, x in itertools.islice(enumerate(seen), int(first), int(first) + int(number)):
        t0 = time.time()
        s = Sets(ct, f"{tmp}/L_{key}.pkl", r, x, int(km), int(top), int(gap))
        s.cuts0 = [x["zero"].index(ct.m.c.name.index(z)) for z in off.split(",") if z and "<" not in z]
        s.small = {x["zero"].index(ct.m.c.name.index(z.split("<")[0])): float(z.split("<")[1]) ** 2 for z in off.split(",") if "<" in z}
        res, tally, on = s.search(float(seconds), int(free), bool(few))
        rec = {"key": key, "from K": x["from K"], "mu from K": x["mu from K"], "classes": x["classes"], "x": x["x"], "set": i, "of": len(seen), "class 0": len(x["zero"]), "class t": len(x["class t"]), "KM": int(km), "TOP": int(top), "GAP": int(gap), "result": res, "cuts": tally, "programmes": s.solved}
        if on:
            act = {j: min(k for q, k in m.items() if set(q) <= set(on)) for j, m in s.mon.items() if any(set(q) <= set(on) for q in m)}
            rec |= {"on": [ct.m.c.name[x["zero"][i]] for i in on], "vevs": len(on), "active F, first vevs": sorted(act.values()), "excess of directions": len(on) - 14 - len(act), "yukawas": s.yukawas(on)}
        print({k: v for k, v in rec.items() if k != "x"}, f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "a") as f:
            f.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
