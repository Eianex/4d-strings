# ruff: noqa: E501
"""The only exact way to keep the Higgs light, a holomorphic zero, against everything else (parity-ceiling, second part).

One covector y (charges, and H-momenta with n >= 0) is >= 0 on every vev that is on and > 0 on H_u + L for every L that parity allows: then no term of any order gives that H_u a mass.
Each y switches on its largest set of even fields. Walk over such sets (linear programmes): the score is what the REAL terms with at most K vevs leave missing on the set: pairs and
ranks (matchings, parity_ceiling_sets.Matrix; the same rank deficit for any smaller set or more). Cartan part of D = 0 and every U(1) broken are asked of each set.
A bounded walk: `best` is an example, not a proof of what is missing.
Run: python FILE DEFS.json CLASSES.json OUT.jsonl K STEPS SEED CLASS H_u
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import lean_m11_parity as lp
import numpy as np
import parity_ceiling_joint as pj
import parity_ceiling_sets as pc
from scipy.optimize import linprog


class Walk:
    def __init__(self, g, m, h, mats):
        self.g, self.m, self.mats, self.n = g, m, mats, len(m.vev)
        self.v = np.c_[m.qf[m.vev], m.rf[m.vev]]
        ls = [b for b in co.sets(m, ps.L) if m.ok(h, b)]
        self.mu = np.array([np.r_[m.qf[h] + m.qf[b], m.rf[h] + m.rf[b] + 1] for b in ls])
        self.pos = [g.s.index(i) for i in m.vev]
        self.memo = {}

    def set(self, cost):
        """The covector with the least weighted violation (y on the Fayet-Iliopoulos vector has the sign that D = 0 needs), and the fields with y.q >= 0."""
        d, n = self.v.shape[1], self.n
        z = linprog(np.r_[np.zeros(d), cost], A_ub=np.block([[-self.v, -np.eye(n)], [-self.mu, np.zeros((len(self.mu), n))], [np.r_[self.m.tf, 0, 0, 0], np.zeros(n)]]), b_ub=np.r_[np.zeros(n), -np.full(len(self.mu), 0.002), 0],
                    bounds=[(-1, 1)] * (d - 3) + [(0, 1)] * 3 + [(0, None)] * n, method="highs")
        return None if z.x is None else (z.x[:d], frozenset(np.flatnonzero(self.v @ z.x[:d] > -1e-8).tolist()))

    def cut(self, s):
        """Fields of which one must be on for the Cartan part of D = 0 (Farkas), or for the last U(1) to break."""
        q, b = self.g.A[:, self.pos], self.g.b / np.abs(self.g.b).max()
        z = linprog(b, A_ub=-q[:, sorted(s)].T, b_ub=np.zeros(len(s)), bounds=(-1, 1), method="highs")
        y = z.x if z.fun < -1e-7 else np.linalg.svd(q[:, sorted(s)].T)[2][-1]
        w = q.T @ y
        return [i for i in range(self.n) if i not in s and (w[i] < -1e-7 if z.fun < -1e-7 else abs(w[i]) > 1e-7)]

    def score(self, s):
        if s not in self.memo:
            if self.g.flat([self.pos[k] for k in sorted(s)]) is None:
                self.memo[s] = None
            else:
                mask = sum(1 << k for k in s)
                self.memo[s] = {x.name: x.want - x.rank(mask) for x in self.mats if x.rank(mask) < x.want}
        return self.memo[s]


def main(defs, classes, out, kmax, steps, seed, which, hu):
    t0 = time.time()
    key, g, m = lp.start(defs)
    c = next(c for c in json.load(open(classes, encoding="utf8"))["classes"] if str(c["class"]) == which)
    m.symmetry([(np.array(c["chi"], dtype=object), 2)])
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    h = next(i for i in range(len(g.comp)) if m.name(i) == hu)
    ent = pc.Entries(m, int(kmax))
    mats = [pc.Matrix(m, k, d, ent) for k, d in pj.wanted(m, h).items()]
    print(key, which, {x.name: (x.want, x.rank((1 << len(m.vev)) - 1)) for x in mats}, f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    w, rng, best, seen = Walk(g, m, h, mats), np.random.default_rng(int(seed)), None, {}
    value = lambda d: 99 if d is None else sum(d.values())  # noqa: E731
    now = None
    for k in range(int(steps)):
        if now is None or k % 60 == 0:
            cost = rng.exponential(size=w.n)
        else:  # ask for one more field of a deficient matrix, keep the rest
            cost = np.where([i in now[1] for i in range(w.n)], 1.0, 0.03 * rng.random(w.n))
            off = w.cut(now[1]) if w.score(now[1]) is None else [i for i in range(w.n) if i not in now[1]]
            cost[rng.choice(off or [0], size=1)] = rng.choice([2, 5, 20])
        z = w.set(cost)
        if z is None:
            print("no covector at all", flush=True)
            break
        d = w.score(z[1])
        if d is not None:
            seen[json.dumps(d, sort_keys=True)] = seen.get(json.dumps(d, sort_keys=True), 0) + 1
        if now is None or k % 60 == 0 or value(d) <= value(w.score(now[1])) + (rng.random() < 0.1):
            now = z
        if d is not None and (best is None or (value(d), -len(z[1])) < (value(best[1]), -len(best[0]))):
            best = z[1], d, z[0]
            print(k, len(z[1]), "fields on, missing", d, f"{time.time() - t0:.0f} s", flush=True)
            if not d:
                break
    r = {"key": key, "class": which, "H_u": hu, "K": int(kmax), "steps": int(steps), "seed": int(seed), "sets": len(w.memo), "sets with the Cartan part of D = 0": sum(v is not None for v in w.memo.values())}
    if best:
        mask = sum(1 << k for k in best[0])
        r |= {"missing": best[1], "set": [m.name(m.vev[k]) for k in sorted(best[0])], "covector on the vevs": np.round(w.v @ best[2], 6)[sorted(best[0])].tolist(), "orders": {x.name: x.orders(mask) for x in mats},
              "least total missing: sets": {str(t): sum(value(v) == t for v in w.memo.values() if v is not None) for t in sorted({value(v) for v in w.memo.values() if v is not None})}}
    with open(out, "a", encoding="utf8") as fo:
        fo.write(json.dumps(r, default=float) + "\n")
    print({k: v for k, v in r.items() if k not in ("set", "covector on the vevs")}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
