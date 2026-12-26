# ruff: noqa: E501
"""The rank test of generic_count_rank.py with the exact zeros of the coefficients (coefficient_rule_pictures.symmetric) put in (task generic-count).

A monomial in components has coefficient a . v (a = free numbers of its hidden invariants).  Where the rule gives zero for the components (all fields of equal charges), a . v = 0 is imposed:
with one invariant the whole tensor is gone.  Monomials with four or more twist fields and those the rule does not see stay free.
Run: python FILE LABELS.pkl FIELDS.pkl POINTS.json KEY TOP CACHE.json      [8]: zeros used to this degree; FIELDS from real_w.py fields KEY
"""

import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter, defaultdict

import coefficient_rule_pictures as cp
import numpy as np
import real_w
from generic_count_rank import Terms, gauge, single, system, test


class Rule:
    def __init__(self, fields, cache):
        d = pickle.load(open(fields, "rb"))
        if "lev" in d:
            self.amp, _, new, _ = real_w.load(fields)
        else:  # the older files of 551D40AD725A
            import b565_descent_zeros as bz

            self.amp, at, osc = bz.amplitude(fields)
            new = {i: at[int(n)] for i, n in enumerate(d["number"]) if int(n) not in osc}
        self.at, self.osc = defaultdict(list), set()
        for i, f in enumerate(d["f"]):
            q = tuple(map(int, f[1]))
            if i in new:
                self.at[q].append(new[i])
            else:
                self.osc.add(q)
        self.old = cp.All(self.amp)
        self.path, self.cut = cache, 0
        self.memo = json.load(open(cache)) if os.path.exists(cache) else {}

    def save(self):
        json.dump(self.memo, open(self.path, "w"))

    def one(self, ids):
        k = " ".join(map(str, ids))
        if k not in self.memo:
            tw = sum(self.amp.al.tw[i] for i in ids)
            self.memo[k] = "many" if tw > 2 else "zero" if self.old.zero(ids) or self.symmetric(ids) else "free"
        return self.memo[k]

    def symmetric(self, ids, limit=5.0):
        """coefficient_rule_pictures.symmetric, stopped after LIMIT seconds (the zeros are then a lower bound)."""
        t0, every = time.time(), cp.assignments

        def some(amp, x):
            for o in every(amp, x):
                if time.time() - t0 > limit:
                    self.cut += 1
                    return
                yield o

        cp.assignments = some
        try:
            return cp.symmetric(self.amp, ids) is not None
        finally:
            cp.assignments = every

    def __call__(self, charges):
        """zero / free / many (four twist fields) / none (a state with an oscillator, not covered)"""
        if any(q in self.osc or q not in self.at for q in charges):
            return "none"
        # equal charges: every choice of copies must vanish
        got = {self.one(tuple(sorted(q))) for q in itertools.product(*[self.at[q] for q in charges])}
        return "zero" if got == {"zero"} else "free" if "free" in got else "many"


def restrict(t, mons, sizes, rule, most=8):
    """Monomials and free numbers left after a . v = 0 for the zero components, to degree MOST (the rule is slow beyond)."""
    st, bad = Counter(), defaultdict(list)
    for n, (k, f, e, ids, v) in enumerate(mons):
        fl = [*([f] if f is not None else []), *(t.on[i] for i in np.repeat(np.arange(t.n), e))]
        z = rule([tuple(t.c.q[j].tolist()) for j in fl]) if k <= most else "not tested"
        st[k, z] += 1
        if z == "zero":
            bad[ids].append(v)
        if n % 200 == 0:
            rule.save()
    rule.save()
    base = {}
    for ids, n in sizes.items():
        if ids in bad:
            _, s, vt = np.linalg.svd(np.array(bad[ids], complex), full_matrices=True)
            base[ids] = vt[int((s > 1e-9).sum()) :].conj().T
        else:
            base[ids] = np.eye(n)
    out = [(k, f, e, ids, v @ base[ids]) for k, f, e, ids, v in mons if base[ids].shape[1]]
    out = [m for m in out if np.abs(m[4]).max() > 1e-9]
    return out, {i: b.shape[1] for i, b in base.items() if b.shape[1]}, st, sum(1 for b in base.values() if not b.shape[1]), len(base)


def main(labels, fields, points, key, top, cache, most=8):
    t0, top = time.time(), int(top)
    pt = json.load(open(points))[key]
    y = None
    if isinstance(pt, dict):
        y = np.array([complex(float(a), float(b)) for a, b in pt.values()])
        pt = list(pt)
    t = Terms(labels, 0, pt)
    mons, sizes = system(t, top)
    rule = Rule(fields, cache)
    m2, s2, st, gone, al = restrict(t, mons, sizes, rule, int(most))
    ins = gauge(t, np.random.default_rng(5), y)[1]
    print(key, "vevs", t.n, "| components by degree and rule", {f"{k}{z}": n for (k, z), n in sorted(st.items())}, "| tensors that vanish", gone, "of", al, "| stopped by the clock", rule.cut, f"{time.time() - t0:.0f} s", flush=True)
    for k in range(3, top + 1):
        for tag, m, s in (("all free ", mons, sizes), ("with zeros", m2, s2)):
            need, have, both, eq, eon = test(t, m, s, k, np.random.default_rng(1), y)
            print(f"  degree {k} {tag}: equations {eq} ({eon} on the set) independent {need} |", "SOLVABLE" if both == have else f"{both - have} too many", "| flat", t.n - have - ins, "| single-term", single(t, m, k), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
