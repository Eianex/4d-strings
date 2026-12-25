# ruff: noqa: E501
"""Orders beyond the term lists for one set of vevs (task e62f-set): the least number of vevs of the set that completes given fields to an allowed term, any order.

Integer programme (HiGHS) with rules G, S, R, P; the answer is checked again with whole numbers, rule N and the hidden tensors (refused answers are cut and the search goes on).
`cone`: whole-number covector y with y.(label of every vev) >= 0 and < for the wanted term proves that no product exists at any order; else an exact product is the proof that one does.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SETS.jsonl OUT.jsonl
"""

import json
import sys

import numpy as np
from e62f_set_rules import guard, memory
from e62f_set_search import ONE, Problem
from scipy.optimize import Bounds, LinearConstraint, milp


class Deep:
    def __init__(self, c, on):
        """on: positions of the fields that are on."""
        self.c, self.on = c, list(on)
        p = c.p[self.on]
        q, s, vt = np.linalg.svd(c.p[c.v].astype(float), full_matrices=False)
        k = int((s > 1e-8 * s[0]).sum())
        piv, base = [], np.zeros((0, len(c.p)))
        for j in range(22):  # independent charge columns, whole numbers kept
            b = np.vstack([base, c.p[:, j].astype(float)])
            if np.linalg.matrix_rank(b, tol=1e-6) > len(base):
                base, piv = b, [*piv, j]
        self.piv = piv
        n = len(self.on)
        self.n, ur = n, c.d["UR"]
        # unknowns: n vevs; k6, k3 for S; m1..m3; n1, n2, n3 of plane 3; n3 of planes 1 and 2
        self.extra = 2 + 3 + 3 + 2
        rows = []
        for j in piv:
            rows.append(([*p[:, j]], [0] * 10, lambda f, j=j: -c.p[f, j].sum()))
        rows.append(([*c.g[self.on, 0]], [-6, 0, *[0] * 8], lambda f: -c.g[f, 0].sum()))
        rows.append(([*c.g[self.on, 1]], [0, -3, *[0] * 8], lambda f: -c.g[f, 1].sum()))
        for i in range(3):
            e = [0] * 10
            e[2 + i] = 6
            rows.append(([*c.r[self.on, i]], e, lambda f, i=i: -6 - c.r[f, i].sum()))
        rows.append(([0] * n, [0, 0, 0, 0, -1, 1, 1, 1, 0, 0], lambda f: 0))
        rows.append(([*c.pr[self.on, 4]], [0, 0, 0, 0, 0, ur, 0, -ur, 0, 0], lambda f: -c.pr[f, 4].sum()))
        rows.append(([*c.pr[self.on, 5]], [0, 0, 0, 0, 0, 0, ur, -ur, 0, 0], lambda f: -c.pr[f, 5].sum()))
        for i in (0, 1):  # x1 + x2 = ur (m - 3 n3)
            e = [0] * 10
            e[2 + i], e[8 + i] = -ur, 3 * ur
            rows.append(([*(c.pr[self.on, 2 * i] + c.pr[self.on, 2 * i + 1])], e, lambda f, i=i: -(c.pr[f, 2 * i] + c.pr[f, 2 * i + 1]).sum()))
        self.a = np.array([[*a, *e] for a, e, _ in rows], float)
        self.goal = [g for *_, g in rows]
        cut = np.zeros((2, n + 10))
        cut[0, n + 2], cut[0, n + 8], cut[1, n + 3], cut[1, n + 9] = 1, -1, 1, -1
        self.cut = LinearConstraint(cut, 0, np.inf)

    def least(self, f, floor=0, seconds=20, tries=12):
        """(number of vevs, {field: power}) or None (no product at any order) or "time" / "refused"."""
        f = list(f)
        b = np.array([g(f) for g in self.goal], float)
        w = np.r_[np.ones(self.n), np.zeros(10)]
        cons = [LinearConstraint(self.a, b - 1e-6, b + 1e-6), self.cut]
        lo, hi = np.r_[np.zeros(self.n), -200, -200, np.zeros(8)], np.r_[np.full(self.n, 40), np.full(10, 200)]
        rng = np.random.default_rng(0)
        for k in range(tries):
            z = milp(w + (np.r_[rng.uniform(0, 0.02, self.n), np.zeros(10)] if k else 0), integrality=np.ones(self.n + 10), bounds=Bounds(lo, hi), constraints=[*cons, LinearConstraint(np.r_[np.ones(self.n), np.zeros(10)], floor, 60)], options={"time_limit": seconds})
            if z.x is None:
                return None if z.status == 2 else "time"
            x = np.rint(z.x[: self.n]).astype(int)
            t = [self.on[i] for i in np.repeat(np.arange(self.n), x)]
            assert z.status == 0, z.message
            if self.fine([*f, *t]):
                return int(x.sum()), {self.c.name[self.on[i]]: int(x[i]) for i in np.flatnonzero(x)}
        return "refused"

    def fine(self, t):
        c = self.c
        if len(t) > 14:  # rule N has too many signs: rules without it
            sign, c.sign = c.sign, lambda *_: True
            try:
                return c.allowed(t)
            finally:
                c.sign = sign
        return c.allowed(t) and c.exists(t)


def main(labels, terms, char, deg, sets, out):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    c = p.c
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["char"] != int(char) or not (r.get("set") or r.get("names")) or r["deg"] != int(deg):
            continue
        names = r.get("set") or r["names"]
        on = [p.pos(x) for x in names]
        d = Deep(c, on)
        s = np.uint64(sum(1 << c.of[j] for j in on))
        z = {"char": int(char), "deg": int(deg), "set": names, "term of W with all fields on": d.least(())}
        print("W", z["term of W with all fields on"], flush=True)
        have = set(p.bz[((p.bm & ~s) == 0) & ~p.bits(s)[p.bz]].tolist())
        z["other F equations"] = {c.name[c.v[i]]: d.least((c.v[i],)) for i in range(p.n) if not (s >> np.uint64(i)) & ONE and i not in have}
        print("F", z["other F equations"], flush=True)
        z["H L"] = {f"{c.name[a]} {c.name[b]}": d.least((a, b)) for a in p.h1 for b in p.l2}
        print("HL", z["H L"], f"{memory():.0f} MB", flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(z) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
