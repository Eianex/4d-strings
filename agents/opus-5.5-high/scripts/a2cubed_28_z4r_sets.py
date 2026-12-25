# ruff: noqa: E501
r"""Annealing over subsets of the Z4^R set of content 28 (task a2cubed-28-z4r).

Tables: for every F equation, pair mass and Yukawa entry the supports (sets of vevs) of its monomials with at most KF or KM vevs
(exact rules, quartic zeros removed), with their lowest order. A subset passes the gates if D = 0 holds with every vev on, the charge
rank is 11, no F equation has one term only, and every group of F equations has at least as many independent ratios (tested on
the whole and by removal), i.e. F = D = 0 is generically solvable with all vevs on, up to KF vevs.
Score: ranks missing of d (8), e (7), L (7), up, down, leptons (3), sextet, triplet; then the sum of the orders.
Run: python FILE table LAB.pkl TERMS.pkl HC KF KM OUT.pkl | exact F28.pkl SYM.json TERMS.pkl HC LAB.pkl K TABLE.pkl OUT.pkl
     python FILE anneal TABLE.pkl SECONDS SEED OUT.json [NEAR]   NEAR: terms with more than NEAR vevs above the lowest do not count
"""

import json
import pickle
import sys
import time

import a2cubed_28_challenge_rules as cr
import numpy as np
from scipy.optimize import linprog


def exact(f28, sym, terms, hc, lab, k, tab, out):
    """Table with the F equations rewritten from the coefficients: exact ones up to degree 5, random above (none removed)."""
    from a2cubed_28_z4r_vacuum import Model

    M = Model(f28, sym, terms, hc, int(k), lab)
    M.draw(np.random.default_rng(0))
    d = pickle.load(open(tab, "rb"))
    pos = {i: p for p, i in enumerate(d["on"])}
    pair = {i: M.img[i] for i in M.raw if M.img[i] != i}
    eq = {x: set() for x in d["eq"]}
    for x, c in zip(M.x, M.c, strict=True):
        if abs(c) < 1e-2:
            continue
        ids = [M.raw[i] for i in np.repeat(np.arange(len(M.raw)), x)]
        for q in range(len(ids)):
            i = ids[q]
            rest = ids[:q] + ids[q + 1:]
            xs = {i, pair.get(i, i)} & set(eq)
            r = [j if j in pos else pair.get(j) for j in rest]
            if xs and all(j in pos for j in r):
                eq[xs.pop()].add(tuple(sorted(pos[j] for j in r)))
    d["eq"] = {x: sorted(v) for x, v in eq.items()}
    print("F terms", {x: len(v) for x, v in d["eq"].items()})
    pickle.dump(d, open(out, "wb"))


def table(lab, terms, hc, kf, km, out):
    from a2cubed_28_z4r_masses import Set

    kf, km, t0 = int(kf), int(km), time.time()
    S = Set(lab, terms, hc, None, (max(kf, km) + 1) // 2)
    sp, z, E = S.sp, S.z, S.E
    pos = {i: k for k, i in enumerate(S.on)}
    eq = {}
    for x in S.d["n2"]:
        eq[x] = [tuple(pos[i] for i in m) for n in range(2, kf + 1) for m in S.F.terms((x,), n)]
    print("F terms", {x: len(v) for x, v in eq.items()}, round(time.time() - t0), "s", flush=True)

    def supports(ids, k):
        """Minimal supports with the lowest order of each."""
        best = {}
        for n in range(max(0, 3 - len(ids)), k + 1):
            for m in S.F.terms(ids, n):
                b = frozenset(pos[i] for i in m)
                if b not in best and not any(c <= b for c in best):
                    best[b] = n
        return [(sum(1 << p for p in b), n) for b, n in best.items()]

    pairs = {}
    for op in ("D d", "E e", "L H", "six", "W3"):
        a, b = ([i for _, i in r] for r in cr.rows(sp, op))
        pairs[op] = a, b, {(i, j): s for i in a for j in b if (int(z[i]) + int(z[j]) - E // 2) % E == 0 and (s := supports((i, j), km))}
        print(op, len(pairs[op][2]), round(time.time() - t0), "s", flush=True)
    yuk = {}
    r = dict(zip("QuH", ([i for _, i in x] for x in cr.rows(sp, "Q u H")), strict=True))
    quarter = lambda i, q: int(z[i]) == q * E // 4  # noqa: E731
    rows = {"up": ("Q u H", (1, 1, 0)), "down": ("Q d L", (1, 1, 0)), "lepton": ("L L e", (1, 0, 1))}
    for name, (op, q) in rows.items():
        a, b, c = ([i for _, i in x if quarter(i, k)] for x, k in zip(cr.rows(sp, op), q, strict=True))
        yuk[name] = a, b, c, {(i, j, h): s for i in a for j in b for h in c if (s := supports((i, j, h), 6))}
        print(name, len(a), len(b), len(c), len(yuk[name][3]), round(time.time() - t0), "s", flush=True)
    del r
    pickle.dump({"on": S.on, "q": sp.q[S.on], "tr": sp.q.sum(0), "eq": eq, "pairs": pairs, "yuk": yuk, "mult": [int(sp.mult[i]) for i in S.on]}, open(out, "wb"))


class Judge:
    def __init__(self, path, near=None):
        self.near = near
        d = self.d = pickle.load(open(path, "rb"))
        self.n = len(d["on"])
        a = d["q"].astype(float) / 432
        u, s, vh = np.linalg.svd(np.vstack([a, d["tr"][None] / 432]), full_matrices=False)
        k = int((s > 1e-9 * s[0]).sum())
        self.q, self.t = a @ vh[:k].T, d["tr"] / 432 @ vh[:k].T / 100
        assert k == 11
        self.eq = {x: (np.array([sum(1 << p for p in set(m)) for m in v], dtype=np.int64), np.array([np.bincount(m, minlength=self.n) for m in v]))
                   for x, v in d["eq"].items() if v}
        self.memo = {}

    def flat(self, idx):
        if np.linalg.matrix_rank(self.q[idx], 1e-7) < 11:
            return False
        n = len(idx)
        r = linprog(np.r_[np.zeros(n), -1], A_ub=np.hstack([-np.eye(n), np.ones((n, 1))]), b_ub=np.zeros(n), A_eq=np.hstack([self.q[idx].T, np.zeros((11, 1))]),
                    b_eq=-self.t, bounds=[(0, None)] * n + [(None, 1)], method="highs")
        return r.status == 0 and r.x[-1] > 1e-4

    def forces(self, mask):
        """(single equations, deficit of ranks, active equations)."""
        rows, single, out = [], 0, ~mask
        for b, m in self.eq.values():
            ok = (b & out) == 0
            if ok.any() and self.near is not None:               # only terms close to the largest one can balance it
                g = m.sum(1)
                ok &= g <= g[ok].min() + self.near
            k = int(ok.sum())
            if k == 1:
                single += 1
            if k:
                rows.append(m[ok][1:] - m[ok][0])
        rows = [r for r in rows if len(r)]
        if not rows:
            return single, 0, single
        full = np.linalg.matrix_rank(np.vstack(rows), 1e-9)
        bad = max(0, len(rows) - full)
        # group test: greedy removal of the equation that loses least rank finds the worst group in practice
        left = list(range(len(rows)))
        while len(left) > 1:
            rk = [np.linalg.matrix_rank(np.vstack([rows[j] for j in left if j != i]), 1e-9) for i in left]
            i = int(np.argmin(rk))
            left.pop(i)
            bad = max(bad, len(left) - rk[i])
            if rk[i] >= len(left) and len(left) < 5:
                break
        return single, bad, len(rows) + single

    def ranks(self, mask):
        out = ~mask
        res, tot = {}, 0
        for op, (a, b, m) in self.d["pairs"].items():
            w = {}
            for c, s in m.items():
                o = min((n for x, n in s if x & out == 0), default=None)
                if o is not None:
                    w[c] = o
            res[op] = self.assign(w, len(a), a, b)
        for name, (a, b, c, m) in self.d["yuk"].items():
            best = (0, 99, None)
            for h in c:
                w = {}
                for (i, j, k), s in m.items():
                    if k == h:
                        o = min((n for x, n in s if x & out == 0), default=None)
                        if o is not None:
                            w[i, j] = o
                r = self.assign(w, 3, a, b)
                if (-r[0], r[1]) < (-best[0], best[1]):
                    best = (*r, h)
            res[name] = best
        del tot
        return res

    @staticmethod
    def assign(w, top, a, b):
        """Largest matching with the least sum of orders."""
        from scipy.optimize import linear_sum_assignment

        c = np.full((len(a), len(b)), 100.0)
        ia, ib = {x: k for k, x in enumerate(a)}, {x: k for k, x in enumerate(b)}
        for (i, j), o in w.items():
            c[ia[i], ib[j]] = o
        r, s = linear_sum_assignment(c)
        x = np.sort(c[r, s])
        x = x[x < 100][:top]
        return len(x), float(x.sum())

    def judge(self, on):
        mask = sum(1 << int(i) for i in on)
        if mask not in self.memo:
            idx = np.array(sorted(on))
            si, bad, ac = self.forces(mask)
            r = self.ranks(mask)
            want = {"D d": 8, "E e": 7, "L H": 7, "six": 1, "W3": 1, "up": 3, "down": 3, "lepton": 3}
            miss = {k: v - min(v, r[k][0]) for k, v in want.items()}
            cost = 6 * si + 6 * bad + 4 * sum(miss.values()) + 0.05 * sum(v[1] for v in r.values())
            self.memo[mask] = cost, {"single": si, "deficit": bad, "active": ac, "vevs": len(idx), "missing": {k: v for k, v in miss.items() if v}, "ranks, orders": r}
        return self.memo[mask]


def anneal(path, seconds, seed, out, near=None):
    J, rng, t0 = Judge(path, None if near is None else int(near)), np.random.default_rng(int(seed)), time.time()
    seconds = float(seconds)
    on = set(range(J.n))
    c, rec = J.judge(on)
    print("all on", round(c, 2), rec, flush=True)
    pool, steps = {}, 0
    while (t := time.time() - t0) < seconds:
        temp = 3.0 * (1 - (t % (seconds / 4)) / (seconds / 4)) + 0.1
        new = set(on)
        for i in rng.choice(J.n, rng.integers(1, 4), replace=False).tolist():
            new ^= {i}
        steps += 1
        if len(new) < 11:
            continue
        c1, r1 = J.judge(new)
        if c1 < c or rng.random() < np.exp((c - c1) / temp):
            if not J.flat(np.array(sorted(new))):
                continue
            on, c, rec = new, c1, r1
            pool[tuple(sorted(on))] = c, rec
        if len(J.memo) > 300000:
            J.memo.clear()
    best = sorted(pool.items(), key=lambda z: z[1][0])[:40]
    print("steps", steps, "accepted sets", len(pool))
    for s, (c, r) in best[:4]:
        print(round(c, 2), [J.d["on"][i] for i in s], r, flush=True)
    ok = [x for x in pool.items() if not x[1][1]["single"] and not x[1][1]["deficit"]]
    print("sets that pass the F gate", len(ok))
    for s, (c, r) in sorted(ok, key=lambda z: z[1][0])[:3]:
        print(round(c, 2), [J.d["on"][i] for i in s], r, flush=True)
    json.dump([[c, [int(J.d["on"][i]) for i in s], r] for s, (c, r) in best + sorted(ok, key=lambda z: z[1][0])[:40]], open(out, "w"), default=int)


if __name__ == "__main__":
    {"exact": exact, "table": table, "anneal": anneal}[sys.argv[1]](*sys.argv[2:])
