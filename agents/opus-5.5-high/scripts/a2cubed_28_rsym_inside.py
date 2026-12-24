# ruff: noqa: E501
"""Inside one R symmetry of content 28: the best subset A of its fields with F = D = 0 solvable (a2cubed-28-rsym).

`dom` = fields allowed by one-sided charges that forbid W (and mu) at every order. Any A inside keeps those zeros, so what
is left is a small integer program: D-flat, rank 11, one member of a hidden doublet, no F equation with exactly one term
(degree of W <= KW), not more equations than moduli, independent equations (circuit cuts), pairs by matching with <= KM
vevs. An "infeasible" or a proven optimum holds for that domain, degree and vevs^2 in [0.02, 300].
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE "[dom]" LIMIT   |   python FILE W|H|T|S SECONDS SEED "[start]"
"""

import json
import sys
import time

import a2cubed_28_rsym_program as pr
import a2cubed_orders as ao
import a2cubed_vacua as av
import numpy as np
from scipy.optimize import linprog


class Inside(pr.Program):
    def __init__(self, d, dom, gain, fterms=True):
        super().__init__(d)
        dom = set(dom)
        for i in range(d.n):
            if i not in dom:
                self.up[self.xv + i] = 0
        self.dom, self.sup = dom, {}
        self.z = {}
        for t, (_, ent) in d.e.tab.items():
            for (i, j), ss in ent.items():
                if t == "H H" and i == d.top:
                    continue
                ss = [x for x in ss if x <= dom]
                if ss:
                    z = self.z[t, i, j] = self.new(1, 0, 1, 1)
                    self.add({z: 1} | {self.on(x): -1 for x in ss}, -np.inf, 0)
        for k, ss in d.yuk.items():
            ss = [x for x in ss if x <= dom]
            if ss:
                z = self.z[k] = self.new(1, 0, 1, 1)
                if frozenset() not in ss:
                    self.add({z: 1} | {self.on(x): -1 for x in ss}, -np.inf, 0)
        for i in range(3):
            self.add({z: 1 for k, z in self.z.items() if k[:2] == ("up", i)}, -np.inf, 1)
            self.add({z: 1 for k, z in self.z.items() if k[0] == "up" and k[2] == i}, -np.inf, 1)
            self.add({z: 1 for k, z in self.z.items() if k[:2] == ("down", i)}, -np.inf, 1)
        # light d and e: with H_d on, the matrices (D, Q) x d and (E, L) x (e, H_u-like) need full rank
        for j in range(13):
            self.add({z: 1 for k, z in self.z.items() if k[0] in ("D d", "down") and k[2] == j}, -np.inf, 1)
        for j in range(10):
            self.add({z: 1 for k, z in self.z.items() if k[0] in ("E e", "lepton") and k[2] == j}, -np.inf, 1)
        for j in range(7):
            self.add({z: 1 for k, z in self.z.items() if (k[0] == "h l" and k[2] == j) or k[:2] == ("lepton", j)}, -np.inf, 1)
        for t in d.rows:
            for i in range(len(d.rows[t])):
                self.add({z: 1 for k, z in self.z.items() if k[:2] == (t, i)}, -np.inf, 1)
            for j in range(len(d.cols[t])):
                self.add({z: 1 for k, z in self.z.items() if k[0] == t and k[2] == j}, -np.inf, 1)
        self.goal = {z: gain[k[0]] for k, z in self.z.items()}
        self.der = {i: [(x, r) for x, r in t if x <= dom] for i, t in d.der.items()}
        self.f, self.deep, self.mo = {}, set(), None
        for i, t in self.der.items() if fterms else ():
            self.equation(i, t)
        if self.eq:
            self.add({e: 1 for e in self.eq} | {self.xv + i: -1 for i in range(d.n)}, -np.inf, -11)

    def equation(self, i, t, above=0):
        """Every term of dW/dphi_i needs a partner with at most one vev more, so that vevs of one size balance it."""
        if not t:
            return
        w, e = [self.exact(x) for x, _ in t], self.new(1, 0, 1)
        self.eq.append(e)
        for k, v in enumerate(w):
            self.add({v: 1, e: -1}, -np.inf, 0)
            rest = {b for m, b in enumerate(w) if m != k and len(t[m][1]) <= len(t[k][1]) + 1}
            if v not in rest and len(t[k][1]) >= above:
                self.add({v: 1} | {b: -1 for b in rest}, -np.inf, 0)

    def deeper(self, on, kmax):
        """Add the terms with KW .. kmax vevs of the F equations that `on` leaves with a lone lowest term."""
        d, new = self.d, 0
        mo = ao.Monomials(d.e.m, (kmax + 1) // 2, [d.ids[i] for i in on])
        for i in range(d.n):
            if i in on or i in self.deep:
                continue
            f = (d.ids[i],)
            c = []
            for k in range(2, kmax + 1):
                c += [k] * sum(mo.present(f, r) for r in mo.find(f, k).tolist())
                if c and (len(c) > 1 or k > c[0]):
                    break
            if len(c) != 1:
                continue
            if self.mo is None:
                self.names = sorted(self.dom)
                self.mo = ao.Monomials(d.e.m, (kmax + 1) // 2, [d.ids[j] for j in self.names])
            t = [tuple(self.names[a] for a in r) for k in range(d.kw, kmax + 1) for r in self.mo.find(f, k).tolist()
                 if self.mo.present(f, r)]
            t = self.der.get(i, []) + [(frozenset(r), r) for r in t]
            self.der[i] = t
            self.deep.add(i)
            self.equation(i, t, c[0])
            new += 1
        return new

    def on(self, x):
        if x not in self.sup:
            v = self.sup[x] = self.new(1, 0, 1)
            for k in x:
                self.add({v: 1, self.xv + k: -1}, -np.inf, 0)
        return self.sup[x]

    def exact(self, x):
        v = self.on(x)
        if x not in self.f:
            self.f[x] = v
            self.add({v: 1} | {self.xv + k: -1 for k in x}, 1 - len(x), np.inf)
        return v

    def best(self, limit, show=False, kmax=9):
        end = time.time() + limit
        while True:
            msg, on, v, bound, _ = self.solve(max(3, end - time.time()))
            if not on:
                return msg, None, None, None
            cut, rank, neq = av.circuits(self.der, on)
            if not cut and self.deeper(on, kmax):
                continue
            if not cut:
                return msg, on, v, bound
            if show:
                print("   cut", len(cut), "value", v, "equations", neq, "independent", rank, flush=True)
            for a, b in cut:
                self.add({self.exact(x): 1 for x in a} | {self.exact(x): -1 for x in b - a if x <= self.dom}, -np.inf, len(a) - 1)
            if time.time() > end:
                return "time", None, v, bound


GAIN = {"D d": 1.0, "E e": 1.0, "six": 0.0, "W3": 0.0, "H H": 1.0, "h l": 1.0, "up": 0.6, "down": 0.6, "lepton": 0.6}


def closure(d, on, want, tries=20, seed=0):
    """Largest domain found among one-sided charges that keep `on` and forbid all of `want` (rows: K - R(extra))."""
    rng, best, n = np.random.default_rng(seed), None, d.n
    want = np.atleast_2d(want)
    for _ in range(tries):
        w = rng.random(n) * (rng.random(n) < 0.5)
        r = linprog(np.r_[np.zeros(18), w], A_ub=np.block([[d.x, -np.eye(n)], [-want, np.zeros((len(want), n))]]),
                    b_ub=np.r_[np.zeros(n), np.full(len(want), -0.02)],
                    bounds=[(-1, 1)] * 11 + [(0, 1)] * 7 + [(0, 0 if i in on else None) for i in range(n)], method="highs")
        if r.status:
            return None
        a = np.flatnonzero(d.x @ r.x[:18] < 1e-9)
        if best is None or len(a) > len(best):
            best = a
    return best.tolist()


def search(mode, seconds, seed, start, limit=40, kmax=9):
    """Annealing over domains. mode W: R for W = 0; T: one R for W = 0 and one for mu = 0; S: the same R for both."""
    t0 = time.time()
    d, seconds, rng = pr.Data(), float(seconds), np.random.default_rng(int(seed))
    top = d.rows["H H"][d.top]
    w, h = d.k[None, :], np.array([d.k - d.u[top] - d.u[b] for b in d.cols["H H"]])
    wants = {"W": [w], "H": [h], "T": [w, h], "S": [np.r_[w, h]]}[mode]

    def domain(b, tries=3):
        a = set(range(d.n))
        for x in wants:
            c = closure(d, b, x, tries, int(rng.integers(1 << 30)))
            if c is None:
                return None
            a &= set(c)
        return tuple(sorted(a))

    keep, best, v, n, cache = set(json.loads(start)), -1, -1, 0, {}
    print("mode", mode, "start", domain(keep), round(time.time() - t0), "s", flush=True)
    t0 = time.time()
    while time.time() - t0 < seconds:
        new = set(keep)
        for i in rng.choice(d.n, rng.integers(1, 4), replace=False) if n else ():
            new ^= {int(i)}
        dom = domain(new)
        n += 1
        if dom is None or len(dom) < 14:
            continue
        if dom not in cache:
            cache[dom] = Inside(d, dom, GAIN).best(limit, kmax=int(kmax))
        _, on, x, bound = cache[dom]
        x = x if on else 0
        if x < v + (0.1 + 0.45 * (1 + np.cos(2 * np.pi * (time.time() - t0) / 120))) * np.log(rng.random()):
            continue
        keep, v = {i for i in on if rng.random() < 0.6} if on else new, x
        if on and x > best:
            best = x
            print(round(x, 2), "bound", round(bound, 2), "domain", len(dom), "of", list(dom), "\n    A", on, pr.heavy(d, on), "F equations",
                  len(pr.equations(d, on)), "moduli", len(on) - 11, round(time.time() - t0), "s", n, flush=True)
    print("domains", len(cache), "steps", n, "best", best)


def main(dom, limit=100):
    t0, d = time.time(), pr.Data()
    p = Inside(d, json.loads(dom), GAIN)
    print("variables", p.size, "rows", len(p.rows), round(time.time() - t0), "s", flush=True)
    msg, on, v, bound = p.best(float(limit), True)
    print(msg[-60:], "value", v, "bound", bound, "A", on, on and pr.heavy(d, on), on and pr.equations(d, on), round(time.time() - t0), "s")


if __name__ == "__main__":
    (search if sys.argv[1] in "WHTS" else main)(*sys.argv[1:])
