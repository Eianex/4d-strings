# ruff: noqa: E501
"""Inside one R symmetry of content 28: the best subset A of its fields with F = D = 0 solvable (a2cubed-28-rsym).

`dom` = fields allowed by one-sided charges that forbid W (and mu) at every order. Any A inside keeps those zeros, so what
is left is a small integer program: D-flat, rank 11, one member of a hidden doublet, no F equation with exactly one term
(degree of W <= KW), not more equations than moduli, independent equations (circuit cuts), pairs by matching with <= KM
vevs. An "infeasible" or a proven optimum holds for that domain, degree and vevs^2 in [0.02, 300].
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE "[dom]" LIMIT   |   python FILE joint W|T|S SECONDS ["[dom]"] [GAIN] [KMAX] [GAP] [NEED JSON] [NEAR "[A]"] [RADIUS]
     python FILE lns W|T|S|H|P|Q|R|- SECONDS SEED "[start]" [EXTRA] [GAIN] [KMAX]
     python FILE W|H|T|S SECONDS SEED "[start]"
"""

import itertools
import json
import sys
import time

import a2cubed_28_rsym_program as pr
import a2cubed_orders as ao
import numpy as np
import z3xz6_vacua as vc
from scipy.optimize import linprog


def circuits(der, on, draws=20, seed=1):
    """Minimal dependent sets of F equations at leading order, as (supports on, supports off that could help).
    Only terms with at most one vev more than the lowest term of the equation count: a term far above it cannot balance
    vevs of one size. For generic coefficients k equations have a common solution without zeros only if the ratios of
    their terms span k dimensions (the rank of one random combination of ratios for each equation)."""
    s, pos, eq, rng = set(on), {i: k for k, i in enumerate(on)}, [], np.random.default_rng(seed)
    for t in der.values():
        rows = [(x, m) for x, m in t if x <= s]
        if not rows:
            continue
        low = min(len(m) for _, m in rows)
        rows = [(x, m) for x, m in rows if len(m) <= low + 1]
        v = np.zeros((len(rows), len(on)))
        for r, (_, m) in enumerate(rows):
            for a in m:
                v[r, pos[a]] += 1
        have = {x for x, _ in rows}
        eq.append((v[1:] - v[0], have, {x for x, m in t if len(m) <= low + 1} - have))
    if not eq:
        return set(), 0, 0
    a, out = np.array([rng.normal(size=len(d)) @ d if len(d) else np.zeros(len(on)) for d, _, _ in eq]), set()
    rank = int(np.linalg.matrix_rank(a, 1e-8))
    for _ in range(draws if rank < len(a) else 0):
        base = []
        for k in rng.permutation(len(a)):
            b = a[[*base, k]]
            if np.linalg.matrix_rank(b, 1e-8) == len(b):
                base.append(k)
                continue
            z = np.abs(np.linalg.svd(b.T)[2][-1]) > 1e-8
            c = [x for x, t in zip([*base, k], z, strict=True) if t]
            out.add((frozenset(x for j in c for x in eq[j][1]), frozenset(x for j in c for x in eq[j][2])))
    return out, rank, len(a)


class Inside(pr.Program):
    def __init__(self, d, dom, gain, fterms=True):
        super().__init__(d)
        dom = set(dom)
        for i in range(d.n):
            if i not in dom:
                self.up[self.xv + i] = 0
        self.dom, self.sup, self.slope = dom, {}, gain.get("order", 0)
        self.z = {}
        for t, (_, ent) in d.e.tab.items():
            for (i, j), ss in ent.items():
                ss = [x for x in ss if x <= dom]
                if t == "H H" and i == d.top:
                    for x in ss if gain.get("mu") else ():           # gain {"mu": 1}: no mass of H_u(top) with <= KM vevs
                        self.add({self.xv + k: 1 for k in x}, -np.inf, len(x) - 1)
                    continue
                for n in {len(x) for x in ss} if self.slope else range(1 if ss else 0):
                    z = self.z[t, i, j, n] = self.new(1, 0, 1, 1)
                    self.add({z: 1} | {self.on(x): -1 for x in ss if len(x) == n or not self.slope}, -np.inf, 0)
        for op in ("QQD", "QQQL"):                                   # gain {"QQD": 1}: no such term with few vevs
            for x in d.zero[op] if gain.get(op) else ():
                if x <= dom:
                    self.add({self.xv + i: 1 for i in x}, -np.inf, len(x) - 1)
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
        self.add({z: 1 for k, z in self.z.items() if k[0] == "lepton"}, -np.inf, 3)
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
        # `order` in the gains: a pair with n vevs in its mass term is worth 1 - order x (n - 1)
        self.goal = {z: gain[k[0]] * (1 - self.slope * (k[3] - 1) if len(k) > 3 and k[3] else 1) for k, z in self.z.items()}
        self.der = {i: [(x, r) for x, r in t if x <= dom] for i, t in d.der.items()}
        self.f, self.deep, self.mo = {}, set(), None
        self.strict = bool(gain.get("strict"))                       # gain {"strict": 1}: no term of dW made of A at all
        for x in {x for x in vc.least([x for t in self.der.values() for x, _ in t])} if self.strict else ():
            self.add({self.xv + i: 1 for i in x}, -np.inf, len(x) - 1)
        for i, t in self.der.items() if fterms and not self.strict else ():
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
            if self.strict and c:
                bad = next(r for r in mo.find(f, c[0]).tolist() if mo.present(f, r))
                bad = {on[a] for a in bad}
                self.add({self.xv + j: 1 for j in bad}, -np.inf, len(bad) - 1)
                new += 1
                continue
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
            msg, on, v, bound, self.x = self.solve(max(3, end - time.time()))
            if not on:
                return msg, None, None, None
            cut, rank, neq = circuits(self.der, on)
            more = 0 if cut else self.deeper(on, kmax)
            if more:
                if show:
                    print("   deeper: equations", more, "value", v, on, "bound", bound, flush=True)
                continue
            if not cut:
                return msg, on, v, bound
            if show:
                print("   cut", len(cut), "value", v, "equations", neq, "independent", rank, flush=True)
                print("      ", on, pr.heavy(self.d, on), "bound", bound, flush=True)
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


def higgs_zero(p, f, d):
    """The one-sided charge with first variable f also forbids H_u(top) H_d for every copy."""
    top = d.rows["H H"][d.top]
    for b in d.cols["H H"]:
        p.add({f + k: v for k, v in enumerate(d.k - d.u[top] - d.u[b]) if abs(v) > 1e-12}, pr.GAP, np.inf)


def protect(p, f, d, op="QQD"):
    """The charge f also forbids Q Q Dbar (all copies): no exchange of a colour triplet can give Q Q Q L."""
    m = d.e.m
    legs = {"QQD": (m.t[1, -1, 1, 1], m.t[-1, 0, -1, 1], m.sets()["D"]),
            "QQQL": (m.t[0, 1, 1, 1], m.t[1, -1, 1, 1], m.t[-1, 0, -1, 1], [x for j, x in enumerate(m.sets()["L-"]) if j not in d.e.hd])}[op]
    for e in {tuple(np.round(d.k - d.u[list(x)].sum(0), 9)) for x in itertools.product(*legs)}:
        p.add({f + k: v for k, v in enumerate(e) if abs(v) > 1e-8}, pr.GAP, np.inf)


def charges(p, mode, d):
    """One-sided charges of a mode. W: W = 0. S: the same charge also forbids mu. T: another one for mu. P: S and Q Q Dbar
    with one charge. Q: S, and a second charge for Q Q Dbar. R: P and Q Q Q L, all with one charge."""
    f = p.certificate() if mode in "WTSPQR" else None
    if mode in "TH":
        f = p.certificate((d.rows["H H"][d.top], d.cols["H H"][0]))
    if mode in "THSPQR":
        higgs_zero(p, f, d)
    if mode == "Q":
        f = p.certificate()
    if mode in "PQR":
        protect(p, f, d)
    if mode == "R":
        protect(p, f, d, "QQQL")


def joint(mode, seconds, dom="", gain="", kmax=8, gap=0.0, need="{}", near="[]", radius=8):
    """The charge is a variable too: the whole problem in one program (modes: `charges`)."""
    t0, d = time.time(), pr.Data()
    p = Inside(d, json.loads(dom) if dom else range(d.n), GAIN | json.loads(gain or "{}"))
    charges(p, mode, d)
    p.gap = float(gap)
    for t, k in json.loads(need).items():
        p.add({z: 1 for c, z in p.z.items() if c[0] == t}, k, np.inf)
    near = set(json.loads(near))
    if near:
        p.add({p.xv + i: -1 if i in near else 1 for i in range(d.n)}, -np.inf, int(radius) - len(near))
    print("mode", mode, "variables", p.size, "rows", len(p.rows), round(time.time() - t0), "s", flush=True)
    msg, on, v, bound = p.best(float(seconds), True, int(kmax))
    print(msg[-60:], "value", v, "bound", bound, "A", on, on and pr.heavy(d, on), on and pr.equations(d, on), round(time.time() - t0), "s", flush=True)
    return d, p, on


def lns(mode, seconds, seed, start, extra=20, gain="", kmax=9):
    """Large neighbourhood search: the joint program with A plus `extra` random fields as domain, again and again."""
    t0, d, rng = time.time(), pr.Data(), np.random.default_rng(int(seed))
    on, best, v, seen, k = json.loads(start), -1, -1, set(), 0
    print("mode", mode, gain, round(time.time() - t0), "s", flush=True)
    t0 = time.time()
    while time.time() - t0 < float(seconds):
        rest = [i for i in range(d.n) if i not in on]
        dom = sorted({*on, *rng.choice(rest, min(int(extra), len(rest)), replace=False).tolist()})
        p = Inside(d, dom, GAIN | json.loads(gain or "{}"))
        charges(p, mode, d)
        p.gap = 0.005
        p.cut = max(best, 0.0) - 0.7                                # keep plateau moves, prune the rest
        p.add(dict(p.goal), p.cut, np.inf)
        k += 1
        msg, a, x, bound = p.best(40, kmax=int(kmax))
        if a and tuple(a) not in seen:
            seen.add(tuple(a))
            if x > v - 0.35 or rng.random() < 0.15:
                on, v = a, x
            if x > best + 1e-6:
                best = x
                print(round(x, 2), pr.heavy(d, a), {t: sum(1 for z in p.z if z[0] == t and p.x[p.z[z]] > 0.5) for t in ("up", "down", "lepton")},
                      "A", a, "F equations", len(pr.equations(d, a)), "moduli", len(a) - 11, round(time.time() - t0), "s", k, flush=True)
    print("rounds", k, "sets", len(seen), "best", best)


def main(dom, limit=100):
    t0, d = time.time(), pr.Data()
    p = Inside(d, json.loads(dom), GAIN)
    print("variables", p.size, "rows", len(p.rows), round(time.time() - t0), "s", flush=True)
    msg, on, v, bound = p.best(float(limit), True)
    print(msg[-60:], "value", v, "bound", bound, "A", on, on and pr.heavy(d, on), on and pr.equations(d, on), round(time.time() - t0), "s")


if __name__ == "__main__":
    ({"joint": joint, "lns": lns}.get(sys.argv[1]) or (search if sys.argv[1] in "WHTS" else main))(*sys.argv[1 + (sys.argv[1] in ("joint", "lns")):])
