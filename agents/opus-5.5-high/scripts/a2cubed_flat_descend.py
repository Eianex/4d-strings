# ruff: noqa: E501
"""Randomised descent: largest sets of vevs with one H_u light up to a given order (a2cubed-flat).

Start from all singlets (one component per hidden doublet). While a neutral product H_u L v_1 ... v_k with k <= ORDER
passes the sector and H-momentum rules (integer program, exact for these rules), switch off one of its vevs:
the one that costs least in the ranks of the mass matrices at k <= KMAX and keeps D = 0 solvable. A sample, not a
proof: other sets may do better. Every accepted set is rechecked by the callers with a2cubed_flat_masses.py.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE FIELDS H ORDER KMAX SECONDS SEED OUT [WEIGHTS d,L,e,S,T [BEGIN [LIGHT [ONLY.json]]]]; '' skips one
"""

import json
import sys
import time

import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def order(f, on, pair, top, cost=None, least=1):
    """Neutral product of the pair with at most `top` vevs obeying the rules S and R (integer program):
    a tuple of indices, None if there is none, 'time' if undecided."""
    n, on = len(on), list(on)
    a, lo, hi = np.zeros((21, n + 2)), [], []
    a[:15, :n] = f.x[on].T / 2592
    b = (-(f.x[pair[0]] + f.x[pair[1]]) / 2592).tolist()
    lo, hi = lo + b, hi + b
    for c, m in ((0, 6), (1, 3)):
        a[15 + c, :n], a[15 + c, n + c] = f.g[on, c], -m
        z = -int(f.g[pair[0], c] + f.g[pair[1], c])
        lo.append(z)
        hi.append(z)
    a[17:20, :n] = f.R[on].T
    lo += (6 - f.R[pair[0]] - f.R[pair[1]]).tolist()
    a[20, :n] = 1
    lo.append(least)
    hi += [np.inf] * 3 + [top]
    r = milp(
        np.concatenate([np.ones(n) if cost is None else cost, [0, 0]]),
        constraints=LinearConstraint(a, lo, hi),
        bounds=Bounds(np.zeros(n + 2), np.full(n + 2, 6.0 * top + 6)),
        integrality=np.ones(n + 2),
        options={"time_limit": 20, "mip_rel_gap": 0.0 if cost is None else 1.0},
    )
    if r.x is None:
        return None if r.status == 2 else "time"
    v = np.round(r.x[:n]).astype(int)
    m = tuple(i for i, k in zip(on, v, strict=True) for _ in range(k))
    assert not (f.x[list(pair)].sum(0) + f.x[list(m)].sum(0)).any()
    return m


class Quick:
    """Ranks by k of all mass matrices for a set of components, from a table of monomials."""

    def __init__(self, f, on, kmax, light, rng, most=6):
        low = fm.Masses(f, on, 0, ()).low
        self.f, self.kmax, self.tab = f, kmax, {}
        mono = fl.Monomials(f, on, max(kmax, most))
        v = np.zeros(f.n, complex)
        v[on] = np.exp(0.3 * rng.normal(size=len(on)) + 2j * np.pi * rng.random(len(on)))
        for name, (p, q) in fm.PAIRS.items():
            a, b = [i for i in f.of[p] if i != light], f.of[q]
            rows = []
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    for k in range(1, (most if name in "ST" else kmax) + 1):
                        for m in mono.allowed((x, low[y]), k):
                            c = np.exp(rng.normal() * 0.5 + 2j * np.pi * rng.random())
                            rows.append((i, j, k, c * np.prod(v[list(m)]), m))
            sup = np.zeros((len(rows), f.n), bool)
            for r, x in enumerate(rows):
                sup[r, list(x[4])] = True
            self.tab[name] = (
                (len(a), len(b)),
                np.array([x[:3] for x in rows], np.int16).reshape(-1, 3),
                np.array([x[3] for x in rows], complex),
                sup,
            )

    def ranks(self, on):
        off = np.ones(self.f.n, bool)
        off[list(on)] = False
        out = {}
        for name, (shape, ijk, c, sup) in self.tab.items():
            ok = ~(sup & off).any(1)
            top = int(ijk[:, 2].max(initial=self.kmax))
            m, got = np.zeros(shape, complex), []
            for k in range(1, top + 1):
                w = ok & (ijk[:, 2] == k)
                np.add.at(m, (ijk[w, 0], ijk[w, 1]), c[w])
                got.append(int(np.linalg.matrix_rank(m, tol=1e-7)) if w.any() else (got or [0])[-1])
            out[name] = got
        return out


class Search:
    def __init__(self, f, quick, h, ls, top, rng, weights):
        self.f, self.q, self.rng = f, quick, rng
        self.pairs = [((h, j), top) for j in ls]  # (pair, first order that is not forbidden)
        self.w, self.cache, self.known = weights, {}, []
        self.twin = {a: b for a, b in f.up[3].items()} | {b: a for a, b in f.up[3].items()}

    def score(self, on):
        key = frozenset(on)
        if key not in self.cache:
            r = self.q.ranks(on)
            self.cache[key] = sum(self.w[n] * (3 * x[-1] + sum(x) / len(x)) for n, x in r.items())
        return self.cache[key]

    def flat(self, on):
        return fl.lp(self.f, on, np.zeros(len(on))).status == 0

    def bad(self, s):
        """A forbidden product H_u L v...: first among the known ones, then by integer programs."""
        t = set(s)
        for m in self.known:
            if m <= t:
                return m
        for n, (pair, last) in enumerate(self.pairs):
            for top in sorted({min(6, last), last}):
                m = order(self.f, s, pair, top, self.rng.random(len(s)) + 0.2)
                if m == "time":
                    return "time"
                if m:
                    self.known.append(frozenset(m))
                    self.pairs.insert(0, self.pairs.pop(n))
                    return self.known[-1]
        return None

    def repair(self, s, keep=()):
        """Switch vevs off until no forbidden product is left; None if D = 0 is lost."""
        s = list(s)
        while (m := self.bad(s)) is not None:
            if m == "time":
                return None
            best = []
            for i in m - set(keep):
                t = [j for j in s if j != i]
                if self.flat(t):
                    best.append((self.score(t) + 0.3 * self.rng.random(), i))
            if not best:
                return None
            s.remove(max(best)[1])
        return s

    def grow(self, s):
        """Switch on whatever creates no forbidden product."""
        s = list(s)
        for i in self.rng.permutation(self.f.of["1"]):
            i = int(i)
            if i in s or self.twin.get(i) in s:
                continue
            t = {*s, i}
            if any(m <= t for m in self.known):
                continue
            if self.bad([*s, i]) is None:
                s.append(i)
        return sorted(s)

    def can_be_on(self, s):
        good = []
        for n, i in enumerate(s):
            c = np.zeros(len(s))
            c[n] = -1
            r = fl.lp(self.f, s, c)
            if r.status == 3 or (r.status == 0 and r.x[n] > 1e-7):
                good.append(i)
        return good

    def start(self):
        s = []
        for i in self.rng.permutation(self.f.of["1"]):
            if self.twin.get(int(i)) not in s:
                s.append(int(i))
        return self.repair(s)


def main(
    fields, h, top, kmax, seconds, seed, out, weights="1,1,1,1,0", begin=None, light="", only=None
):
    f, h, top, kmax = fl.Fields(fields), int(h), int(top), int(kmax)
    if only:  # restrict the vevs to a list, e.g. the fields even under a matter parity
        f.of["1"] = sorted(json.load(open(only)))
    rng = np.random.default_rng(int(seed))
    w = dict(zip("dLeST", map(float, weights.split(",")), strict=True))
    low = fm.Masses(f, f.of["1"], 0, ()).low
    q = Quick(f, f.of["1"], kmax, h, rng)
    print("all on", q.ranks(f.of["1"]), flush=True)
    x = Search(f, q, h, [low[j] for j in f.of["L"]], top, rng, w)
    for t in filter(None, light.split(",")):  # e.g. S:11,T:30, no mass of the sextet up to 11 vevs
        p, a = fm.PAIRS[t[0]], int(t[2:])
        x.pairs.append(((f.of[p[0]][0], low[f.of[p[1]][0]]), a))
    t0, best, tries, now, val = time.time(), -1, 0, None, -1
    if begin:
        now = x.can_be_on(x.grow(x.repair(json.load(open(begin)))))
        val = x.score(now)
    while time.time() < t0 + float(seconds):
        tries += 1
        if now is None:
            s = x.start()
        else:  # switch on one or two forbidden vevs and repair
            off = [i for i in f.of["1"] if i not in now]
            new = [int(i) for i in rng.choice(off, rng.integers(1, 3), replace=False)]
            s = x.repair([j for j in now if x.twin.get(j) not in new] + new, new)
        if s is None:
            continue
        s = x.can_be_on(x.grow(s))
        v = x.score(s)
        if v >= val - 0.7 * rng.exponential():
            now, val = s, v
        if v > best:
            best = v
            print(
                tries,
                round(time.time() - t0),
                "s: vevs",
                len(s),
                fl.unbroken(f, s),
                q.ranks(s),
                flush=True,
            )
            json.dump([int(i) for i in s], open(out, "w"))
    print("tries", tries, "forbidden products met", len(x.known))


if __name__ == "__main__":
    main(*sys.argv[1:])
