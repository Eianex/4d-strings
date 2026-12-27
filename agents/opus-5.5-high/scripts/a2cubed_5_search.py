# ruff: noqa: E501, E741, UP031
"""Local search among the sets of content 5 that one covector protects (a2cubed-5).

Input: a set with its covector y (a2cubed_5_cov.py, _best.py, _cone.py). Every subset of {v : y.q_v >= 0} keeps the top's H_u
without mu term at any order, so only the other properties are scored: D = 0 with all vevs on, rank 8, masses of all
pairs, weight of the top, ranks of the light Yukawa matrices, F equations with one dominant term, one-loop forces with natural
masses. A sample, not a proof. Run: python FILE FIELDS START.json OUT.json SECONDS SEED [KMASS] [KYUK] [DEG] [WEIGHT of F]
"""

import json
import sys
import time
from itertools import combinations
from math import comb

import a2cubed_5_evaluate as ev
import a2cubed_5_forces as fo
import a2cubed_5_lib as lib
import numpy as np

EPS = 0.2


class Table:
    """Terms of a list of fields products, with random coefficients and the set of vevs each needs (bit masks)."""

    def __init__(self, d, pool, bases, k, pos, rng):
        at, od, m1, m2 = [], [], [], []
        for b in bases:
            for j, t in enumerate(pool.terms(b, k)):
                for m in t.tolist():
                    if len(b) < 3 and not d.real(b, m):
                        continue
                    bits = 0
                    for v in m:
                        bits |= 1 << pos[v]
                    at.append(b)
                    od.append(j)
                    m1.append(bits & (2**62 - 1))
                    m2.append(bits >> 62)
        self.at = np.array(at, np.int16).reshape(len(at), -1)
        self.od = np.array(od, np.int8)
        self.co = 3 ** rng.uniform(-1, 1, len(at)) * np.exp(2j * np.pi * rng.random(len(at)))
        self.m1, self.m2 = np.array(m1, np.int64), np.array(m2, np.int64)

    def on(self, bits):
        a, b = ~(bits & (2**62 - 1)), ~(bits >> 62)
        return ((self.m1 & a) == 0) & ((self.m2 & b) == 0)


class Search:
    def __init__(self, d, h, all_on, kmass, kyuk, deg, seed):
        self.d, self.h, self.all, o = d, h, sorted(all_on), d.of
        self.rng = np.random.default_rng(seed)
        self.pos = {v: n for n, v in enumerate(self.all)}
        half = 3 if comb(len(all_on) + 2, 3) < 30000 else 2
        pool = lib.Pool(d, half, self.all)
        rng = np.random.default_rng(5)
        self.k = min(kmass, 2 * half)
        k = min(kyuk, 2 * half)

        def tab(bases, k):
            return Table(d, pool, bases, k, self.pos, rng)

        self.mass = {n: tab([(i, j) for i in o[n] for j in o[b]], self.k) for n, b in ev.BAR.items()}
        self.up = tab([(q, u, h) for q in o["Q"] for u in o["u"]], k)
        self.down = tab([(q, x, a) for q in o["Q"] for x in o["L"] for a in o["d"]], k)
        self.lep = tab([(a, b, e) for a, b in combinations(o["L"], 2) for e in o["e"]], k)
        self.f = tab([(f,) for f in d.vev], min(deg - 1, 2 * half))
        self.weight = 0.5
        self.idx = {i: n for t in o for n, i in enumerate(o[t])}
        self.cube = [(self.idx[q], self.idx[u]) for x, q, u in d.up if x == h]

    def matrix(self, n, bits):
        t = self.mass[n]
        ok = t.on(bits)
        m = np.zeros((len(self.d.of[n]), len(self.d.of[ev.BAR[n]])), complex)
        r = [self.idx[i] for i in t.at[ok, 0].tolist()]
        c = [self.idx[i] for i in t.at[ok, 1].tolist()]
        np.add.at(m, (r, c), t.co[ok] * EPS ** t.od[ok].astype(float))
        return m

    def tensor(self, t, bits, shape):
        ok = t.on(bits)
        x = np.zeros(shape, complex)
        i = [[self.idx[v] for v in c] for c in t.at[ok].T.tolist()][: len(shape)]
        np.add.at(x, tuple(i), t.co[ok] * EPS ** t.od[ok].astype(float))
        return x

    def score(self, s):
        """(cost, details)"""
        d = self.d
        good = d.usable(s)
        if good is None or len(good) < len(s) or d.rank(s) < 8:
            return None
        bits = sum(1 << self.pos[v] for v in s)
        miss, light, order = 0, {}, {}
        for n in ev.BAR:
            m = self.matrix(n, bits)
            u, sv, _ = np.linalg.svd(m)
            want = len(sv) - (n in ("L", "e"))
            r = int((sv > 1e-9).sum())
            miss += max(0, want - r)
            light[n] = u[:, min(r, want) :].conj()
            order[n] = [round(float(np.log(max(v, 1e-9)) / np.log(EPS)), 1) for v in sv[:want]]
        q, nl, nd = light["Q"], light["L"], light["d"]
        y = np.zeros((6, 3), complex)
        for a, b in self.cube:
            y[a, b] = 1
        top = np.linalg.svd(q.T @ y, compute_uv=False)
        rng = np.random.default_rng(3)
        hd = rng.normal(size=nl.shape[1]) + 1j * rng.normal(size=nl.shape[1])
        hd = nl @ (hd / np.linalg.norm(hd))
        up = q.T @ self.tensor(self.up, bits, (6, 3))
        dn = np.einsum("qld,qa,l,db->ab", self.tensor(self.down, bits, (6, 9, 12)), q, hd, nd)
        le = self.tensor(self.lep, bits, (9, 9, 5))
        le = np.einsum("lme,l,ma,eb->ab", le - le.transpose(1, 0, 2), hd, nl, light["e"])
        sv = {n: np.linalg.svd(m, compute_uv=False)[:3] for n, m in (("u", up), ("d", dn), ("e", le))}
        rk = {n: int((v > 1e-9).sum()) for n, v in sv.items()}
        ok = self.f.on(bits)
        single = 0  # F equations with fewer than two terms of the lowest degree or the next one
        f, od = self.f.at[ok, 0], self.f.od[ok]
        for i in np.unique(f):
            e = od[f == i]
            single += int((e <= e.min() + 1).sum() < 2)
        over = self.count(ok, bits, len(s))
        force = 99.0
        if not miss:
            fixed = [(n, lambda ms, k=k: fo.natural(ms, EPS, k)) for n in ev.BAR for k in order[n]]
            fixed.append(("V", lambda ms: fo.natural(ms, EPS, 1)))
            force = min(fo.solve(fixed, [], 1e3, x)[0] for x in range(7, 13))
        cost = (12 * miss + 8 * max(0.0, 0.7 - top[0]) + 5 * (top[1] > 0.3) + 2 * (9 - sum(rk.values())) + self.weight * (single + over)
                + (min(force, 6) if not miss else 6))
        return cost, {"missing": miss, "top": np.round(top, 3).tolist(), "ranks u d e": list(rk.values()),
                      "single F": single, "F conditions minus unknowns": over, "force": round(force, 2), "orders": order,
                      "yukawas": {n: ["%.0e" % v for v in x] for n, x in sv.items()}}

    def count(self, ok, bits, n):
        """Independent F conditions minus free complex vevs (n less the 8 broken U(1)); the D-terms then only fix the
        point on the complex gauge orbit, because -Tr q is inside the cone of the charges. Not below 0."""
        off, ons = set(), set()
        for f, a, b in zip(self.f.at[ok, 0].tolist(), self.f.m1[ok].tolist(), self.f.m2[ok].tolist(), strict=True):
            if f in self.pos and bits >> self.pos[f] & 1:
                ons.add(tuple(np.flatnonzero([(a | b << 62 | 1 << self.pos[f]) >> i & 1 for i in range(len(self.all))])))
            else:
                off.add(f)
        e = np.zeros((len(ons), len(self.all)))  # supports instead of exponents: same rank in general
        for k, m in enumerate(ons):
            e[k, list(m)] = 1
        return max(0, len(off) + (int(np.linalg.matrix_rank(e)) if len(ons) else 0) - (n - 8))

    def run(self, s, seconds, temp=1.0):
        now, t0 = self.score(s), time.time()
        cur, best, n = (now[0] if now else 1e9), (now[0] if now else 1e9, s, now and now[1]), 0
        while time.time() < t0 + seconds:
            n += 1
            t = set(s)
            for v in self.rng.choice(self.all, self.rng.integers(1, 4), replace=False).tolist():
                if v in t:
                    t.discard(v)
                else:
                    t = {w for w in t if self.d.id[w][0] != self.d.id[v][0]} | {v}
            t = sorted(t)
            if len(t) < 9:
                continue
            good = self.d.usable(t)
            if not good:
                continue
            x = self.score(sorted(good))
            if x and x[0] < cur + temp * self.rng.exponential() * (1 - (time.time() - t0) / seconds):
                s, cur = sorted(good), x[0]
                if cur < best[0] - 1e-9:
                    best = cur, s, x[1]
        return best, n


def main(fields, start, out, seconds, seed, kmass=5, kyuk=4, deg=6, weight=0.5):
    d = lib.Data(fields)
    with open(start, encoding="utf8") as f:
        s = json.load(f)
    on, h = [d.at[tuple(v)] for v in s["vevs"]], d.at[tuple(s["H_u"])]
    y = ev.covector(d, on, h)
    pos = [v for v in d.vev if sum(a * int(b) for a, b in zip(y, d.q[v], strict=True)) >= 0]
    if "y" in s:  # a2cubed_5_cone.py: the vevs listed are all those its covector allows
        pos = on
        one = {}
        for v in np.random.default_rng(int(seed)).permutation(on).tolist():
            one[d.id[v][0]] = v
        on = d.usable(sorted(one.values())) or on
    pos = d.usable(pos)
    t0 = time.time()
    x = Search(d, h, pos, int(kmass), int(kyuk), int(deg), int(seed))
    x.weight = float(weight)
    print(start, len(on), "vevs; protected by the same covector:", len(pos), "| tables", round(time.time() - t0),
          "s, k", x.k, "terms", len(x.down.od), flush=True)
    print("start", x.score(on))
    b, n = x.run(on, float(seconds))
    print(n, "steps; best", round(b[0], 2), len(b[1]), "vevs", b[2], flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as f:
        json.dump({"H_u": s["H_u"], "vevs": [d.id[v] for v in b[1]], "score": b[0], "details": b[2]}, f)


if __name__ == "__main__":
    main(*sys.argv[1:])
