# ruff: noqa: E501
"""Lowest orders of masses, Yukawas and proton-decay terms of the A2^3 class, content 28 (a2cubed-28).

Labels: every rule G, S, H, P of a2cubed_rules.py becomes a sum in one abelian group (15 integers and a
finite part), so terms with k vevs are found by meeting in the middle; `present` then applies the exact
rules, N included, and asks for an invariant of the whole non-abelian group.
Orders are lower bounds (generic coefficients). `cone`: can the charge be cancelled at any order at all?
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE tables K [ROW]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import a2cubed_couplings as co
import a2cubed_rules as ru
import networkx as nx
import numpy as np
import z3xz6_check_orders as zo
from scipy.optimize import linprog
from z3xz6_labels import smith

RNG = np.random.default_rng(7)
M1, M2 = RNG.integers(-(2**62), 2**62, 15), RNG.integers(-(2**62), 2**62, 16)


class Model:
    def __init__(self, row=28):
        self.fl = ru.Fields(row)
        self.f = self.fl.f
        self.vec = co.vectors(self.fl)
        roots = list(self.vec)
        pos = [v for v in roots if next(x for x in v if x) > 0]
        two = {tuple(a + b for a, b in zip(x, y, strict=True)) for x in pos for y in pos}
        self.simple = [v for v in pos if v not in two]
        self.fl.up = [co.raising(self.fl, v) for v in self.simple]
        self.q = np.array([f.charge for f in self.f], dtype=np.int64)
        lab = self.labroots()
        self.hidden = [v for v, w in lab.items() if not any(w)]           # roots of hidden groups
        self.t = defaultdict(list)
        for i, f in enumerate(self.f):
            self.t[f.lab].append(i)
        adj = {j for v in roots if v not in self.hidden for j in co.raising(self.fl, v).values()}
        self.s = [i for i in self.t[0, 0, 0, 0] if i not in adj]
        self.doublets = []
        for v in self.hidden:
            if v in self.simple:
                self.doublets += [(i, j) for i, j in co.raising(self.fl, v).items()]
        self.labels()

    def labroots(self):
        a, b, w, f = self.fl.fr
        ip = self.fl.lat.ip
        y = f - (4 * a + 2 * b) / 3 - w
        out = {}
        for v in self.vec:
            x = np.array(v) / ru.U
            out[v] = tuple(int(t) for t in ru.ints([2 * ip(x, a) / ip(a, a), 2 * ip(x, b) / ip(b, b),
                                                    2 * ip(x, w) / ip(w, w), 6 * ip(x, y)]))
        return out

    def labels(self):
        """free: integers on a basis of the charge lattice; tors: finite part; wt: class of W."""
        basis = np.array(ru.cm.echelon(self.q) if hasattr(ru.cm, "echelon") else echelon(self.q), float)
        c = self.q @ np.linalg.pinv(basis)
        self.free = np.round(c).astype(np.int64)
        assert np.abs(c - self.free).max() < 1e-6
        self.basis = basis
        self.r = np.array([f.r for f in self.f], dtype=np.int64)
        rp = np.hstack([self.r, np.array([f.pr for f in self.f], dtype=np.int64)])
        k = [[6 * (j == i) for j in range(3)] + (-a).tolist() for i, s in enumerate(self.fl.s) for a in s[0]]
        d, v = smith(k)
        x, w = rp.astype(object) @ v, np.array([6, 6, 6, *[0] * 6], dtype=object) @ v
        cols, mods, wt = [], [], []
        for j, m in enumerate(d):
            if m > 1:
                cols.append(x[:, j] % m)
                mods.append(m)
                wt.append(w[j] % m)
            elif m == 0:
                assert not x[:, j].any(), "momentum without a finite rule"
        n = np.array([f.n for f in self.f], dtype=object)
        self.tors = np.column_stack([n % [6, 3], *cols]).astype(np.int64)
        self.mods, self.wt = np.array([6, 3, *mods]), np.array([0, 0, *wt], dtype=np.int64)

    def sets(self):
        t = self.t
        return {
            "Q": t[0, 1, 1, 1], "Q-": t[0, 1, -1, 1], "u": t[0, -1, 0, -4], "d": t[0, -1, 0, 2],
            "D": t[0, 1, 0, -2], "Hu-": t[0, 0, -1, 3], "Hu+": t[0, 0, 1, 3], "L-": t[0, 0, -1, -3],
            "L+": t[0, 0, 1, -3], "e": t[0, 0, 0, 6], "E": t[0, 0, 0, -6], "u1": t[1, 0, 0, -4],
            "d2": t[-1, 1, 0, 2], "d1": t[1, 0, 0, 2], "u2": t[-1, 1, 0, -4], "D1": t[-1, 0, 0, -2],
            "D2": t[1, -1, 0, -2], "Qa": t[1, -1, 1, 1], "six": t[2, 0, 0, -2], "sixb": t[-2, 0, 0, 2],
            "W+": t[0, 0, 2, 0], "W-": t[0, 0, -2, 0],
        }  # fmt: skip


def echelon(rows):
    from a2cubed_check_left import echelon as e

    return e(rows)


class Monomials:
    def __init__(self, m, half=2, ids=None):
        self.m, self.ids = m, np.array(m.s if ids is None else ids)
        n, k0 = len(self.ids), len(m.mods)
        with np.errstate(over="ignore"):
            h = m.free[self.ids] @ M1[: m.free.shape[1]]
        t, r = m.tors[self.ids], m.r[self.ids] // 1
        self.lev = {0: (np.zeros(1, np.int64), np.zeros((1, k0), np.int16), np.zeros((1, 0), np.int16),
                        np.zeros((1, 3), np.int16))}
        for k in range(1, half + 1):
            h0, t0, i0, r0 = self.lev[k - 1]
            last = i0[:, -1].astype(int) if k > 1 else np.zeros(len(i0), int)
            reps = n - last
            base = np.repeat(np.arange(len(i0)), reps)
            new = np.repeat(last, reps) + np.arange(len(base)) - np.repeat(np.cumsum(reps) - reps, reps)
            with np.errstate(over="ignore"):
                self.lev[k] = (h0[base] + h[new], ((t0[base] + t[new]) % m.mods).astype(np.int16),
                               np.column_stack([i0[base], new]).astype(np.int16),
                               (r0[base] + r[new]).astype(np.int16))
        self.key = {}
        with np.errstate(over="ignore"):
            for k, (h1, t1, _, _) in self.lev.items():
                x = h1 + t1.astype(np.int64) @ M2[:k0]
                o = np.argsort(x, kind="stable")
                self.key[k] = x[o], o

    def find(self, extra, k):
        """Sorted rows (positions in ids) of the k fields that complete the fields `extra`."""
        m, e = self.m, list(extra)
        fe, te, re = m.free[e].sum(0), m.tors[e].sum(0), m.r[e].sum(0)
        a, b = k // 2, k - k // 2
        ha, ta, ia, ra = self.lev[a]
        _, _, ib, rb = self.lev[b]
        hb, ob = self.key[b]
        with np.errstate(over="ignore"):
            want = -(fe @ M1[: len(fe)]) - ha + ((m.wt - te - ta) % m.mods) @ M2[: len(m.mods)]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        c = hi - lo
        if not c.any():
            return np.zeros((0, k), np.int16)
        w = np.repeat(np.arange(len(ia)), c)
        j = ob[np.repeat(lo, c) + np.arange(len(w)) - np.repeat(np.cumsum(c) - c, c)]
        ok = (re + ra[w] + rb[j] >= 6).all(1)
        out = np.sort(np.column_stack([ia[w[ok]], ib[j[ok]]]), 1)
        return np.unique(out, axis=0)

    def present(self, extra, row):
        idx = (*extra, *(int(self.ids[i]) for i in row))
        return self.m.fl.allowed(idx) and zo.invariant(self.m.fl, idx)

    def lowest(self, extra, kmax):
        for k in range(max(0, 3 - len(extra)), kmax + 1):
            for r in self.find(extra, k).tolist():
                if self.present(extra, r):
                    return k, r
        return None

    def cone(self, extra):
        """Is -(charge of extra) a sum, with weights >= 0, of charges of the neutral fields?"""
        a = self.m.free[self.ids].T.astype(float)
        r = linprog(np.zeros(a.shape[1]), A_eq=a, b_eq=-self.m.free[list(extra)].sum(0).astype(float),
                    bounds=(0, None), method="highs")
        assert r.status in (0, 2)
        return r.status == 0


def matching(edges):
    g = nx.Graph()
    g.add_edges_from(edges)
    return len(nx.max_weight_matching(g, maxcardinality=True))


OPS = {
    "D d": ("D", "d"), "Hu L": ("Hu+", "L-"), "E e": ("E", "e"), "six": ("six", "sixb"), "W3": ("W+", "W-"),
    "Q u Hu": ("Q", "u", "Hu-"), "Q d L": ("Q", "d", "L-"), "L L e": ("L+", "L-", "e"),
    "u d d": ("u1", "d2", "d"),
}  # fmt: skip


def table(mo, names, kmax):
    g, out = mo.m.sets(), {}
    for x in itertools.product(*(enumerate(g[n]) for n in names)):
        r = mo.lowest([i for _, i in x], kmax)
        if r:
            out[tuple(k for k, _ in x)] = r[0]
        elif not mo.cone([i for _, i in x]):
            out[tuple(k for k, _ in x)] = -1
    return tuple(len(g[n]) for n in names), out


def main(mode="tables", kmax=4, row=28):
    t0, kmax = time.time(), int(kmax)
    m = Model(int(row))
    mo = Monomials(m, (kmax + 1) // 2)
    print("neutral", len(m.s), "hidden doublets among all fields", len(m.doublets), "finite rules", m.mods,
          "class of W", m.wt, {n: v for n, v in m.sets().items()})
    c = ru.cubic(m.fl)
    for x in c:                                                 # labels reproduce the cubic list
        assert not m.free[list(x)].sum(0).any() and not ((m.tors[list(x)].sum(0) - m.wt) % m.mods).any()
    res = {"copies": m.sets(), "kmax": kmax}
    for op, names in OPS.items():
        shape, t = table(mo, names, kmax)
        a = np.full(shape, 99)
        for i, o in t.items():
            a[i] = o
        res[op] = a.tolist()
        print("\n", op, shape, dict(sorted(Counter(a.ravel().tolist()).items())), round(time.time() - t0), "s",
              "(99: not up to", kmax, "; -1: never)", flush=True)
        if len(shape) == 2:
            print(a)
            e = [((("r", i), ("c", j)), o) for (i, j), o in t.items() if o >= 0]
            print("rank by order", {k: matching([x for x, o in e if o <= k]) for k in range(1, kmax + 1)},
                  "at any order at most", matching([((("r"), i), ("c", j)) for i in range(shape[0])
                                                    for j in range(shape[1]) if a[i, j] != -1]))
        else:
            axis = {"Q u Hu": 2, "Q d L": 2, "L L e": 0, "u d d": 0}[op]
            for i in range(shape[axis]):
                print("  copy", i, m.sets()[names[axis]][i], "of", names[axis], np.take(a, i, axis).tolist())
    p = ru.DATA / "a2cubed_28_orders.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"content {row}, all neutral fields on"] = res
    p.write_text(json.dumps(old, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
