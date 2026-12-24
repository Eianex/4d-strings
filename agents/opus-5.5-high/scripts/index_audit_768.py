"""Levels (2, 2) on the lattices of det 768 with colour or weak diagonal in two level-1 factors.

There the rank is 14 and the charges of e6_z6i_index are complete; z6i-class looked at level (2, 2)
only on gauge roots of level 2. Here at least one of the two is a diagonal. Same filter as
index_audit_scan.py: net 3 (3,2) + 6 (3bar,1) and nothing else coloured, a massless scalar that
ties the halves; then F in I', F.h integer, F^2 = 4 (k_Y = 10/3, integral charges) with
three net families.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE DIR LOG [type ...] [sSTEP]
     (DIR: classes of h, made by index_audit_rank22.py prepare DIR 0 1 ... 24)
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_levels as lv
import e6_z6i_levels_y as ly
import e6_z6i_scan as sc
import index_audit_rank22 as r22
import numpy as np

EPS = 1e-4
GEN = np.random.default_rng(8).normal(size=18)


class Roots:
    def __init__(self, r):
        self.r, self.ip, self.n2 = r, r @ r.T, np.round((r**2).sum(1)).astype(int)
        self.co = 2 * r / self.n2[:, None]
        self.pos = np.flatnonzero(r @ GEN > 0)
        self.of = {k: np.flatnonzero(self.n2 == k) for k in (1, 2)}

    def orth(self, x, *z):
        for k in z:
            x = x[np.abs(self.ip[k, x]) < EPS]
        return x

    def lead(self, x, sub):
        return x[(self.ip[np.ix_(x, sub)] > -EPS).all(1)] if len(sub) and len(x) else x

    def simple_pairs(self, x, p, n):
        for a in self.lead(x, p):
            p1 = self.orth(p, a)
            for b in self.lead(x[np.abs(self.ip[a, x] + n / 2) < EPS], p1):
                yield a, b, self.orth(p1, b)

    def colours(self):
        """(a, b) of norm 1, or (a, b, c, d) of norm 2."""
        for a, b, _ in self.simple_pairs(self.of[1], self.pos, 1):
            yield (a, b)
        for a, b, p in self.simple_pairs(self.of[2], self.pos, 2):
            for c, d, _ in self.simple_pairs(self.orth(self.of[2], a, b), p, 2):
                yield (a, b, c, d)


def signed(c, n, t):
    plus, minus = (c == t).all(1), (c == [-x for x in t]).all(1)
    i = np.concatenate([np.flatnonzero(plus), np.flatnonzero(minus)])
    s = np.concatenate([np.ones(plus.sum(), int), -np.ones(minus.sum(), int)])
    return i, s, s * n[i]


def model(q, n, ro, stat):
    lab = np.round(q @ ro.co.T).astype(int)
    for col in ro.colours():
        c = lab[:, list(col[:2])]
        if len(col) == 4:
            c = c + lab[:, list(col[2:])]
        two = ro.orth(np.intersect1d(ro.pos, ro.of[2]), *col)
        one = ro.orth(np.intersect1d(ro.pos, ro.of[1]), *col) if len(col) == 4 else two[:0]
        parts = [signed(c, n, t) for t in ((0, 1), (2, 0))]
        if len(one):
            stat["pairs, colour diagonal, weak root"] += len(one)
            (i, s, m), (j, t, k) = parts
            x, z = lab[np.ix_(i, one)] * s[:, None], lab[np.ix_(j, one)] * t[:, None]
            good = (np.abs(m @ (x == 2)) < EPS) & (np.abs(m @ (x == 3)) < EPS)
            for v in (0, 1, 2):
                good &= np.abs(k @ (z == v)) < EPS
            count(stat, "root", (m @ (x == 1))[good])
            good &= np.abs(np.abs(m @ (x == 1)) - 3) < EPS
            for w in one[good]:
                yield col, (w,)
        if len(two) > 1:
            ok = np.triu(np.abs(ro.ip[np.ix_(two, two)]) < EPS, 1)
            stat["pairs, weak diagonal, colour " + ("root" if len(col) == 2 else "diagonal")
                 ] += int(ok.sum())
            (i, s, m), (j, t, k) = parts
            x, z = lab[np.ix_(i, two)] * s[:, None], lab[np.ix_(j, two)] * t[:, None]

            def total(x, m, v):
                return sum(((x == a) * m[:, None]).T.astype(float) @ (x == v - a)
                           for a in range(-2, 3))
            d1 = total(x, m, 1)
            good = ok.copy()
            for v in (2, 3):
                good &= np.abs(total(x, m, v)) < EPS
            for v in (0, 1, 2):
                good &= np.abs(total(z, k, v)) < EPS
            count(stat, "diagonal", d1[good])
            good &= np.abs(np.abs(d1) - 3) < EPS
            for a, b in np.argwhere(good):
                yield col, (two[a], two[b])


def count(stat, name, v):
    """Net (3, 2) of the pairs without net sextets or weak triplets with colour."""
    for a, b in zip(*np.unique(np.round(np.abs(v)).astype(int), return_counts=True), strict=True):
        stat[f"net Q, weak {name}", int(a)] += int(b)


def ties(la, col, w):
    x, y, z = la[:, col[0]], la[:, col[1]], la[:, w[0]]
    s = (x == 0) & (y == 0)
    if len(col) == 4:
        s = (x + la[:, col[2]] == 0) & (y + la[:, col[3]] == 0)
    s = s & (z + la[:, w[1]] == 0 if len(w) == 2 else z == 0)
    return s, (s & ((x != 0) | (y != 0)) if len(col) == 4 else None,
               s & (z != 0) if len(w) == 2 else None)


class Reader:
    """Multiplets of a frame given by coroots (methods of e6_z6i_levels_y.Hit)."""
    y, content = ly.Hit.y, ly.Hit.content

    def __init__(self, q, n, co):
        self.q, self.n, self.co = q, n, co


def scan(d, log, which, step):
    t0 = time.time()
    for t in which:
        _, lat, case = lv.lattice(r22.TYPES[t])
        amb, eu = lat.f_vectors()
        stat = Counter()
        hs = r22.classes(d, t)[::step]
        for i, h in enumerate(hs):
            stat["classes"] += 1
            if i % 20 == 0:
                lv.trim(20e6)
            r = sc.unbroken(lat, h)
            ro = Roots(r) if len(r) else None
            if ro is None or len(ro.of[2]) < 4:
                continue
            m = sc.zi.Model(case, h, lat.delta, lat.m)
            m.dd = lat.d1
            q, n = sc.net_index(m)
            if not len(q):
                continue
            full, good, done = None, None, set()
            for col, w in model(q, n, ro, stat):
                stat["hits"] += 1
                if full is None:
                    lh = m.chiral()
                    full = sc.euclid(np.vstack([a for a, _ in lh.values()]))
                    mult = np.concatenate([b for _, b in lh.values()])
                    la = np.round(full @ ro.co.T).astype(int)
                    fh = amb @ sc.G24 @ h
                    good = eu[np.abs(fh - np.round(fh)) < 1e-5]
                neutral, tie = ties(la, col, w)
                if any(z is not None and not z.any() for z in tie):
                    continue
                stat["tied"] += 1
                co = ro.co[list(col[:2])]
                if len(col) == 4:
                    co = co + ro.co[list(col[2:])]
                co = np.vstack([co, ro.co[list(w)].sum(0)])
                fs = good[np.abs(good @ co.T - [2, 0, 2]).max(1) < EPS]
                stat["tied, with F"] += bool(len(fs))
                x = Reader(full, mult, co)
                for f in fs:
                    y = x.y(f)
                    c = x.content(y)
                    if not ly.families(ly.net(c)):
                        continue
                    if any(z is not None and not (np.abs(full[z] @ y) < EPS).any() for z in tie):
                        stat["three families, no neutral tie"] += 1
                        continue
                    stat["THREE FAMILIES"] += 1
                    s = full[neutral & (np.abs(full @ y) < EPS)]
                    key = json.dumps(sorted((str(k), int(v)) for k, v in c.items())), len(s)
                    if key in done:
                        continue
                    done.add(key)
                    comp = sc.components(r)
                    with open(log, "a") as fo:
                        fo.write(json.dumps({"type": t, "class": i * step, "group": " x ".join(
                            f"{sc.label(*z[:2])}_{z[2]}" for z in comp), "colour": len(col) // 2,
                            "weak": len(w), "kY": round(2 * y @ y, 4), "Cartan left": 14 - int(
                                np.linalg.matrix_rank(s, tol=1e-3)), "content": {
                                str(k): int(v) for k, v in sorted(c.items(), key=str)},
                            "216 h": np.round(216 * h).astype(int).tolist(), "co": np.round(
                                co, 6).tolist(), "F": np.round(f, 6).tolist()}) + "\n")
        print(json.dumps({"type": t, **{str(k): v for k, v in sorted(stat.items(), key=str)}}),
              round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    a = sys.argv[3:]
    scan(sys.argv[1], sys.argv[2], [int(z) for z in a if z.isdigit()] or range(25),
         next((int(z[1:]) for z in a if z[0] == "s"), 1))
