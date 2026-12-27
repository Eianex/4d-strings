# ruff: noqa: E501
"""Attack on the mass orders of `parity_light_higgs_31` (skeptic-3): own rules, exact ranks, hidden zeros.

Input: the 263 components with P_R and the N-odd part (output of a2cubed_flat_fields.py, whose states skeptic-2 rebuilt)
and the published set. No function of a2cubed-flat is imported. Three questions:
 1. first order of every mass entry, with rules written again (allowed);
 2. rank over GF(p) with (a) one free coefficient per component monomial and (b) coefficients tied by the hidden SU(2):
    a gap between (a) and (b), or a full rank that only holds in floating point, would be a forced zero;
 3. hidden abelian symmetries: is each mass monomial an integer combination of the allowed cubic monomials, with
    coefficients adding up to 1? Then no phase symmetry (R symmetries included) kept by the cubics can forbid it.
Run: python FILE F28.json FLAT_SETS.json [SET [KMAX]]
"""

import json
import random
import sys
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product

import numpy as np

P = 2**61 - 1
HASH = np.random.default_rng(3).integers(-(2**61), 2**61, 15)
TYPES = {"d": ((1, 0, 0), 2, (0, 1, 0), -2), "L": ((0, 0, 1), 3, (0, 0, 1), -3), "e": ((0, 0, 0), 6, (0, 0, 0), -6),
         "S": ((0, 2, 0), 2, (2, 0, 0), -2), "T": ((0, 0, 2), 0, (0, 0, 2), 0)}


class Model:
    def __init__(self, path):
        d = json.load(open(path, encoding="utf8"))
        f = d["fields"]
        self.x, self.g, self.R, self.pr, self.odd, self.lab = (np.array([a[k] for a in f], np.int64) for k in ("x", "g", "R", "36 P_R", "odd", "lab"))
        self.y = np.array([a["6Y"] for a in f])
        self.s = np.array(d["simple x"], np.int64)
        self.n = len(f)
        self.cur = [[tuple(v) for v in c] for c in d["currents 36 x roots"]]
        self.swap = [bool(v) for v in d["right swap planes"]]
        self.multiplets()

    def image(self, v):
        v = list(v)
        for i in range(3):
            if self.swap[i]:
                v[2 * i], v[2 * i + 1] = v[2 * i + 1], v[2 * i]
        return tuple(v)

    def multiplets(self):
        """Group components into representations: equal sector, H-momentum, even P_R class; strings of the simple roots."""
        pool = defaultdict(list)
        for i in range(self.n):
            even = tuple(a + b for a, b in zip(self.pr[i], self.image(self.pr[i]), strict=True))
            pool[tuple(self.g[i]), tuple(self.R[i]), tuple(self.x[i])].append((even, i))
        left = {k: [i for _, i in sorted(v)] for k, v in pool.items()}
        order = sorted(range(self.n), key=lambda i: -self.lab[i] @ np.array([2, 2, *[1] * (len(self.s) - 2)]))
        used, self.rep = set(), []
        for i in order:
            if i in used or self.lab[i].min() < 0:
                continue
            w = self.weights(tuple(self.lab[i]))
            comp = {}
            for steps, c in w.items():
                t = tuple(self.x[i] - np.array(steps) @ self.s)
                for _ in range(c):
                    pick = [j for j in left.get((tuple(self.g[i]), tuple(self.R[i]), t), []) if j not in used and j not in comp.values()]
                    comp[steps, _] = i if not any(steps) else pick[0]
            used |= set(comp.values())
            self.rep.append((tuple(map(int, self.lab[i])), int(self.y[i]), comp))
        assert len(used) == self.n
        self.of = {}
        for m, (_, _, c) in enumerate(self.rep):
            for (steps, _), j in c.items():
                self.of[j] = m, steps

    @staticmethod
    def weights(lab):
        """{(n_a, n_b, n_w, n_h ...) lowered: multiplicity} for the small representations met here."""
        su3 = {(0, 0): {(0, 0): 1}, (1, 0): {(0, 0): 1, (1, 0): 1, (1, 1): 1}, (0, 1): {(0, 0): 1, (0, 1): 1, (1, 1): 1},
               (2, 0): {(0, 0): 1, (1, 0): 1, (2, 0): 1, (1, 1): 1, (2, 1): 1, (2, 2): 1},
               (0, 2): {(0, 0): 1, (0, 1): 1, (0, 2): 1, (1, 1): 1, (1, 2): 1, (2, 2): 1}}[lab[:2]]
        return {(a, b, *w): c for (a, b), c in su3.items() for w in product(*(range(v + 1) for v in lab[2:]))}

    # ---------------------------------------------------------------- rules
    def passes(self, idx):
        """World-sheet rules for a product of components whose charges add up to zero."""
        idx = list(idx)
        if self.g[idx, 0].sum() % 6 or self.g[idx, 1].sum() % 3:
            return False
        m = self.R[idx].sum(0) // 6 - 1
        if m.min() < 0:
            return False
        twisted = any(self.g[i, 0] % 2 for i in idx)
        # one operator (root a of plane i) for each unit of m_i
        extra = [[]]
        for i in range(3):
            extra = [e + list(c) for e in extra for c in combinations_with_replacement(self.cur[i], int(m[i]))]
        ops = [[(tuple(map(int, self.pr[i])), tuple(map(int, self.odd[i]))) for i in idx] + [(a, None) for a in e] for e in extra]
        if twisted:
            for o in ops:
                t = np.sum([a for a, _ in o], 0)
                if all(a + b == 0 for a, b in zip(t, self.image(t), strict=True)):
                    return True
            return False
        for o in ops:
            sums = {((0,) * 6, (0,) * 22)}
            for a, odd in o:
                odd = odd or (0,) * 22
                im = {(a, odd), (self.image(a), tuple(-v for v in odd))} if any(odd) or odd != (0,) * 22 or a in [tuple(map(int, self.pr[i])) for i in idx] else {(a, odd)}
                sums = {(tuple(p + q for p, q in zip(s[0], z[0], strict=True)), tuple(p + q for p, q in zip(s[1], z[1], strict=True))) for s in sums for z in im}
            if ((0,) * 6, (0,) * 22) in sums:
                return True
        return False


class Monomials:
    def __init__(self, md, on, kmax):
        self.md, self.on = md, np.array(on)
        with np.errstate(over="ignore"):
            self.h = md.x @ HASH
            self.tab = {0: (np.zeros(1, np.int64), np.zeros((1, 0), int))}
            for k in range(1, (kmax + 1) // 2 + 1):
                c = np.array(list(combinations_with_replacement(on, k)))
                s = self.h[c].sum(1)
                o = np.argsort(s)
                self.tab[k] = s[o], c[o]

    def find(self, pair, k):
        """Allowed sorted index tuples of k vevs."""
        with np.errstate(over="ignore"):
            t = -self.h[list(pair)].sum()
            sa, ia = self.tab[k // 2]
            sb, ib = self.tab[k - k // 2]
            lo, hi = np.searchsorted(sb, t - sa), np.searchsorted(sb, t - sa, "right")
        out = set()
        for a in np.flatnonzero(hi > lo):
            for b in range(lo[a], hi[a]):
                out.add(tuple(sorted(map(int, (*ia[a], *ib[b])))))
        good = []
        for m in out:
            assert not (self.md.x[list(pair)].sum(0) + self.md.x[list(m)].sum(0)).any()
            if self.md.passes((*pair, *m)):
                good.append(m)
        return good


def rank_p(m):
    m, r = [[v % P for v in row] for row in m], 0
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        inv = pow(m[r][c], P - 2, P)
        for i in range(r + 1, len(m)):
            if m[i][c]:
                z = m[i][c] * inv % P
                m[i] = [(a - z * b) % P for a, b in zip(m[i], m[r], strict=True)]
        r += 1
    return r


def pairings(n):
    if not n:
        yield ()
        return
    for j in range(1, n):
        rest = [k for k in range(1, n) if k != j]
        for p in pairings(n - 2):
            yield ((0, j), *((rest[a], rest[b]) for a, b in p))


def span(rows):
    """Integer row echelon form (Hermite style) for membership tests."""
    rows, out = [list(r) for r in rows], []
    n = len(rows[0])
    for c in range(n):
        while True:
            nz = [r for r in rows if r[c]]
            if len(nz) < 2:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not p:
                    k = r[c] // p[c]
                    for j in range(n):
                        r[j] -= k * p[j]
        nz = [r for r in rows if r[c]]
        if nz:
            out.append((c, nz[0]))
            rows = [r for r in rows if r is not nz[0]]
    return out


def member(ech, v):
    """'yes', 'only a multiple' (a discrete symmetry may forbid it) or 'no' (a U(1) may)."""
    v, frac = list(v), False
    for c, r in ech:
        if v[c]:
            if v[c] % r[c]:
                frac = True
                v = [a * abs(r[c]) for a in v]
            k = v[c] // r[c]
            v = [a - k * b for a, b in zip(v, r, strict=True)]
    return "no" if any(v) else "only a multiple" if frac else "yes"


def main(path, sets, name="parity_light_higgs_31", kmax="8"):
    kmax, md = int(kmax), Model(path)
    on = json.load(open(sets, encoding="utf8"))["sets"][name]["index"]
    mono = Monomials(md, on, kmax)
    rnd = random.Random(5)
    kind = lambda lab, y: [m for m, r in enumerate(md.rep) if r[0][:3] == lab and r[1] == y]  # noqa: E731
    print("multiplets", len(md.rep), Counter((r[0][:3], r[1]) for r in md.rep))
    val = {i: rnd.randrange(1, P) for i in on}

    def vec(m):  # doublet m as (upper, lower) for the vevs
        return [val.get(md.rep[m][2][(0, 0, 0, h), 0], 0) for h in (0, 1)]

    entries = defaultdict(set)
    for t, (la, ya, lb, yb) in TYPES.items():
        rows = [(m, h) for m in kind(la, ya) for h in range(md.rep[m][0][3] + 1)]
        cols = [(m, h) for m in kind(lb, yb) for h in range(md.rep[m][0][3] + 1)]
        low = {"d": lambda m, h: (1, 1, 0, h), "L": lambda m, h: (0, 0, 1, h), "e": lambda m, h: (0, 0, 0, h),
               "S": lambda m, h: (2, 2, 0, h), "T": lambda m, h: (0, 0, 2, h)}[t]
        free, tied, first = ([[0] * len(cols) for _ in rows] for _ in range(3))
        coef, hist, byk = {}, [], []
        for k in range(1, kmax + 1):
            cnt = 0
            for a, (m, h) in enumerate(rows):
                for b, (n, g) in enumerate(cols):
                    if t == "T" and a > b:
                        continue
                    i, j = md.rep[m][2][(0, 0, 0, h), 0], md.rep[n][2][low(n, g), 0]
                    for mon in mono.find((i, j), k):
                        cnt += 1
                        first[a][b] = first[a][b] or k
                        c = rnd.randrange(1, P)
                        for v in mon:
                            c = c * val[v] % P
                        free[a][b] = (free[a][b] + c) % P
                        entries[t, m, n].add((k, tuple(sorted(md.of[v][0] for v in mon))))
            # tied: every multiplet monomial seen so far at this order, all pairings of its doublets
            for (tt, m, n), s in entries.items():
                if tt != t:
                    continue
                for kk, mon in s:
                    if kk != k:
                        continue
                    dou = [v for v in mon if md.rep[v][0][3]]
                    neu = [v for v in mon if not md.rep[v][0][3]]
                    for a, (m2, h) in enumerate(rows):
                        for b, (n2, g) in enumerate(cols):
                            if (m2, n2) != (m, n):
                                continue
                            vs = [vec(v) for v in dou] + [[int(z == q) for z in (0, 1)] for q, r in ((h, m), (g, n)) if md.rep[r][0][3]]
                            tot = 0
                            for p, pr in enumerate(pairings(len(vs))):
                                c = coef.setdefault((m, n, mon, p), rnd.randrange(1, P))
                                for x, z in pr:
                                    c = c * (vs[x][0] * vs[z][1] - vs[x][1] * vs[z][0]) % P
                                tot += c
                            for v in neu:
                                tot = tot * val[next(iter(md.rep[v][2].values()))] % P
                            tied[a][b] = (tied[a][b] + tot) % P
            hist.append(cnt)
            byk.append((rank_p(free), rank_p(tied)))
        print(t, f"{len(rows)} x {len(cols)}", "monomials by order", hist, "rank (free, tied) by order", byk)
        if t in "ST":
            for key, s in entries.items():
                if key[0] == t:
                    print("   ", sorted(s))
        if t == "L":
            print("    rows of H_u without any entry:", [(tuple(md.g[md.rep[m][2][(0, 0, 0, h), 0]]), m) for a, (m, h) in enumerate(rows) if not any(first[a])])
    # hidden symmetries: all allowed cubics between multiplets
    cub = set()
    x = md.x
    index = defaultdict(list)
    for i in range(md.n):
        index[tuple(x[i])].append(i)
    for i in range(md.n):
        for j in range(i, md.n):
            for l in index.get(tuple(-(x[i] + x[j])), ()):  # noqa: E741
                if l >= j and md.passes((i, j, l)):
                    cub.add(tuple(sorted(md.of[v][0] for v in (i, j, l))))
    cub = [c for c in cub if invariant(md, c)]
    size = len(md.rep)
    rows = [[c.count(m) for m in range(size)] + [1] for c in cub]
    ech = span(rows)
    seen = {m for c in cub for m in c}
    print("cubic couplings between multiplets", len(cub), "rank", len(ech), "| multiplets in no cubic", size - len(seen),
          "| of them on:", sorted({md.of[v][0] for v in on} - seen))
    res = defaultdict(Counter)
    for (t, m, n), s in entries.items():
        for k, mon in s:
            v = Counter((m, n, *mon))
            res[t][k, member(ech, [v[a] for a in range(size)] + [1])] += 1
    for t, c in res.items():
        print("  ", t, "mass monomials in the integer span of the cubics:", dict(sorted(c.items())))


def invariant(md, c):
    """A hidden doublet twice with a singlet of everything else is antisymmetric: drop it."""
    return all(not any(md.rep[m][0][3:]) or k == 1 for m, k in Counter(c).items())


if __name__ == "__main__":
    main(*sys.argv[1:])
