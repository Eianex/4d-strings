# ruff: noqa: E501
"""Protected sets of a2cubed_51_cone.py with real terms: every matched mass and Yukawa entry is an explicit product of vevs that passes all
the selection rules, with at most K vevs; the sum of cost(type, k) is minimised over all sets (a2cubed-51).

late: Yukawa entries that only the charges allow (more than K vevs) are accepted at this price. Every set is then rechecked: exact rational D = 0,
only the Standard Model left, an integer covector, numerical ranks with random coefficients.
"""

import itertools
import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as Fr
from math import gcd, lcm

import a2cubed_51_cone as cone
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_thin as thin
import a2cubed_proton_vacuum as pv
import numpy as np
from a2cubed_51_cone import HU, W3, D, E, L, Q, U
from scipy.optimize import linprog

NAMES = {Q: "Q", U: "u", D: "d", L: "L", E: "e", W3: "W"}


class Terms(thin.Terms):
    """All terms made of the even neutral components, once."""

    def __init__(self, m, k, ky):
        self.m = m
        s = [m.neutral.index(i) for i in m.vev]
        super().__init__(m.f, m.g, s, [Fr(1)] * len(s), k)
        self.v = np.random.default_rng(5).uniform(0.7, 1.3, len(s)) * 0.3
        if k > 6:  # quadruples, for seven and eight vevs
            st, n = self.st, len(s)
            idx = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), 4)), np.int16).reshape(-1, 4)
            h = st.S[1][0]
            with np.errstate(over="ignore"):
                st.S.append((h[idx].sum(1), idx))
            st.O.append(np.argsort(st.S[4][0], kind="stable"))
        self.collect(ky)
        g = m.g
        self.sup = {}
        for key, (_, terms) in self.lists.items():
            t3 = {"up": (Q, U, HU), "down": (Q, D, L), "lepton": (L, L, E)}.get(key, key)
            for idx, mono, _ in terms:
                ids = tuple(g.set[t][i] for t, i in zip(t3, idx, strict=True))
                self.sup.setdefault(tuple(sorted(ids)), {}).setdefault(frozenset(mono), set()).add(len(mono))

    def options(self, ids, most=400):
        """[(k, support)] without the redundant ones."""
        got = sorted((min(k), sorted(x)) for x, k in self.sup.get(tuple(sorted(ids)), {}).items())
        out = []
        for k, x in got:
            if not any(j <= k and set(y) <= set(x) for j, y in out):
                out.append((k, x))
        self.cut = max(getattr(self, "cut", 0), len(out) - most)
        return out[:most]


class Real(cone.Programme):
    """Entries with explicit terms."""

    def __init__(self, m, terms, price, late=0, **kw):
        super().__init__(m, **kw)
        self.terms, self.price, self.late = terms, price, late

    def typ(self, ids):
        t = [self.m.g.type[i] for i in ids]
        if len(ids) == 3:
            return {U: "up", D: "down", E: "lepton"}[next(x for x in t if x in (U, D, E))]
        x = next(x for x in t if x in NAMES)
        return NAMES[x]

    def entry(self, ids, name=None):
        ids = tuple(ids)
        key = tuple(sorted(ids))
        if key in self.memo:
            return self.memo[key]
        n, opts = self.typ(ids), self.terms.options(ids)
        es = []
        for k in sorted({k for k, _ in opts}):
            e = self.var(1, 0, 1, 1, float(self.price(n, k)))[0]
            w = [x for j, x in opts if j == k]
            ws = self.var(len(w), 0, 1)
            self.add([e, *ws], [1, *[-1] * len(w)], -np.inf, 0)
            for a, x in zip(ws, w, strict=True):
                for v in x:
                    self.add([a, self.s[v]], [1, -1], -np.inf, 0)
            es.append(e)
            self.kind[e] = n, k, ids
        if self.late and len(ids) == 3:  # Yukawa entries only
            e = super().entry(ids)
            self.cost[e] = float(self.late)
            es.append(e)
            self.kind[e] = n, 99, ids
        self.memo[key] = es
        return es

    def matching(self, rows, cols, terms, want):
        rr, cc, every = defaultdict(list), defaultdict(list), []
        for a, b in itertools.product(rows, cols):
            for ids in terms(a, b):
                if self.m.ok(*ids):
                    for e0 in self.entry(ids):
                        e = self.var(1, 0, 1, 1)[0]  # the same mass term may serve two matrices
                        self.add([e, e0], [1, -1], -np.inf, 0)
                        rr[a].append(e)
                        cc[b].append(e)
                        every.append((e, ids))
        for g in (*rr.values(), *cc.values()):
            self.add(g, 1, 0, 1)
        if want and not every:
            return False
        if want:
            self.add([e for e, _ in every], 1, want, np.inf)
        return every


def build(m, terms, h, hd, price, late=0, masses=(D, U, E, Q, W3, L), up=True, down=True, lepton=True, w_first=0, seed=0, mix=False, **kw):
    ls = [j for j in cone.sets(m, L) if m.ok(h, j)]
    p = Real(m, terms, price, late, **kw)
    p.memo, p.kind, p.ent = {}, {}, {}
    p.covector([(h, j) for j in ls])
    rng = np.random.default_rng(seed)
    for s in p.s:
        p.cost[s] = 1e-3 + 1e-3 * rng.random()
    pair = lambda a, b: [(a, b)]  # noqa: E731
    hus, lall = cone.sets(m, HU), cone.sets(m, L)
    good, hds = True, ls if mix else [hd]  # mix: the light H_d may contain every L that the group allows (necessary conditions only)
    for t in masses:
        if t not in m.set or ps.bar(t) not in m.set:
            continue
        a, b = cone.sets(m, ps.bar(t)), cone.sets(m, t)
        if t == L:
            good &= p.matching([x for x in hus if x != h], [x for x in b if x != hd], pair, len(hus) - 1) is not False
        elif t == ps.bar(t):
            for x in b:
                e = [e for y in b if m.ok(x, y) for e in p.entry((x, y))]
                good &= bool(e)
                p.add(e, 1, 1, np.inf)
            for k0, x in itertools.product(range(1, w_first), b):  # no term below this order
                for e in [e for y in b if m.ok(x, y) for e in p.entry((x, y)) if p.kind[e][1] == k0]:
                    n, k, ids = p.kind[e]
                    for j, sup in terms.options(ids):
                        if j == k:
                            p.add([p.s[v] for v in sup], 1, 0, len(sup) - 1)
        else:
            good &= p.matching(a, b, pair, min(len(a), len(b))) is not False
    if up:
        bars, qb = set(cone.sets(m, ps.bar(U))), cone.sets(m, ps.bar(Q))
        good &= p.matching([*cone.sets(m, Q), *bars], [*cone.sets(m, U), *qb], lambda a, b: ([] if b in qb else [(a, b)]) if a in bars else ([(a, b)] if b in qb else [(a, b, h)]),
                           len(cone.sets(m, Q)) + len(bars)) is not False
    if down:
        bars, qb = set(cone.sets(m, ps.bar(D))), cone.sets(m, ps.bar(Q))
        good &= p.matching([*cone.sets(m, Q), *bars], [*cone.sets(m, D), *qb], lambda a, b: ([] if b in qb else [(a, b)]) if a in bars else ([(a, b)] if b in qb else [(a, b, x) for x in hds]),
                           len(cone.sets(m, Q)) + len(bars)) is not False
    if lepton:
        bars, hr = set(cone.sets(m, ps.bar(E))), [x for x in hus if x != h]
        good &= p.matching([*(x for x in lall if x != hd), *bars], [*cone.sets(m, E), *hr],
                           lambda a, b: ([] if b in hr else [(a, b)]) if a in bars else ([(a, b)] if b in hr else [(a, b, x) for x in hds if x != a]), len(lall) - 1 + len(bars)) is not False
    p.good = good
    return p


# ---------------------------------------------------------------------------------------------- exact checks of one set
def covector(m, on, block):
    """Integers (y on the columns m.col, n on the planes) with Y >= 0 on every vev and Y(H_u) + Y(L) + 6 sum n > 0, checked exactly.
    Y = y.q + n.(6 r_B); returned with the smallest values reached."""
    q = np.hstack([m.qf[on], m.r[on]])
    mu = np.array([np.r_[m.qf[a] + m.qf[b], m.r[a] + m.r[b] + 6] for a, b in block])
    n = q.shape[1]
    z = linprog(np.r_[np.zeros(n), -1], A_ub=np.vstack([np.c_[-q, np.zeros(len(q))], np.c_[-mu, np.ones(len(mu))]]), b_ub=np.zeros(len(q) + len(mu)),
                bounds=[(-1, 1)] * (n - 3) + [(0, 1)] * 3 + [(0, None)], method="highs")
    if z.status or z.x[-1] < 1e-7:
        return None
    y0 = z.x[:n] / np.r_[m.sc, 1, 1, 1]
    qi = [[int(m.q[i][c]) for c in m.col] + [int(v) for v in m.r[i]] for i in on]
    mi = [[int(m.q[a][c] + m.q[b][c]) for c in m.col] + [int(v) + 6 for v in m.r[a] + m.r[b]] for a, b in block]
    zero = [r for r, v in zip(qi, q @ z.x[:n], strict=True) if abs(v) < 1e-9]
    zero += [[int(k == n - 3 + j) for k in range(n)] for j in range(3) if z.x[n - 3 + j] < 1e-9]
    base, piv = echelon(zero, n)
    for den in (10**3, 10**5, 10**7, 10**9):
        top = float(np.abs(y0).max())
        y = [Fr(0)] * n
        for k in range(n):
            if k not in piv:
                y[k] = Fr(float(y0[k] / top)).limit_denominator(den)
        for row, p in zip(base, piv, strict=True):
            y[p] = -sum((row[k] * y[k] for k in range(n) if k not in piv), Fr(0))
        big = lcm(*(v.denominator for v in y))
        w = [int(v * big) for v in y]
        g = gcd(*w) or 1
        w = [v // g for v in w]
        a, b = (min(sum(x * y for x, y in zip(w, r, strict=True)) for r in rows) for rows in (qi, mi))
        if a >= 0 and b > 0 and min(w[-3:]) >= 0:
            return w
    return None


def echelon(rows, n):
    base, piv = [], []
    for r in rows:
        v = [Fr(x) for x in r]
        for b, p in zip(base, piv, strict=True):
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            continue
        k = v[p]
        v = [x / k for x in v]
        for j, b in enumerate(base):
            if b[p]:
                k = b[p]
                base[j] = [x - k * w for x, w in zip(b, v, strict=True)]
        base.append(v)
        piv.append(p)
    return base, piv


def check(m, terms, on, h):
    """All tests of a set of positions `on` (indices of components)."""
    s = [m.neutral.index(i) for i in on]
    fl = m.g.flat(s)
    out = {"vevs": len(on), "D-flat, every charge broken": fl is not None and len(fl) == len(s)}
    if not out["D-flat, every charge broken"]:
        return out
    out["extra roots left"] = pv.roots_left(m.g, s)
    y = pv.exact(m.g, s)
    out["|v|^2"] = y and [str(v) for v in y]
    ls = [j for j in cone.sets(m, L) if m.ok(h, j)]
    out["covector"] = covector(m, on, [(h, j) for j in ls])
    out["group kept"] = [n for _, n in pv.kept(m.g, s)]
    mask = np.isin(m.vev, on)
    out["ranks"] = ranks(m, terms, mask)
    out["score"] = {k: v for k, v in terms.score(mask).items()}
    out["set"] = [list(map(int, m.g.comp[i])) for i in on]
    return out


def ranks(m, terms, mask):
    r = {}
    for a, b in m.g.pairs():
        n = min(terms.lists[a, b][0])
        if n:
            r[pv.rt.name(b)] = [n, *(pv.rt.rank(terms.build((a, b), mask, k)) for k in range(terms.k + 1))]
    return r


def main(path, line, k, late, seconds, *hds):
    r = cone.vacua(path)[int(line)]
    m = cone.Model(r["row"])
    m.symmetry(pv.kept(m.g, cone.positions(m, r)))
    t0 = time.time()
    terms = Terms(m, int(k), int(k))
    print("content", m.row, "terms", {str(a): len(v[1]) for a, v in terms.lists.items()}, f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    price = lambda n, k: float(k)  # noqa: E731
    for h in sorted({c[2] for c in m.cubic_up()}):
        for hd in [j for j in cone.sets(m, L) if m.ok(h, j)]:
            if hds and m.name(hd) not in hds:
                continue
            t0 = time.time()
            p = build(m, terms, h, hd, price, float(late))
            s, on = p.solve(float(seconds), 0.1) if p.good else ("no by the discrete symmetry", None)
            print("H_u", m.name(h), "H_d", m.name(hd), s, f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
            if on:
                used = defaultdict(list)
                for e, (n, kk, _ids) in p.kind.items():
                    if p.sol[e] > 0.5:
                        used[n].append(kk)
                print("  entries", {a: sorted(b) for a, b in used.items()})
                c = check(m, terms, on, h)
                print("  ", json.dumps(c, default=str), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
