# ruff: noqa: E501
"""Protected H_u of the cubic top, rank-3 Yukawas and every pair massive: how much is missing in each content? (zero-scan)

X(F) = y.q_F + n.r_F, n_i >= 0, w = n1 + n2 + n3. A product of vevs with X >= 0 needs X(F1) + X(F2) (+ X(F3)) + w <= 0. H_u is protected
if X(H_u) + X(L) + w >= 1 for every L (the cone is homogeneous, so 1 is any positive number).
Search (never a proof of absence): entries of the mass and Yukawa matrices are given real products one after the other (charges, torsion of the
label group, m_i >= 0); their vevs, one component for each multiplet, must stay in X >= 0 for some (y, n), checked by a linear programme.
Then the set is filled up, cut to its D-flat part (Cartan, Fayet-Iliopoulos) and counted again. Pairs eaten by broken vectors are taken off.
Score M = P + F: P pairs without mass (all types), F = sum over up, down, lepton of max(0, 3 - light rank). Ranks are upper bounds.
Input: zero_scan_cache.py. The process stops itself above 200 MB.
Run: python FILE zero CACHE.jsonl OUT.jsonl     every neutral field switched on: what no set of vevs can repair
     python FILE search CACHE.jsonl OUT.jsonl SECONDS KEY,KEY,...   (seconds for each content; SEED as last argument, optional)
"""

import itertools
import json
import os
import sys
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, nnls

ONE, Q, U, D, L, E, HU = (0,) * 4, (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6), (0, 0, 1, 3)
FAM = (Q, U, D, L, E)
OLD = os.environ.get("EATEN") == "old"


def in_lattice(base, v):
    v = [int(x) for x in v]
    for b in base:
        j = next(i for i, x in enumerate(b) if x)
        k, r = divmod(v[j], b[j])
        if r:
            return False
        if k:
            v = [x - k * y for x, y in zip(v, b, strict=True)]
    return not any(v)


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def pairs_eaten(vectors):
    """{type: pairs eaten}. The list holds every broken root with Standard Model charge, so the vector R and its conjugate are two entries, and each
    broken generator eats one chiral field: together ONE pair. Until 27 Dec 2026 two were taken off when R is not of its own conjugate type (EATEN=old)."""
    out = {}
    for t in map(tuple, vectors):
        out[min(t, bar(t))] = out.get(min(t, bar(t)), 0) + (1 if OLD and t != bar(t) else 0.5)
    return out


class Content:
    def __init__(self, r):
        self.key, self.list, self.r = r["key"], r["list"], r
        self.type = [tuple(t) for t in r["type"]]
        self.mult = [c[0] for c in r["comp"]]
        self.name = ["{}.{}".format(*c) for c in r["comp"]]
        self.qi, self.ti, self.ri = (np.array(r[k], dtype=np.int64) for k in ("q", "t", "r"))
        self.x = np.c_[self.qi / 12.0, self.ri / 6.0]
        self.t = np.r_[self.ti / 12.0, 0, 0, 0]
        self.tor = [k for k, d in enumerate(r["div"]) if d]
        self.div = [r["div"][k] for k in self.tor]
        self.co = np.array(r["co"], dtype=np.int64)[:, self.tor]
        self.w = np.array(r["w"], dtype=np.int64)[self.tor]
        self.set = {}
        for i, t in enumerate(self.type):
            self.set.setdefault(t, []).append(i)
        self.vev = [i for i in self.set[ONE] if self.qi[i].any()]
        self.eat = pairs_eaten(r["eaten"])
        self.top = {int(h): k for h, k in r["rank of H_u"].items()}
        self.full = int(np.linalg.matrix_rank(self.x[self.vev, :-3], tol=1e-8))
        self.static, self.slack = {}, np.c_[np.zeros((3, self.qi.shape[1])), np.eye(3)]
        rel = [[self.div[a] if a == b else 0 for b in range(-self.qi.shape[1], len(self.div))] for a in range(len(self.div))]
        self.base = ps.echelon([[*map(int, self.qi[i]), *map(int, self.co[i])] for i in self.vev] + rel)

    def st(self, t):
        return self.set.get(t, [])

    def eaten(self, *ts):
        return int(sum(self.eat.get(min(t, bar(t)), 0) for t in ts))

    def matrices(self, h, hd):
        """{name: (rows, columns, term, wanted rank)}; term gives the fields of an entry, None for a zero by the Standard Model."""
        st, out = self.st, {}
        hus, ls = [x for x in st(HU) if x != h], [x for x in st(L) if x != hd]
        two = lambda x, z: (x, z)  # noqa: E731
        for t in self.set:
            b = bar(t)
            if t == ONE or t == HU or b not in self.set:
                continue
            if t == L:
                out["L"] = (hus, ls, two, len(hus) - self.eaten(L))
            elif t == b:
                out[str(t)] = (st(t), st(t), two, len(st(t)) - int(2 * self.eaten(t)))
            elif t in FAM or (b not in FAM and t > b):
                out["QUDLE"[FAM.index(t)] if t in FAM else str(t)] = (st(b), st(t), two, min(len(st(b)), len(st(t))) - self.eaten(t))
        for tag, b, hh in (("up", U, h), ("down", D, hd)):
            bars, qb = set(st(bar(b))), set(st(bar(Q)))
            out[tag] = ([*st(Q), *bars], [*st(b), *qb], lambda x, z, bars=bars, qb=qb, hh=hh: (None if z in qb else (x, z)) if x in bars else ((x, z) if z in qb else (x, z, hh)),
                        len(st(Q)) + len(bars) - self.eaten(b, Q))
        bars, hs = set(st(bar(E))), set(hus)
        out["lepton"] = ([*ls, *bars], [*st(E), *hus], lambda x, z: (None if z in hs else (x, z)) if x in bars else ((x, z) if z in hs else (x, z, hd)), len(ls) + len(bars) - self.eaten(L, E))
        return out

    def product(self, ids, on, cost=None, seconds=2.0):
        """Vevs {component: times} of the cheapest product with the fields ids, None if there is none, False if undecided."""
        n, t = len(on), len(self.tor)
        e = np.r_[-self.qi[list(ids)].sum(0), self.w - self.co[list(ids)].sum(0)].astype(float)
        a = np.r_[np.c_[self.qi[on].T, np.zeros((self.qi.shape[1], t))], np.c_[self.co[on].T, np.diag(self.div)]] if t else self.qi[on].T.astype(float)
        m = np.c_[self.ri[on].T, np.zeros((3, t))]
        z = milp(np.r_[np.zeros(n) if cost is None else cost, np.zeros(t)], integrality=np.ones(n + t),
                 constraints=[LinearConstraint(a, e - 1e-6, e + 1e-6), LinearConstraint(m, -np.inf, -6 - self.ri[list(ids)].sum(0) + 1e-6)],
                 bounds=Bounds(np.r_[np.zeros(n), np.full(t, -500)], np.r_[np.full(n, 40), np.full(t, 500)]), options={"time_limit": seconds})  # fmt: skip
        if z.x is None:
            return None if z.status == 2 else False
        k = np.rint(z.x[:n]).astype(int)
        return {on[i]: int(k[i]) for i in np.flatnonzero(k)}

    # ---------------------------------------------------------- the cone of the vevs
    def target(self, ids):
        """What the vevs of a term have to add up to: minus the charge of the fields, W included."""
        ids = list(ids)
        return -np.r_[self.qi[ids].sum(0) / 12.0, self.ri[ids].sum(0) / 6.0 + 1]

    def cone(self, e, on, scale=None):
        """(coefficients, None) if e lies in the cone of the vevs `on` (and m_i >= 0), else (None, covector y): y.x_v >= 0, y.e < 0."""
        a = np.r_[self.x[on], self.slack].T
        if scale is not None:
            a = a * np.r_[scale, np.ones(3)]
        z, _ = nnls(a, e, maxiter=50 * a.shape[1])
        r = e - a @ z
        n = r @ r
        return (z, None) if n < 1e-16 else (None, -r / n)

    def inside(self, ids, on, ys=()):
        e = self.target(ids)
        if any(y is not None and e @ y < -1e-9 for y in ys):  # the covectors that forbid mu often forbid it too
            return False
        return self.cone(e, on)[1] is None

    def possible(self, ids):
        """With every neutral component switched on: in the lattice (whole numbers, torsion included) and in the cone?"""
        ids = tuple(sorted(ids))
        k = (tuple(self.qi[list(ids)].sum(0)), tuple(self.co[list(ids)].sum(0) % self.div), tuple(self.ri[list(ids)].sum(0)), len(ids))
        if k not in self.static:
            v = [*(-self.qi[list(ids)].sum(0)), *(self.w - self.co[list(ids)].sum(0))]
            self.static[k] = in_lattice(self.base, v) and self.inside(ids, self.vev)
        return self.static[k]

    def flat(self, v):
        """Largest D-flat part of v (Cartan part, with the Fayet-Iliopoulos term)."""
        n = len(v)
        a = self.x[v, :-3].T
        z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, self.t[:-3]], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        return [] if z.status else [i for i, y in zip(v, z.x[:n], strict=True) if y > 1e-6]


class Draw:
    """One constructive attempt. An entry counts as soon as its charge lies in the cone of the vevs (products with whole numbers are
    counted at the end). H_u L is forbidden for each L by its own covector: the charge of mu stays outside the cone."""

    def __init__(self, c, h, hd, rng, start=()):
        self.c, self.h, self.hd, self.rng = c, h, hd, rng
        self.on, self.used, self.dead, self.sure, self.never = [], set(), set(), {}, set()
        self.m = c.matrices(h, hd)
        self.goal = [c.target((h, j)) for j in c.st(L)]
        self.y = [None] * len(self.goal)
        self.good = self.switch(list(start))

    def shield(self, on, new):
        """Covectors that still forbid mu with the vevs on + new, or None."""
        c, ys = self.c, []
        for e, y in zip(self.goal, self.y, strict=True):
            if y is None or (c.x[new] @ y < -1e-9).any():
                _, y = c.cone(e, [*on, *new])
                if y is None:
                    return None
            ys.append(y)
        return ys

    def switch(self, new):
        new = [i for i in dict.fromkeys(new) if i not in self.on]
        ys = self.shield(self.on, new)
        if ys is None:
            return False
        self.y = ys
        self.on += new
        self.used |= {self.c.mult[i] for i in new}
        return True

    def free(self):
        """Neutral components that may still be switched on, one at a time."""
        out = []
        for i in self.c.vev:
            if self.c.mult[i] in self.used or i in self.dead:
                continue
            if self.shield(self.on, [i]) is None:
                self.dead.add(i)
            else:
                out.append(i)
        return out

    def make(self, ids, free, tries=4):
        """Bring the charge of the entry into the cone of the vevs, switching on new ones."""
        c = self.c
        if not c.possible(ids):
            return False
        e = c.target(ids)
        if c.cone(e, self.on)[1] is None:
            return True
        free = [i for i in free if c.mult[i] not in self.used]
        if c.cone(e, [*self.on, *free])[1] is not None:
            self.never.add(ids)
            return False
        for _ in range(tries):
            on = [*self.on, *free]
            x, y = c.cone(e, on, np.r_[np.full(len(self.on), 4.0), np.exp(self.rng.normal(size=len(free)))])
            if y is not None:
                return False
            new = [on[i] for i in np.flatnonzero(x[: len(on)] > 1e-9) if i >= len(self.on)]
            ms = [c.mult[i] for i in new]
            twice = [i for i in new if ms.count(c.mult[i]) > 1]
            if not twice and self.switch(new):
                return True
            drop = int(self.rng.choice(twice or new))
            free = [i for i in free if i != drop]
        return False

    def balance(self):
        """Vevs that cancel the Fayet-Iliopoulos term."""
        c, k = self.c, self.c.qi.shape[1]
        e, free = -c.t[:k], self.free()
        for _ in range(5):
            on = [*self.on, *free]
            s = np.r_[np.full(len(self.on), 4.0), np.exp(self.rng.normal(size=len(free)))]
            z, n = nnls(c.x[on][:, :k].T * s, e)
            if n > 1e-8:
                return False
            new = [on[i] for i in np.flatnonzero(z > 1e-9) if i >= len(self.on)]
            ms = [c.mult[i] for i in new]
            twice = [i for i in new if ms.count(c.mult[i]) > 1]
            if not twice and self.switch(new):
                return True
            drop = int(self.rng.choice(twice or new))
            free = [i for i in free if i != drop]
        return False

    def grow(self, tag, build=True, exact=False):
        """Rank of the matrix by a best matching; with build, vevs are switched on for it."""
        rows, cols, term, want = self.m[tag]
        if not rows or not cols:
            return 0
        nr, nc, c = len(rows), len(cols), self.c
        key = [[None if (t := term(a, b)) is None else tuple(sorted(t)) for b in cols] for a in rows]
        ok = np.zeros((nr, nc), bool)
        for i, j in itertools.product(range(nr), range(nc)):
            k = key[i][j]
            if k is not None:
                ok[i, j] = self.sure.get(k, False) or (not exact and k not in self.never and c.possible(k) and (c.inside(k, self.on, self.y) if self.on else not c.target(k).any()))
                if ok[i, j]:
                    self.sure[k] = True
        tried, free = set(), None
        while True:
            mr, mc = matching(ok)
            rank = int((mr >= 0).sum())
            if rank >= want or not build:
                return min(want, rank)
            reach, stack, col = {i for i in range(nr) if mr[i] < 0}, [i for i in range(nr) if mr[i] < 0], set()
            while stack:
                i = stack.pop()
                for j in np.flatnonzero(ok[i]):
                    if j not in col:
                        col.add(int(j))
                        if mc[j] >= 0 and mc[j] not in reach:
                            reach.add(int(mc[j]))
                            stack.append(int(mc[j]))
            todo = [(i, j) for i in reach for j in range(nc) if j not in col and key[i][j] is not None and key[i][j] not in tried and key[i][j] not in self.never]
            self.rng.shuffle(todo)
            if free is None:
                free = self.free()
            for i, j in todo[:60]:
                k = key[i][j]
                tried.add(k)
                n = len(self.on)
                if self.make(k, free):
                    self.sure[k] = True
                    if len(self.on) > n:
                        free = [v for v in free if self.c.mult[v] not in self.used]
                    for a, b in itertools.product(range(nr), range(nc)):  # equal charges, or already inside
                        if key[a][b] == k:
                            ok[a, b] = True
                    break
            else:
                return rank

    def fill(self):
        for i in self.rng.permutation(self.free()):
            i = int(i)
            if self.c.mult[i] not in self.used and i not in self.dead and not self.switch([i]):
                self.dead.add(i)


def matching(ok):
    """Largest matching of a table of allowed entries: (column of each row, row of each column), -1 if none."""
    nr, nc = ok.shape
    mr, mc = np.full(nr, -1), np.full(nc, -1)
    adj = [np.flatnonzero(r).tolist() for r in ok]

    def walk(i, seen):
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                if mc[j] < 0 or walk(mc[j], seen):
                    mr[i], mc[j] = j, i
                    return True
        return False

    for i in sorted(range(nr), key=lambda i: len(adj[i])):
        walk(i, set())
    return mr, mc


def score(m, rank):
    """(M, P, F, {type: pairs without mass}, light ranks)."""
    lack = {}
    for t, (_, _, _, want) in m.items():
        if t not in ("up", "down", "lepton") and want > rank[t]:
            lack[t] = want - rank[t]
    r = lambda t: rank.get(t, 0)  # noqa: E731
    light = [min(3, rank["up"] - r("U") - r("Q")), min(3, rank["down"] - r("D") - r("Q")), min(3, rank["lepton"] - r("L") - r("E"))]
    p, f = sum(lack.values()), sum(3 - x for x in light)
    return p + f, p, f, lack, light


def ranks(c, h, hd, on, memo=None):
    """Ranks with real products (whole numbers) of the vevs `on` alone: {matrix: rank}. An undecided product counts as absent."""
    m, memo, out = c.matrices(h, hd), {} if memo is None else memo, {}
    for tag, (rows, cols, term, want) in m.items():
        key = [[None if (t := term(a, b)) is None else tuple(sorted(t)) for b in cols] for a in rows]
        ok = np.array([[k is not None and memo.get(k, c.possible(k)) for k in r] for r in key], bool).reshape(len(rows), len(cols))
        while True:
            mr, _ = matching(ok)
            new = [(i, int(j)) for i, j in enumerate(mr) if j >= 0 and key[i][j] not in memo]
            for i, j in new:
                memo[key[i][j]] = ok[i, j] = c.product(key[i][j], on) not in (None, False)
            for i, j in itertools.product(range(len(rows)), range(len(cols))):
                if ok[i, j] and not memo.get(key[i][j], True):
                    ok[i, j] = False
            if not new:
                break
        out[tag] = min(want, int((mr >= 0).sum()))
    return out


def attempt(c, h, hd, rng, weight, start=()):
    d = Draw(c, h, hd, rng, start)
    if not d.good:
        return None
    tags = sorted(d.m, key=lambda t: -weight.get(t, 0) + rng.exponential(0.5))
    at, rank = int(rng.integers(0, 1 + len(tags) // 2)), {}
    for k, t in enumerate(tags):
        if k == at:
            d.balance()
        rank[t] = d.grow(t)
    for t in tags:
        weight[t] = 0.8 * weight.get(t, 0) + 0.4 * (d.m[t][3] > rank[t])
    d.fill()
    flat = c.flat(d.on)
    if not flat:
        return (99, 99, 9, {}, [0, 0, 0]), [], False
    if len(flat) < len(d.on):
        d = Draw(c, h, hd, rng, flat)
    s = score(d.m, {t: d.grow(t, False) for t in d.m})
    return s, flat, int(np.linalg.matrix_rank(c.x[flat][:, :-3], tol=1e-8)) == c.full


def search(c, seconds, seed=0, hs=None):
    rng, t0 = np.random.default_rng(seed), time.time()
    hs = hs or sorted(h for h, k in c.top.items() if k == 1) or sorted(c.top)
    ls, weight, pool, n, seen, best = c.st(L), {}, [], 0, {}, None
    note = lambda x: seen.update({x: seen.get(x, 0) + 1})  # noqa: E731
    while hs and time.time() - t0 < seconds and cm.memory() < 200:
        if pool and rng.random() < 0.65:  # keep a part of a good set
            _, h, hd, on = pool[min(len(pool) - 1, int(rng.exponential(1.5)))][:4]
            keep = rng.random() * 0.7 + 0.25
            start = [i for i in on if rng.random() < keep]
            if rng.random() < 0.15:
                hd = int(rng.choice(ls))
        else:
            h, hd, start = int(rng.choice(hs)), int(rng.choice(ls)), []
        n += 1
        a = attempt(c, h, hd, rng, weight.setdefault((h, hd), {}), start)
        if a is None:
            note("no covector for " + c.name[h])
            continue
        s, on, whole = a
        if not on or not whole:
            note("D = 0 fails" if not on else "a U(1) stays")
            continue
        if len(pool) == 6 and s[:2] > pool[-1][0][:2] or any(set(on) == set(z[3]) and hd == z[2] for z in pool):
            continue
        pool = sorted([*pool, (s, h, hd, on)], key=lambda z: z[0][:2])[:6]
        if best is None or s[:2] < best[0][:2]:
            real = score(c.matrices(h, hd), ranks(c, h, hd, on))  # whole numbers
            if real[0] > s[0]:
                note("cone allows, products do not")
            if best is None or real[:2] < best[0][:2]:
                best = real, h, hd, on, n, round(time.time() - t0)
            if real[0] == 0:
                break
    r = {"key": c.key, "list": c.list, "draws": n, "seconds": round(time.time() - t0), "neutral": len(c.vev), "top H_u": {c.name[h]: k for h, k in c.top.items()}, "notes": seen}
    if best:
        s, h, hd, on, at, sec = best
        r |= {"M": s[0], "P": s[1], "F": s[2], "massless": s[3], "ranks": s[4], "H_u": c.name[h], "H_d": c.name[hd], "vevs": len(on), "found at": [at, sec], "names": [c.name[i] for i in on],
              "others by cone": [[*z[0], c.name[z[1]], c.name[z[2]], len(z[3])] for z in pool]}  # fmt: skip
    return r


def ceiling(c):
    """T0: every neutral component switched on, H_u not protected. Best score over H_u (cubic) and H_d."""
    out = []
    for h, hd in itertools.product(sorted(c.top), c.st(L)):
        m, rank = c.matrices(h, hd), {}
        for tag, (rows, cols, term, want) in m.items():
            ok = np.array([[(t := term(a, b)) is not None and c.possible(t) for b in cols] for a in rows], bool).reshape(len(rows), len(cols))
            rank[tag] = min(want, int((matching(ok)[0] >= 0).sum()))
        out.append((score(m, rank), c.name[h], c.name[hd], c.top[h]))
    return sorted(out, key=lambda z: z[0][:2])


def zero(path, out):
    for c in cache(path):
        r = {"key": c.key, "list": c.list, "top H_u": {c.name[h]: k for h, k in c.top.items()}, "eaten": sum(c.eat.values()), "neutral": len(c.vev), "charges": c.full,
             "pairs": {str(t): min(len(c.st(t)), len(c.st(bar(t)))) for t in c.set if t != ONE and t >= bar(t)}}  # fmt: skip
        z = ceiling(c)
        if z:
            r |= {"M0": z[0][0][0], "best": z[0], "M0 with H_u of rank 1": min((x[0][0] for x in z if x[3] == 1), default=None)}
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(r, default=lambda z: z.item()) + "\n")
        print(c.key, r.get("M0", "no cubic top"), r.get("M0 with H_u of rank 1"), r.get("best"), flush=True)


def cache(path, keys=None):
    for x in open(path, encoding="utf8"):
        r = json.loads(x)
        if keys is None or r["key"] in keys:
            yield Content(r)


def main(path, out, seconds, keys, seed="0"):
    from pathlib import Path

    want = keys.split(",")
    if want[0].startswith("@"):
        want = Path(want[0][1:]).read_text(encoding="utf8").split()
    done = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for k in want:
        if k in done:
            continue
        c = next(cache(path, {k}), None)
        if c is None:
            print(k, "not in the cache", flush=True)
            continue
        r = search(c, float(seconds), int(seed))
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(r, default=lambda z: z.item()) + "\n")
        print(k, r.get("M"), r.get("P"), r.get("F"), r.get("massless"), r.get("ranks"), "draws", r["draws"], r.get("found at"), r["notes"], f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    {"search": main, "zero": zero}[sys.argv[1]](*sys.argv[2:])
