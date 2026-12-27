# ruff: noqa: E501
"""F = 0 counted inside the search of sets with a protected Higgs pair, all pairs massive and Yukawa ranks 3, 3, 3 (task protected-f).

S = set of neutral components switched on.  A condition F_i = 0 exists only if some product of vevs of S closes the charges of the field i (whole numbers, torsion, m_i >= 0).
    margin(S) = |S| - (broken generators that keep S) - (conditions) + (gauge identities among them)
A pair (h, hd), the matrices and the products are those of zero_scan.Content.  The search walks over S; the conditions and the missing entries are recounted at every step, with
    supports   {target: products already found}: a product on a subset of S is a product on S;
    covectors  y >= 0 on S and < 0 on the target: no product, for every S on its positive side;
    dead       target without product on S0 although the cone allows it: none on any subset of S0.
A walk is never a proof of absence.
Run: python FILE walk CACHE.jsonl STARTS.jsonl OUT.jsonl SECONDS [KEY,KEY..] [SEED] [PRICE OF A MISSING ENTRY] [MARGIN WANTED]
     python FILE evolve CACHE.jsonl STARTS.jsonl OUT.jsonl STORE SECONDS KEY,KEY.. [ROUNDS] [SEED] [MARGIN WANTED]
     python FILE classes CACHE.jsonl CHARACTERS.jsonl OUT.jsonl SECONDS [KEY,KEY..] [SEED] [FIRST] [MANY]
"""

import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import zero_scan as zs
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def eaten(self, *ts):
    """Pairs eaten by broken vectors.  The list of the cache has the vectors R and the vectors conjugate(R) as two entries; together they eat ONE pair (R, conjugate(R)).
    zero_scan and mu_nogo_certificates subtract two; corrected here for every script that imports this file."""
    n = sum(self.eat.get(min(t, zs.bar(t)), 0) / (1 if t == zs.bar(t) else 2) for t in ts)
    return int(n) if n == int(n) else n


zs.Content.eaten = eaten


def bits(ids):
    z = 0
    for i in ids:
        z |= 1 << int(i)
    return z


def ones(z):
    out = []
    while z:
        b = z & -z
        out.append(b.bit_length() - 1)
        z ^= b
    return out


def generators(c):
    """Hidden roots on the neutral components: [(root, matrix)], minuscule multiplets (every weight once); simple roots with coefficient 1, the others by commutators."""
    pos = {i: a for a, i in enumerate(c.vev)}
    by = {}
    for i in c.vev:
        by.setdefault(c.mult[i], []).append(i)
    n = len(c.vev)
    diff = {}
    every = {}
    for i, m in enumerate(c.mult):
        every.setdefault((m, c.type[i]), []).append(i)
    for v in every.values():
        for i in v:
            for j in v:
                if i != j:
                    diff[tuple((c.qi[j] - c.qi[i]).tolist())] = 1
    want = sum(k * (k + 1) for k, _ in c.r["hidden"])
    keys = list(diff)
    keys = [k for k in keys if not all(x % 2 == 0 for x in k) or tuple(x // 2 for x in k) not in diff]      # twice a root: a triplet
    # roots = differences that are not needed as a sum of two others only for non-roots (the 6 of SU(4)): keep the shortest closed system
    if len(keys) > want:
        g = np.array(keys, float)
        w = np.linalg.pinv(np.cov(c.qi.astype(float).T) + 1e-9 * np.eye(c.qi.shape[1]))
        size = np.einsum("ij,jk,ik->i", g, w, g)
        keys = [keys[i] for i in np.argsort(size)[:want]]
    rng = np.random.default_rng(1)
    lin = rng.normal(size=c.qi.shape[1])
    posi = [k for k in keys if np.dot(k, lin) > 0]
    ps = set(posi)
    simple = [k for k in posi if not any(tuple(np.subtract(k, p).tolist()) in ps for p in posi if p != k)]

    def ladder(r):
        e = np.zeros((n, n))
        for v in by.values():
            at = {tuple(c.qi[i].tolist()): i for i in v}
            for i in v:
                j = at.get(tuple((c.qi[i] + np.array(r)).tolist()))
                if j is not None:
                    e[pos[j], pos[i]] = 1
        return e

    out = {r: ladder(r) for r in simple}
    out |= {tuple(-x for x in r): e.T for r, e in list(out.items())}
    for _ in range(4):
        for a, x in list(out.items()):
            for b, y in list(out.items()):
                s = tuple(np.add(a, b).tolist())
                if s in diff and s not in out and s in set(keys):
                    k = x @ y - y @ x
                    if np.abs(k).max() > 1e-9:
                        out[s] = k
    return [(np.array(r), e) for r, e in out.items()], len(out) == len(keys) <= want


class Walk:
    def __init__(self, c, h, hd, seed=0, allow=None):
        self.c, self.h, self.rng = c, h, np.random.default_rng(seed)
        self.sup, self.dead, self.memo, self.lat = {}, {}, {}, {}
        self.ys = []                                        # (covector, mask of the fields with y < 0)
        self.xv = c.x[c.vev]
        self.vev = list(c.vev) if allow is None else [i for i in c.vev if i in set(allow)]     # components that may be switched on
        self.gen, self.complete = generators(c)
        self.key, self.soft = {}, False
        self.tables = {}
        self.turn(hd)
        q = c.qi[c.vev].astype(float)
        self.q = q / np.abs(q).max()
        g = np.random.default_rng(5)
        self.val = np.exp(g.normal(0, 0.3, len(c.vev)) + 1j * g.uniform(-3, 3, len(c.vev)))
        self.at = {i: a for a, i in enumerate(c.vev)}

    def turn(self, hd):
        """Take the component hd as H_d."""
        self.hd, c = hd, self.c
        if hd not in self.tables:
            self.tables[hd] = {}
            for tag, (rows, cols, term, want) in c.matrices(self.h, hd).items():
                if want <= 0:
                    continue
                key = [[None if (t := term(a, b)) is None else tuple(sorted(t)) for b in cols] for a in rows]
                self.tables[hd][tag] = key, want, [[k is not None and c.possible(k) for k in r] for r in key]
        self.cells = self.tables[hd]

    def target(self, ids):
        k = self.key.get(ids)
        if k is None:
            k = self.key[ids] = self.c.target(ids)
        return k

    def outside(self, ids, s):
        """Is there a stored reason for no product of S with the fields ids?"""
        e = self.target(ids)
        if any(not (n & s) and y @ e < -1e-7 for y, n in self.ys):
            return True
        return any(not (s & ~d) for d in self.dead.get(ids, ()))

    def has(self, ids, s):
        """Is there a product?  With self.soft: only the cone and the lattice are asked (an upper bound), stored reasons first."""
        k = ids, s
        if k in self.memo:
            return self.memo[k]
        if self.soft:
            k = ids, s, 0
            if k in self.memo:
                return self.memo[k]
        r = self._has(ids, s)
        if len(self.memo) > 400000:
            self.memo.clear()
        self.memo[k] = r
        return r

    def _has(self, ids, s):
        if any(not (p & ~s) for p in self.sup.get(ids, ())):
            return True
        if self.outside(ids, s):
            return False
        on = ones(s)
        z, y = self.c.cone(self.target(ids), on)
        if y is not None:
            y = y / np.abs(y).max()
            neg = bits(self.c.vev[a] for a in np.flatnonzero(self.xv @ y < -1e-7))
            self.ys.append((y, neg))
            if neg & s or y @ self.target(ids) > -1e-7:     # rounding: do not trust this one
                self.ys.pop()
                self.dead.setdefault(ids, []).append(s)
            return False
        if not zs.in_lattice(self.lattice(s), self.goal(ids)):
            self.dead.setdefault(ids, []).append(s)
            return False
        face = self.face(ids, on)
        if len(face) < len(on) and not zs.in_lattice(self.lattice(bits(face)), self.goal(ids)):
            self.dead.setdefault(ids, []).append(s)
            return False
        if self.soft:
            return True
        p = self.product(ids, face)
        if p is None or p is False:
            if p is None:
                self.dead.setdefault(ids, []).append(s)
            return False
        self.sup.setdefault(ids, []).append(bits(p))
        return True

    def goal(self, ids):
        c, ids = self.c, list(ids)
        return [*(-c.qi[ids].sum(0)), *(c.w - c.co[ids].sum(0))]

    def lattice(self, s):
        if s not in self.lat:
            c = self.c
            n = c.qi.shape[1]
            rel = [[c.div[a] if a == b else 0 for b in range(-n, len(c.div))] for a in range(len(c.div))]
            if len(self.lat) > 2000:
                self.lat.clear()
            self.lat[s] = zs.ps.echelon([[*map(int, c.qi[i]), *map(int, c.co[i])] for i in ones(s)] + rel)
        return self.lat[s]

    def face(self, ids, on):
        """Vevs that can appear in some product with positive real exponents."""
        n = len(on)
        a = np.r_[self.c.x[on], self.c.x[on], self.c.slack].T
        z = linprog(np.r_[-np.ones(n), np.zeros(n + 3)], A_eq=a, b_eq=self.target(ids), bounds=[(0, 1e-3)] * n + [(0, None)] * (n + 3), method="highs")
        return on if z.x is None else [i for i, v in zip(on, z.x[:n] + z.x[n : 2 * n], strict=True) if v > 1e-8]

    def product(self, ids, on, cost=None):
        """Some product (whole numbers), {} for the empty one, None if there is none, False if undecided.  The first one found is taken: no optimum is needed."""
        c, ids = self.c, list(ids)
        n, t = len(on), len(c.tor)
        e = np.array(self.goal(ids), float)
        a = np.r_[np.c_[c.qi[on].T, np.zeros((c.qi.shape[1], t))], np.c_[c.co[on].T, np.diag(c.div)]]
        top = -6 - c.ri[ids].sum(0)
        rows = np.r_[a, np.c_[c.ri[on].T, np.zeros((3, t))]]
        z = milp(np.r_[np.exp(self.rng.normal(size=n)) if cost is None else cost, np.zeros(t)], integrality=np.ones(n + t), constraints=LinearConstraint(rows, np.r_[e, np.full(3, -np.inf)], np.r_[e, top]),
                 bounds=Bounds(np.r_[np.zeros(n), np.full(t, -500)], np.r_[np.full(n, 40), np.full(t, 500)]), options={"time_limit": 3.0, "mip_rel_gap": 0.6})  # fmt: skip
        if z.x is None:
            return None if z.status == 2 else False
        k = np.rint(z.x[:n]).astype(int)
        assert not np.any(a[:, :n] @ k + a[:, n:] @ np.rint(z.x[n:]) - e) and np.all(rows[-3:, :n] @ k <= top)
        return {on[i]: int(k[i]) for i in np.flatnonzero(k)}

    # ------------------------------------------------------------------ the two counts
    def missing(self, s, limit=99):
        """Entries that the matrices still need, by matrix; stops when the total passes LIMIT."""
        out, tot = {}, 0
        for tag, (key, want, may) in self.cells.items():
            ok = np.array([[k in self.sup and may[a][b] and any(not (p & ~s) for p in self.sup[k]) for b, k in enumerate(r)] for a, r in enumerate(key)], bool)
            if int((zs.matching(ok)[0] >= 0).sum()) >= want:
                continue
            ok = np.array(may, bool)
            while True:
                mr, _ = zs.matching(ok)
                bad = [(i, int(j)) for i, j in enumerate(mr) if j >= 0 and not self.has(key[i][j], s)]
                if not bad:
                    break
                for i, j in bad:
                    k = key[i][j]
                    for a in range(len(key)):
                        for b in range(len(key[0])):
                            if key[a][b] == k:
                                ok[a, b] = False
            r = want - int((mr >= 0).sum())
            if r > 0:
                out[tag] = r
                tot += r
                if tot > limit:
                    break
        return tot, out

    def repair(self, s, tag):
        """S with the vevs of a product that adds one entry to the matrix TAG, or None."""
        key, _, may = self.cells[tag]
        ok = np.array([[may[a][b] and any(not (p & ~s) for p in self.sup.get(k, ())) for b, k in enumerate(r)] for a, r in enumerate(key)], bool)
        mr, mc = zs.matching(ok)
        nr, nc = ok.shape
        reach = {i for i in range(nr) if mr[i] < 0}
        stack, col = list(reach), set()
        while stack:
            i = stack.pop()
            for j in np.flatnonzero(ok[i]):
                if int(j) not in col:
                    col.add(int(j))
                    if mc[j] >= 0 and int(mc[j]) not in reach:
                        reach.add(int(mc[j]))
                        stack.append(int(mc[j]))
        todo = [(i, j) for i in reach for j in range(nc) if j not in col and may[i][j]]
        if not todo:
            return None
        k = key[(z := todo[int(self.rng.integers(len(todo)))])[0]][z[1]]
        near = [t for t in ({k} | {key[a][b] for a, b in todo})]
        k = near[int(self.rng.integers(len(near)))]
        on = ones(s) + [i for i in self.vev if not s >> i & 1 and self.protected(s | 1 << i)]
        if self.c.cone(self.target(k), on)[1] is not None:       # it needs vevs that S cannot have: put them first, then what still fits of S
            if self.rng.random() > 0.15 or self.c.cone(self.target(k), self.vev)[1] is not None:
                return None
            p = self.product(k, self.vev, np.array([0.3 if s >> i & 1 else 1.0 for i in self.vev]) * np.exp(0.7 * self.rng.normal(size=len(self.vev))))
            if not p or not self.protected(bits(p)):
                return None
            self.sup.setdefault(k, []).append(bits(p))
            t = bits(p)
            for i in self.rng.permutation(ones(s & ~t)):
                if self.protected(t | 1 << int(i)):
                    t |= 1 << int(i)
            return t
        cost = np.array([0.05 if s >> i & 1 else 1.0 for i in on]) * np.exp(0.7 * self.rng.normal(size=len(on)))
        p = self.product(k, on, cost)
        if not p:
            return None
        self.sup.setdefault(k, []).append(bits(p))
        return s | bits(p)

    def used(self, s):
        """Vevs of one choice of products that fills every matrix."""
        z = 0
        for key, _want, may in self.cells.values():
            ok = np.array([[m and self.has(k, s) for m, k in zip(r, q, strict=True)] for r, q in zip(may, key, strict=True)], bool)
            mr, _ = zs.matching(ok)
            for i, j in enumerate(mr):
                if j >= 0:
                    ps = [p for p in self.sup.get(key[i][j], [0]) if not p & ~s] or [0]
                    z |= min(ps, key=lambda p: (p & ~z).bit_count())
        return z

    def protected(self, s):
        return not any(self.has(tuple(sorted((self.h, j))), s) for j in self.c.st(zs.L))

    def conditions(self, s):
        return [i for i in self.c.vev if self.has((i,), s)]

    def margin(self, s):
        """dict: vevs, moved (rank of the generators that keep S), F, identities, margin, left (U(1) and roots not broken)."""
        c = self.c
        on = [self.at[i] for i in ones(s)]
        eq = [self.at[i] for i in self.conditions(s)]
        x = np.zeros(len(c.vev), complex)
        x[on] = self.val[on]
        car = (self.q * x[:, None]).T
        off = np.ones(len(x), bool)
        off[on] = False
        inn, every = [*car], [*car]
        for _, e in self.gen:
            v = e @ x
            every.append(v)
            if np.abs(v[off]).max(initial=0) < 1e-12:
                inn.append(v)
        rk = lambda a: int(np.linalg.matrix_rank(np.array(a), tol=1e-7)) if len(a) else 0  # noqa: E731
        # combinations of generators that keep the span of S (generic: single roots are enough for minuscule multiplets with one weight each)
        moved, broken = rk(inn), rk(every)
        rel = rk(np.array(every)[:, eq]) if eq else 0
        r0 = rk(car)
        return {"vevs": len(on), "moved": moved, "F": len(eq), "identities": rel, "margin": len(on) - moved - len(eq) + rel, "U(1) left": c.full - r0, "broken": broken}

    def lonely(self, s, eq=None):
        """Conditions fed by a single product of vevs at every degree (other than one with the same fields in other powers): with every vev of S on they cannot vanish."""
        out = []
        for i in eq if eq is not None else self.conditions(s):
            ps = {p for p in self.sup.get((i,), ()) if not p & ~s}
            if len(ps) > 1:
                continue
            if not ps:
                ps = {bits(self.product((i,), ones(s)) or {})}
                self.sup.setdefault((i,), []).extend(ps)
            p = next(iter(ps))
            if not any(self.has((i,), s & ~(1 << j)) for j in ones(p)):
                out.append(i)
        return out

    def left(self, s):
        """U(1) left that are not inside an unbroken simple hidden factor."""
        c, on = self.c, ones(s)
        r0 = int(np.linalg.matrix_rank(self.q[[self.at[i] for i in on]], tol=1e-8)) if on else 0
        if r0 == c.full:
            return 0
        roots = [r for r, _ in self.gen if not np.any(self.stay(r, on))]
        rr = int(np.linalg.matrix_rank(np.array(roots, float))) if roots else 0
        return c.full - r0 - rr

    def stay(self, r, on):
        """Does the hidden root r move some vev of S?  (a component whose partner by +r or -r exists)"""
        e = next(e for a, e in self.gen if a is r)
        z = [self.at[i] for i in on]
        return np.abs(e[:, z]).sum() + np.abs(e[z]).sum()

    def flat(self, s):
        return bits(self.c.flat(ones(s)))

    def grow(self, s, order=None):
        """Fields that add no condition and keep the protection, by the stored covectors and dead sets only."""
        guard = [(i,) for i in self.c.vev if not self.has((i,), s)] + [tuple(sorted((self.h, j))) for j in self.c.st(zs.L)]
        cand = [i for i in self.vev if not s >> i & 1]
        if order is None:
            self.rng.shuffle(cand)
        for i in cand:
            t = s | 1 << i
            if all(self.outside(g, t) for g in guard):
                s = t
        return s


def value(w, s, limit=99):
    """(missing, margin dict) or None if S is not admissible."""
    if not w.protected(s) or w.left(s) > 0:
        return None
    n, by = w.missing(s, limit)
    m = w.margin(s)
    m["single"] = 0 if w.soft else len(w.lonely(s))
    return n, by, m


def fresh(w, tries=40):
    """A D-flat protected set as large as a random order gives, or None."""
    for _ in range(tries):
        s = 0
        w.soft = True
        for i in w.rng.permutation(w.vev):
            if w.protected(s | 1 << int(i)):
                s |= 1 << int(i)
        w.soft = False
        s = w.flat(s)
        if s and w.protected(s) and w.left(s) == 0:
            return s
    return None


def walk(w, start, seconds, a=3.0, temp=1.0, log=False, stop=1):
    """Annealing on a * missing + max(0, -margin), from START."""
    c, rng, t0 = w.c, w.rng, time.process_time()
    s = w.flat(start)
    v = value(w, s)
    if v is None:
        return None
    cost = lambda v: a * v[0] - min(v[2]["margin"], stop) + 1.5 * v[2]["single"]  # noqa: E731
    best = full = (s, v)
    cur, n, hd = (s, v), 0, w.hd
    best_hd = full_hd = hd
    if v[0]:
        full = None
    note = {}
    while time.process_time() - t0 < seconds:
        n += 1
        s, v = cur
        k = 1 + int(rng.exponential(1.2))
        on = ones(s)
        u = rng.random()
        t = s
        if v[0] and rng.random() < 0.35:
            t = w.repair(s, str(rng.choice(list(v[1]))))
            if t is None:
                continue
            if rng.random() < 0.5:
                for i in rng.choice(on, min(k, len(on)), replace=False):
                    t &= ~(1 << int(i))
        elif rng.random() < 0.06:
            w.turn(int(rng.choice(c.st(zs.L))))
        elif u < 0.45:
            for i in rng.choice(on, min(k, len(on)), replace=False):
                t &= ~(1 << int(i))
        elif u < 0.6:                                        # take away what feeds one condition
            eq = [i for i in w.conditions(s)]
            if eq:
                e = (int(rng.choice(eq)),)
                for _ in range(12):
                    ps = [p for p in w.sup.get(e, ()) if not p & ~t]
                    if not ps:
                        if not w.has(e, t):
                            break
                        continue
                    t &= ~(1 << int(rng.choice(ones(ps[0]))))
        elif u < 0.8:
            off = [i for i in w.vev if not s >> i & 1]
            for i in rng.choice(off, min(k, len(off)), replace=False):
                t |= 1 << int(i)
        else:
            off = [i for i in w.vev if not s >> i & 1]
            t |= 1 << int(rng.choice(off))
            for i in rng.choice(on, min(k, len(on)), replace=False):
                t &= ~(1 << int(i))
        if t == s and w.hd == hd:
            continue
        if not w.protected(t):
            note["mu"] = note.get("mu", 0) + 1
            w.turn(hd)
            continue
        if rng.random() < 0.5:
            t = w.grow(t)
        t = w.flat(t)
        if not t or t == s and w.hd == hd:
            w.turn(hd)
            continue
        toss = -temp * np.log(rng.random())
        w.soft = True
        x = value(w, t, v[0] + 3)
        w.soft = False
        if x is not None and cost(x) - cost(v) < toss + 1:
            x = value(w, t, v[0] + 3)
        elif x is not None:
            w.turn(hd)
            continue
        if x is None:
            note["mu or U(1)"] = note.get("mu or U(1)", 0) + 1
            w.turn(hd)
            continue
        d = cost(x) - cost(v)
        if d <= toss:
            cur, hd = (t, x), w.hd
        if cost(x) < cost(best[1]):
            best, best_hd = (t, x), w.hd
        if x[0] == 0 and (full is None or x[2]["margin"] - 1.5 * x[2]["single"] > full[1][2]["margin"] - 1.5 * full[1][2]["single"]):
            full, full_hd = (t, x), w.hd
            if log:
                print("     ", round(time.process_time() - t0), "s complete, margin", x[2], flush=True)
            if x[2]["margin"] >= stop and not x[2]["single"]:
                break
        w.turn(hd)
        if n % 200 == 0 and rng.random() < 0.5:
            cur, hd = (full, full_hd) if full is not None and rng.random() < 0.4 else (best, best_hd)
            w.turn(hd)
    return {"steps": n, "best": best, "full": full, "notes": note, "hd": {"best": best_hd, "full": full_hd}}


def show(c, w, z, o):
    for tag in ("best", "full"):
        if z[tag]:
            s, v = z[tag]
            o[tag] = {"H_d": c.name[z["hd"][tag]], "missing": v[1], **v[2], "names": [c.name[i] for i in ones(s)]}
    sh = lambda q: q and {k: v for k, v in q.items() if k not in ("names", "U(1) left")}  # noqa: E731
    print("  steps", z["steps"], "| complete:", sh(o.get("full")), "| best:", sh(o["best"]), z["notes"], flush=True)


def classes(cache, chars, out, seconds, keys="", seed="0", first="0", many="6"):
    """Walks inside the sets left by a discrete symmetry (protected_f_characters.py)."""
    want = [k for k in keys.split(",") if k]
    rows = [r for r in map(json.loads, open(chars, encoding="utf8")) if not want or r["key"] in want]
    for c in zs.cache(cache, {r["key"] for r in rows}):
        at = {n: i for i, n in enumerate(c.name)}
        for r in rows:
            if r["key"] != c.key:
                continue
            for j, x in enumerate(r["list"][int(first) : int(first) + int(many)], int(first)):
                t0 = time.time()
                w = Walk(c, at[r["H_u"]], at[x["H_d"][0]], int(seed), [at[n] for n in x["names"]])
                s = fresh(w)
                o = {"key": c.key, "H_u": r["H_u"], "order": r["order"], "W": x["W"], "class": j, "on": x["on"], "eq": x["eq"], "seed": int(seed)}
                print({k: v for k, v in o.items()}, "no protected start" if s is None else "", flush=True)
                if s is None:
                    continue
                z = walk(w, s, float(seconds))
                if z is None:
                    continue
                show(c, w, z, o)
                o |= {"steps": z["steps"], "seconds": round(time.time() - t0)}
                with open(out, "a", encoding="utf8") as f:
                    f.write(json.dumps(o) + "\n")


def evolve(cache, starts, out, store, seconds, keys, rounds="1", seed="0", stop="2"):
    """Rounds of walks for each content, each one from a good complete set of the earlier ones (OUT) or from STARTS.  Products found are kept in the folder STORE."""
    prize = lambda x: x["margin"] - 1.5 * x.get("single", 0)  # noqa: E731
    for q in range(int(rounds)):
        for key in keys.split(","):
            c = next(zs.cache(cache, {key}))
            at = {n: i for i, n in enumerate(c.name)}
            pool = []
            for f in (starts, out):
                if Path(f).exists():
                    for r in map(json.loads, open(f, encoding="utf8")):
                        if r["key"] == key and "names" in r:
                            pool.append((-99, r["H_u"], r))
                        elif r["key"] == key and r.get("full"):
                            pool.append((prize(r["full"]), r["H_u"], r["full"]))
            pool.sort(key=lambda z: -z[0])
            rng = np.random.default_rng([int(seed), q])
            _, hu, r = pool[min(len(pool) - 1, int(rng.exponential(0.8)))]
            w = Walk(c, at[hu], at[r["H_d"]], int(rng.integers(1 << 30)))
            box = Path(store) / f"sup_{key}.pkl"
            if box.exists():
                w.sup = pickle.loads(box.read_bytes())
            a, temp = float(rng.choice([4.0, 6.0, 9.0])), float(rng.choice([0.6, 1.0, 1.6]))
            z = walk(w, bits(at[n] for n in r["names"]), float(seconds), a, temp, stop=int(stop))
            if z is None:
                continue
            o = {"key": key, "H_u": hu, "round": q, "seed": int(seed), "a": a, "temp": temp, "steps": z["steps"]}
            print(key, "round", q, "a", a, "temp", temp, "from", pool[0][0], end="")
            show(c, w, z, o)
            with open(out, "a", encoding="utf8") as f:
                f.write(json.dumps(o) + "\n")
            box.write_bytes(pickle.dumps({k: list(set(v))[:400] for k, v in w.sup.items()}))


def main(cache, starts, out, seconds, keys="", seed="0", a="5", stop="1"):
    rows = {}
    for s in map(json.loads, open(starts, encoding="utf8")):
        rows.setdefault(s["key"], []).append(s)
    want = [k for k in keys.split(",") if k] or list(rows)
    for c in zs.cache(cache, set(want)):
        t0 = time.time()
        at = {n: i for i, n in enumerate(c.name)}
        r = rows[c.key][int(seed) % len(rows[c.key])]
        if "full" in r or "best" in r:                       # a line written by an earlier walk
            r = {"H_u": r["H_u"], **(r.get("full") or r["best"])}
        w = Walk(c, at[r["H_u"]], at[r["H_d"]], int(seed))
        for tag, got in r.get("products", {}).items():       # products already known
            if tag in w.cells:
                for ids, p, _ in got:
                    w.sup.setdefault(tuple(sorted(at[x] for x in ids)), []).append(bits(at[x] for x in p))
        z = walk(w, bits(at[x] for x in r["names"]), float(seconds), float(a), stop=int(stop))
        if z is None:
            print(c.key, "start not admissible", flush=True)
            continue
        o = {"key": c.key, "seed": int(seed), "steps": z["steps"], "H_u": r["H_u"], "roots ok": w.complete, "seconds": round(time.time() - t0), "covectors": len(w.ys), "notes": z["notes"]}
        print(c.key, "roots", w.complete, end=" ")
        show(c, w, z, o)
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(o) + "\n")


if __name__ == "__main__":
    {"walk": main, "classes": classes, "evolve": evolve}[sys.argv[1]](*sys.argv[2:])
