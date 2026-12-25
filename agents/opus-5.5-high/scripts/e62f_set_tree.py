# ruff: noqa: E501
"""Complete tree: is there a set with no term of W switched on (A empty) and every matter condition? (task e62f-set)

Integers only for the selection rules; ranks are generic ranks (fixed random numbers for allowed entries) of the whole set of fields not yet switched off, which can only fall.
A branch is closed if   a term of W is fully on;   a wanted rank is out of reach;   (F) some field has exactly one possible term left and it is on;   (D) D = 0 is out of reach.
Conditions used: letters of WHAT:  M masses  Y Yukawas (any light Higgs pair)  m the light pair by zeros  F lone terms  G  count of F equations, full test at the leaves  D  D = 0 (Cartan)  1 one component of each multiplet
X  (instead of 1) several components of a multiplet may be on. Then a term of W only closes a branch if every other component monomial of the same multiplets has a field off: the
   coefficient of each hidden invariant is free, so by Bertini all invariants vanish at a solution with a common weight. The count G is not used, mu only with single components.
C  at the leaves: count of the F equations with the coefficients tied by the whole hidden group (e62f_set_full.Full.count)
O  (instead of F, G, C) F at every order: independent equations (off fields with a term, less the ties of the hidden roots) at most the fields that are on less the 14 broken charges;
   a leaf also needs all matter conditions with its own light Higgs pair, D = 0, and counts the equations that only start beyond the lists (e62f_set_deep.closed with a field off)
Z  no term of W with every field on at ANY order (integer programme for the fields already on; closed only with an explicit term)
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE WHAT SECONDS OUT.jsonl [AMP.pkl RULE.json: half turn, with Z]
"""

import itertools
import json
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from e62f_set_deep import Deep, closed
from e62f_set_full import Full
from e62f_set_rules import Half, guard, memory, minimal
from e62f_set_search import ONE, Problem
from scipy.optimize import linprog, nnls


class Tree:
    def __init__(self, p, what, seconds, extra=()):
        self.p, self.what, self.end = p, what, time.time() + seconds
        c, group = p.c, {}
        self.group = np.zeros(len(p.ex), int)
        for i, e in enumerate(p.ex.astype(int)):
            ids = tuple(c.comp[c.v[j]][0] for j in np.repeat(np.arange(p.n), e))
            self.group[i] = group.setdefault(tuple(sorted(ids)), len(group))
        self.multi = np.uint64(sum(1 << i for i in range(p.n) if p.same[i]))
        if "m" in what:
            z = [p.t["entries"].get(x, np.zeros(0, np.uint64)) for x in itertools.product(p.h1, p.l2)]
            self.mu = [y if len(y) else np.array([2**64 - 1], np.uint64) for y in z]
            self.mur = np.random.default_rng(5).normal(size=len(self.mu))
        self.full = Full(p, 1.0) if "C" in what else None
        self.nodes, self.sets, self.why = 0, [], {}
        self.rooms, self.checkpoint, self.next = {}, None, time.time() + 600
        self.tried, self.stack, self.part, self.deep, self.before = {}, None, 0.0, 0, 0
        self.bias = np.ones(p.n)  # order of the branches only
        self.seen, self.odd, self.programme, self.orders, self.unknown = {}, 0, 0, {}, []
        self.long, self.safe, self.half = np.zeros(0, np.uint64), np.zeros(0, np.uint64), Half(p.c, *extra) if extra else None
        self.all = np.uint64((1 << p.n) - 1)
        fam = lambda ids: np.concatenate([p.masks[p.start[i] : (p.start[i + 1] if i + 1 < len(p.start) else len(p.masks))] for i in ids])  # noqa: E731
        self.need = []
        for k, (sh, idx) in p.ent.items():
            z = idx.reshape(sh)
            if "M" in what and k in p.want:
                if sh == (1, 1) or p.want[k] < min(sh):
                    self.need.append((k, fam(idx)))
                else:  # full rank: an entry in every row or column
                    self.need += [(f"{k} row {i}", fam(z[i])) for i in range(sh[0]) if p.want[k] == sh[0]] + [(f"{k} column {i}", fam(z[:, i])) for i in range(sh[1]) if p.want[k] == sh[1]]
            if "Y" in what and k in p.stk:
                st = p.stk[k]
                ab = [p.ent[st[x]][1].reshape(p.ent[st[x]][0]) if st[x] else None for x in "AB"]
                both = lambda y, x, i: np.concatenate([fam(y.ravel()), *([fam(x[:, i])] if x is not None else [])])  # noqa: E731
                if st["rows"]:
                    self.need += [(f"{k} row {i}", both(z[i], ab[0], i)) for i in range(sh[0])]
                if st["columns"]:
                    self.need += [(f"{k} column {i}", both(z[:, i], ab[1], i)) for i in range(sh[1])]
        self.need = [(a, minimal(b[b != np.uint64(2**64 - 1)])) for a, b in self.need]
        self.rng = np.random.default_rng(1)
        self.vh, self.vl = self.rng.normal(size=len(p.h1)), self.rng.normal(size=len(p.l2))

    def usable(self, off):
        """Terms of W that must not be fully on."""
        ok = (self.p.wm & off) == 0
        if "X" in self.what:
            ok &= np.bincount(self.group[ok], minlength=len(self.group))[self.group] == 1
        return np.concatenate([self.p.wm[ok], self.long[(self.long & off) == 0]])

    def ranks(self, u):
        """First wanted rank that the fields u cannot reach, or None."""
        p, m = self.p, self.p.entries(u)
        rk = lambda a: int(np.linalg.matrix_rank(a, tol=1e-9)) if a.any() else 0  # noqa: E731
        if "M" in self.what:
            for k, w in p.want.items():
                if rk(m[k]) < w:
                    return k
            if rk(m["HL"]) < p.hwant:
                return "HL"
        if "Y" in self.what:
            for k, v, name in (("up", self.vh, "up"), ("down", self.vl, "down"), ("lep", self.vl, "lepton")):
                if rk(p.stack(m, k, v)) < p.stk[k]["want"]:
                    return name
        return None

    def close(self, name):
        self.why[name] = self.why.get(name, 0) + 1

    def node(self, on, off):
        """Propagate; None if closed."""
        p = self.p
        while True:
            old = on, off
            z = self.usable(off) & ~on
            if (z == 0).any():
                return self.close("W")
            for b in z[np.bitwise_count(z) == 1]:
                off |= b
            if "1" in self.what:
                for i in np.flatnonzero(p.bits(on)):
                    off |= p.same[i]
            if on & off:
                return self.close("W")
            u = self.all & ~off
            for name, f in self.need:
                g = f[(f & off) == 0]
                if not len(g):
                    return self.close(name)
                on |= np.bitwise_and.reduce(g)
            if "F" in self.what:
                r = p.bm[(p.bm & off) == 0]
                zz = p.bz[(p.bm & off) == 0]
                cnt = np.bincount(zz, minlength=p.n)
                lone = cnt[zz] == 1
                dead = lone & ((r & ~on) == 0)
                if dead.any():
                    return self.close("lone F")
                last = r[lone] & ~on
                for b in last[np.bitwise_count(last) == 1]:
                    off |= b
            if on & off:
                return self.close("clash")
            if (on, off) == old:
                break
        r = self.ranks(u)
        if r:
            return self.close(r)
        if "m" in self.what:
            s = on & ~self.multi if "X" in self.what else on
            m = (self.mur * [((z & ~s) == 0).any() for z in self.mu]).reshape(len(p.h1), len(p.l2))
            if m.any() and np.linalg.matrix_rank(m, tol=1e-9) > p.hwant:
                return self.close("mu")
            if "Y" in self.what and not self.pair(m != 0, u):
                return self.close("light Higgs pair")
        if "G" in self.what and (n := self.many(on, off, u)):
            return self.close(n)
        if "D" in self.what:
            a = p.a[:, p.bits(u)]
            if nnls(a, p.b)[1] > 1e-7:
                return self.close("D")
        if "O" in self.what:
            sure = ((p.bm & ~on) == 0) & ((off >> p.bz.astype(np.uint64)) & ONE).astype(bool)
            zs = set(p.bz[sure].tolist())
            k = np.flatnonzero((p.bm & off) == 0)
            cnt = np.bincount(p.bz[k], minlength=p.n)
            for i in np.flatnonzero(sure):
                if cnt[p.bz[i]] == 1 and not self.room(u, p.ex[p.bt[i]], p.bz[i]).any():
                    return self.close("lone F at every order")
            if len(zs) > int(np.bitwise_count(u)) - p.full and len(zs) - p.ties(p.bits(u), zs) > int(np.bitwise_count(u)) - p.full:
                return self.close("too many F at every order")
        if "Z" in self.what and on and self.ever(on):
            return self.close("W at some order")
        return on, off

    def ever(self, on, hard=False):
        """True: an explicit term of W, of any order, is made only of the fields `on`. False: proof that there is none. None: neither."""
        p, c = self.p, self.p.c
        if ((self.long & ~on) == 0).any():
            return True
        if ((on & ~self.safe) == 0).any():
            return False
        if int(on) in self.seen and not hard:
            return None
        b = p.bits(on)
        q = p.a[:, b].T
        r = linprog(np.zeros(q.shape[1]), A_ub=-q, b_ub=-np.ones(len(q)), bounds=[(None, None)] * q.shape[1])
        if r.status == 0:  # covector positive on all charges: no neutral monomial at all; it covers more fields
            self.safe = np.append(self.safe, np.uint64(sum(1 << int(i) for i in np.flatnonzero(r.x @ p.a > 1e-6))))
            return False
        f = [c.v[i] for i in np.flatnonzero(b)]
        if closed(c, self.half, f, p.a[:, b]):
            self.safe = np.append(self.safe, on)
            self.programme += 1
            return False
        lost = [f for f, z in self.tried.items() if not isinstance(z, tuple) and all(b[c.of[j]] for j in f)]
        if lost and not hard and self.rng.random() > 0.15:  # known open set without an explicit product: most times nothing more is tried
            self.odd += 1
            return None
        for i in self.rng.permutation(np.flatnonzero(b)):  # a smallest set that is still open: its products are few
            b[i] = False
            if not b.any() or closed(c, self.half, [c.v[k] for k in np.flatnonzero(b)], p.a[:, b]):
                b[i] = True
        f = [c.v[i] for i in np.flatnonzero(b)]
        if tuple(f) not in self.tried:
            self.tried[tuple(f)] = Deep(c, f, self.half).term()
        z = self.tried[tuple(f)]
        if isinstance(z, tuple):
            self.long = np.append(self.long, np.uint64(sum(1 << c.of[p.pos(x)] for x in z[1])))
            self.orders[z[0]] = self.orders.get(z[0], 0) + 1
            return True
        self.odd += 1
        self.seen[int(on)] = z
        return None
    def pair(self, sure, u):
        """Can some light Higgs pair still give the top and three Yukawa matrices of rank 3 with the fields u?

        The n x n block H L has rank n - 1 by zeros only with a block of zeros of r rows and c columns, r + c = n + 1 (Koenig); for n = 3: a row, a column or 2 x 2. The light H_u then lies in the rows
        of the block and the light H_d in its columns. SURE: entries that are on for certain. Generic vectors on those rows and columns bound the ranks from above."""
        p = self.p
        m, n = p.entries(u), len(p.h1)
        if n != len(p.l2) or p.hwant != n - 1:  # not a square block with one light pair: no bound from here
            return True
        rk = lambda a: int(np.linalg.matrix_rank(a, tol=1e-9)) if a.any() else 0  # noqa: E731
        every = range(n)
        blocks = [(r, c) for k in range(1, n + 1) for r in itertools.combinations(every, k) for c in itertools.combinations(every, n + 1 - k)]
        for r, c in blocks:
            if sure[np.ix_(r, c)].any() or not set(r) & set(p.cubic):
                continue
            vh, vl = np.zeros(n), np.zeros(n)
            vh[list(r)], vl[list(c)] = self.vh[list(r)], self.vl[list(c)]
            if all(rk(p.stack(m, k, v)) >= p.stk[k]["want"] for k, v in (("up", vh), ("down", vl), ("lep", vl))):
                return True
        return False

    def lasts(self, on):
        """Reason why the set ON does not survive at every order, or None."""
        p, b = self.p, self.p.bits(on)
        if m := p.matter(on, b):
            return "leaf " + min(m)
        r, low = p.flat(b)
        # D = 0 at a leaf: the cone test and all charges broken. Both hold in a complex frame of the hidden group too (rotation-conjecture, section 5); the older
        # third test, that every field of the set can be strictly on, does not, and is only used with ALLORDERS_SUPPORT=1.
        if r > 1e-7 or low or os.environ.get("ALLORDERS_SUPPORT") == "1" and len(p.support(b)) < b.sum():
            return "leaf D"
        for _ in range(8):
            if (w := self.ever(on, True)) is not None:
                break
        if w:
            return "leaf W on"
        undecided = w is None  # neither a term of W nor a proof that there is none: the other tests may still close the leaf
        zs = set(self.equations(on))
        k = np.flatnonzero(((p.bm & ~on) == 0) & ~b[p.bz])
        v = []
        for z in np.unique(p.bz[k]):  # directions that the terms of this equation, of any order, can span
            t = self.room(on, p.ex[p.bt[k[p.bz[k] == z][0]]], z)
            if not t.any():
                return "leaf lone F at every order"
            q = p.a[:, t]
            _, s, vh = np.linalg.svd(q)
            null = vh[int((s > 1e-8 * s[0]).sum()) :]
            y = np.zeros(p.n)
            y[t] = self.rng.normal(size=len(null)) @ null
            v.append(y)
        if v and np.linalg.matrix_rank(np.array(v), tol=1e-8) < len(v) - p.ties(b, set(p.bz[k].tolist())):
            return "leaf dependent F at every order"
        if len(zs) - p.ties(b, zs) > b.sum() - p.full:
            return "leaf too many F at every order"
        return "leaf W undecided" if undecided else None

    def room(self, u, e, z):
        """Fields of u that occur in a real x >= 0 with the charges of the term e of the equation of z and x != e: none if that term is alone at every order."""
        p, key = self.p, (int(u), int(z), e.tobytes())
        if key not in self.rooms:
            b = np.flatnonzero(p.bits(u))
            e = e.copy()
            e[z] -= 1
            n, q = len(b), p.a[:, b]
            # x = e + d, q d = 0, d >= -e: the largest support of d
            r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=e[b], A_eq=np.hstack([q, np.zeros_like(q)]), b_eq=np.zeros(len(q)),
                        bounds=[(-w, None) for w in e[b]] + [(0, 0 if w else 1) for w in e[b]])  # fmt: skip
            t = np.zeros(p.n, bool)
            if r.status == 0:
                new = (e[b] == 0) & (r.x[n:] > 1e-7)
                old = e[b] > 0
                if new.any() or np.linalg.matrix_rank(q[:, old], tol=1e-8) < old.sum():
                    t[b] = new | old
            else:
                t[b] = True
            if len(self.rooms) > 20000:
                self.rooms.clear()
            self.rooms[key] = t
        return self.rooms[key]

    def equations(self, on):
        """Off fields whose F has a term at some order."""
        p, c, b = self.p, self.p.c, self.p.bits(on)
        zs = np.unique(p.bz[((p.bm & ~on) == 0) & ~b[p.bz]]).tolist()
        f = [c.v[i] for i in np.flatnonzero(b)]
        for i in np.flatnonzero(~b):
            if i not in zs and not closed(c, self.half, f, np.c_[p.a[:, b], p.a[:, i]], c.v[i]):
                zs.append(int(i))
        return zs

    def many(self, on, off, u):
        """Equations of fields that are surely off and surely have a term, against the directions that all terms still possible could give."""
        p = self.p
        ok = (p.bm & off) == 0
        sure = ok & ((p.bm & ~on) == 0) & ((off >> p.bz.astype(np.uint64)) & ONE).astype(bool)
        zs = np.unique(p.bz[sure])
        if len(zs) < 6:
            return None
        ub, v = p.bits(u), []
        for z in zs:
            k = np.flatnonzero(ok & (p.bz == z))
            e = p.ex[p.bt[k]][:, ub]
            v.append(p.rnd[k[1:]] @ (e[1:] - e[0]) if len(k) > 1 else np.zeros(e.shape[1]))
        return "too many F" if np.linalg.matrix_rank(np.array(v), tol=1e-9) < len(zs) - p.ties(ub, set(zs.tolist())) else None

    def pairs(self, on, off):
        """Equations with one term on and more to come: they need another one."""
        p = self.p
        ok = (p.bm & off) == 0
        full = ok & ((p.bm & ~on) == 0)
        n = np.bincount(p.bz[full], minlength=p.n)
        return [("second term", p.bm[ok & ~full & (p.bz == z)]) for z in np.flatnonzero(n == 1)]

    def run(self):
        """True if the tree is finished without a set, False if a set is found, None if time is over."""
        p, stack = self.p, self.stack or [(np.uint64(0), np.uint64(0), 0)]
        self.stack = stack
        while stack:
            if time.time() > self.end:
                return None
            if self.checkpoint and time.time() > self.next:
                self.checkpoint()
                self.next = time.time() + 600
                if len(self.seen) > 60000:
                    self.seen.clear()
            self.nodes += 1
            *z, deep = stack.pop()
            self.deep = max(self.deep, deep)
            z = self.node(*z)
            if z is None:
                self.part += 2.0**-deep
                continue
            on, off = z
            free = self.all & ~off & ~on
            todo = None
            for name, f in self.need + (self.pairs(on, off) if "F" in self.what else []):
                g = f[(f & off) == 0] & ~on
                if (g == 0).any():
                    continue
                s = len(g) + 3 * int(np.bitwise_count(g).min())
                if todo is None or s < todo[0]:
                    todo = s, name, g
            if todo is None:
                if "O" in self.what:
                    if (why := self.lasts(on)) is None:
                        self.sets.append(on)
                        return False
                    if not free:
                        if why == "leaf W undecided":
                            self.unknown.append(on)
                        self.close(why)
                        self.part += 2.0**-deep
                        continue
                r = self.ranks(on)
                if "O" not in self.what and (r is None and "F" not in self.what or not free):
                    if "G" not in self.what:
                        self.sets.append(on)
                        return False
                    c = p.cost(on)
                    if c[0] < 1e-9:
                        if "C" in self.what:
                            need, have = self.full.count(p.bits(on), self.rng)
                            if need > have:
                                self.close("leaf F with the whole group")
                                continue
                        if "Z" in self.what and self.ever(on) is None:
                            self.unknown.append(on)
                            self.close("leaf undecided")
                            continue
                        self.sets.append(on)
                        return False
                    for k in (*c[1], *(("A",) if c[2][0] else ()), *(("lone F",) if c[2][1] else ()), *(("too many F",) if c[2][2] else ()), *(("D",) if c[3] or c[4] else ())):
                        self.close("leaf " + k)
                    continue
                z = self.usable(off) & ~on
                g = z if len(z) else np.array([free])
            else:
                g = todo[2]
            g = g[np.bitwise_count(g) == np.bitwise_count(g).min()]
            cnt = [(int(((g >> np.uint64(i)) & ONE).sum()) * self.bias[i], i) for i in range(self.p.n) if free >> np.uint64(i) & ONE]
            b = ONE << np.uint64(max(cnt)[1])
            stack += [(on, off | b, deep + 1), (on | b, off, deep + 1)]
        return True


def main(labels, terms, char, deg, what, seconds, out, *extra):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    t = Tree(p, what, float(seconds), extra)
    t0, state = time.time(), Path(out + f".{char}.{deg}.{what}.state")
    keys = ("stack", "part", "deep", "nodes", "why", "long", "safe", "seen", "tried", "orders", "odd", "programme", "unknown", "before")
    if state.exists():  # go on with a tree that ran out of time
        t.__dict__.update(pickle.loads(state.read_bytes()))

    def save():
        tmp = state.with_suffix(".tmp")
        tmp.write_bytes(pickle.dumps({k: getattr(t, k) for k in keys} | {"before": t.before + round(time.time() - t0)}))
        tmp.replace(state)
        print("saved: nodes", t.nodes, "part closed", t.part, "deepest", t.deep, f"{memory():.0f} MB", flush=True)

    t.checkpoint = save
    res = {True: "impossible", False: "found", None: "time"}[t.run()]
    if res == "time":
        save()
    t.before += round(time.time() - t0)
    r = {"char": int(char), "deg": int(deg), "what": what, "result": res, "nodes": t.nodes, "deepest": t.deep, "part of the tree closed (weight 2^-depth)": t.part, "seconds with earlier runs": t.before, "terms of any order used": len(t.long), "their orders": dict(sorted(t.orders.items())), "covector or programme proofs": len(t.safe), "of them by congruences": t.programme, "without answer": t.odd, "smallest open sets without a product": [[p.c.name[j] for j in f] for f, z in t.tried.items() if not isinstance(z, tuple)][:30], "undecided leaves": [[p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(x))] for x in t.unknown[:20]], "seconds": round(time.time() - t0), "closed by": t.why, "orders": p.t.get("orders"),
         "set": [p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(t.sets[0]))] if t.sets else None}  # fmt: skip
    if t.sets:
        r["cost of the set"] = str(p.cost(t.sets[0]))
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r) + "\n")
    print(json.dumps(r), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
