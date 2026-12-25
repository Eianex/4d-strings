# ruff: noqa: E501
"""Complete tree: is there a set with no term of W switched on (A empty) and every matter condition? (task e62f-set)

Integers only for the selection rules; ranks are generic ranks (fixed random numbers for allowed entries) of the whole set of fields not yet switched off, which can only fall.
A branch is closed if   a term of W is fully on;   a wanted rank is out of reach;   (F) some field has exactly one possible term left and it is on;   (D) D = 0 is out of reach.
Conditions used: letters of WHAT:  M masses  Y Yukawas (any light Higgs pair)  m the light pair by zeros  F lone terms  G  count of F equations, full test at the leaves  D  D = 0 (Cartan)  1 one component of each multiplet
X  (instead of 1) several components of a multiplet may be on. Then a term of W only closes a branch if every other component monomial of the same multiplets has a field off: the
   coefficient of each hidden invariant is free, so by Bertini all invariants vanish at a solution with a common weight. The count G is not used, mu only with single components.
C  at the leaves: count of the F equations with the coefficients tied by the whole hidden group (e62f_set_full.Full.count)
Z  no term of W with every field on at ANY order (integer programme for the fields already on; closed only with an explicit term)
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE WHAT SECONDS OUT.jsonl
"""

import itertools
import json
import sys
import time

import numpy as np
from e62f_set_deep import Deep
from e62f_set_full import Full
from e62f_set_rules import guard, memory, minimal
from e62f_set_search import ONE, Problem
from scipy.optimize import nnls


class Tree:
    def __init__(self, p, what, seconds):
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
        self.bias = np.ones(p.n)  # order of the branches only
        self.seen, self.high, self.odd = {}, [], 0
        self.all = np.uint64((1 << p.n) - 1)
        fam = lambda ids: np.concatenate([p.masks[p.start[i] : (p.start[i + 1] if i + 1 < len(p.start) else len(p.masks))] for i in ids])  # noqa: E731
        self.need = []
        for k, (sh, idx) in p.ent.items():
            z = idx.reshape(sh)
            if "M" in what and k in ("e1", "L0", "Q"):
                self.need.append((k, fam(idx)))
            if "M" in what and k in ("d1", "d0"):
                self.need += [(f"{k} row {i}", fam(z[i])) for i in range(sh[0])] + [(f"{k} column {i}", fam(z[:, i])) for i in range(sh[1])]
            if "Y" in what and k in ("up", "down"):
                self.need += [(f"{k} row {i}", fam(z[i].ravel())) for i in range(3)] + [(f"{k} column {i}", fam(z[:, i].ravel())) for i in range(3)]
            if "Y" in what and k == "lep":
                self.need += [(f"e column {i}", np.concatenate([fam(z[:, i].ravel()), fam(p.ent["e0"][1].reshape(p.ent["e0"][0])[:, i])])) for i in range(sh[1])]
        self.need = [(a, minimal(b[b != np.uint64(2**64 - 1)])) for a, b in self.need]
        self.rng = np.random.default_rng(1)
        self.vh, self.vl = self.rng.normal(size=3), self.rng.normal(size=3)

    def usable(self, off):
        """Terms of W that must not be fully on."""
        ok = (self.p.wm & off) == 0
        if "X" in self.what:
            ok &= np.bincount(self.group[ok], minlength=len(self.group))[self.group] == 1
        return self.p.wm[ok]

    def ranks(self, u):
        """First wanted rank that the fields u cannot reach, or None."""
        p, m = self.p, self.p.entries(u)
        rk = lambda a: int(np.linalg.matrix_rank(a, tol=1e-9)) if a.any() else 0  # noqa: E731
        if "M" in self.what:
            for k, w in p.want.items():
                if rk(m[k]) < w:
                    return k
            if rk(m["HL"]) < 2:
                return "HL"
        if "Y" in self.what:
            if rk(m["up"] @ self.vh) < 3:
                return "up"
            if rk(m["down"] @ self.vl) < 3:
                return "down"
            if rk(np.vstack([m["lep"] @ self.vl, m["e0"]])) < 4:
                return "lepton"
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
            if m.any() and np.linalg.matrix_rank(m, tol=1e-9) == 3:
                return self.close("mu")
        if "G" in self.what and (n := self.many(on, off, u)):
            return self.close(n)
        if "D" in self.what:
            a = p.a[:, p.bits(u)]
            if nnls(a, p.b)[1] > 1e-7:
                return self.close("D")
        if "Z" in self.what and self.ever(on):
            return self.close("W at some order")
        return on, off

    def ever(self, on):
        """Is some term of W, of any order, made only of the fields `on`?"""
        if int(on) not in self.seen:
            if any((k & int(on)) == k for k in self.high):
                self.seen[int(on)] = True
            else:
                c = self.p.c
                z = Deep(c, [c.v[i] for i in np.flatnonzero(self.p.bits(on))]).least((), seconds=30) if on else None
                self.odd += isinstance(z, str)
                self.seen[int(on)] = isinstance(z, tuple)
                if isinstance(z, tuple):  # a proof: an explicit term
                    self.high.append(sum(1 << c.of[self.p.pos(x)] for x in z[1]))
        return self.seen[int(on)]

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
        p, stack = self.p, [(np.uint64(0), np.uint64(0))]
        while stack:
            if time.time() > self.end:
                return None
            self.nodes += 1
            z = self.node(*stack.pop())
            if z is None:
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
                r = self.ranks(on)
                if r is None and "F" not in self.what or not free:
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
            stack += [(on, off | b), (on | b, off)]
        return True


def main(labels, terms, char, deg, what, seconds, out):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    t = Tree(p, what, float(seconds))
    t0 = time.time()
    res = {True: "impossible", False: "found", None: "time"}[t.run()]
    r = {"char": int(char), "deg": int(deg), "what": what, "result": res, "nodes": t.nodes, "terms of higher order used": len(t.high), "programmes without answer": t.odd, "seconds": round(time.time() - t0), "closed by": t.why, "orders": p.t.get("orders"),
         "set": [p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(t.sets[0]))] if t.sets else None}  # fmt: skip
    if t.sets:
        r["cost of the set"] = str(p.cost(t.sets[0]))
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r) + "\n")
    print(json.dumps(r), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
