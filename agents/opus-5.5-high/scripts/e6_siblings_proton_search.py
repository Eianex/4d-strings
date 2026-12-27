"""Exact search of vacua with a stable proton in the supersymmetric siblings of S5c, no symmetry
assumed.

`Monomials`  minimal supports of all the monomials of up to 10 vevs that complete a product, with
             the rules of e6_s5_vacua.monomials (meet in the middle, every vector in one table).
`Search`     sets A of vevs with: D = 0 with all of A on and only hypercharge left; no monomial of W
             up to order 12; F equations up to order 6 with a generic solution; every exotic pair
             with a mass at order <= 5; a top of one family at order <= top; with higgs, one light
             pair H L (no other mass term up to order 10). The proton, for the light fields:
               route B  no u d d up to order cap;
               route L  no Q d L', L' L' e, L' H_u up to order cap for a light space of three L';
               route N  not asked.
             Light fields: the null space of a generic matrix k x (k + 3) of rank k lies in the
             columns S of a block of zeros R x S with R + S = k + 3 (Koenig). Any such block does,
             so R and S are unknowns too.
             Every condition is a clause of a SAT problem (z3), added when a candidate breaks it. A
             clause is only added when it holds for every solution, so "infeasible" is exhaustive.
`judge`      masses, Yukawas and proton operators of one set, all orders, random coefficients.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE \\
     DIR OUT.json SECONDS '{"route": "N", ...}' [--tuned|--union] k,i,j ...
--union: the top may come from any doublet of any torus and the masses of H L are not asked, so
"infeasible" holds on every torus with one tuned doublet. --tuned: one search for each torus.
"""

import json
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

import e6_model_s5 as s5
import e6_s5_vacua as sv
import e6_siblings_screen as scr
import e6_siblings_top as top
import numpy as np
import z3
from e6_siblings_proton import Flat
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def minimal(masks):
    """Minimal elements of a set of 64-bit masks."""
    masks, out = np.unique(np.array(masks, np.uint64)), []
    masks = masks[np.argsort(np.bitwise_count(masks), kind="stable")]
    while len(masks):
        out.append(int(masks[0]))
        masks = masks[(masks & masks[0]) != masks[0]]
    return out


class Monomials:
    def __init__(self, fields, on, size=5):
        self.f, self.on = fields, list(on)
        self.n = n = len(self.on)
        assert n <= 64
        v = np.array([s5.Rules.vector(fields[i]) for i in self.on], np.int16)
        self.h = np.random.default_rng(0).integers(1, 2**40, 14) | 1
        kind = np.array([{1: 1, 2: 2, 4: 2, 3: 4}.get(fields[i].a, 0) for i in self.on], np.int8)
        self.tup = {}
        for k in range(size + 1):
            t = np.array(list(combinations_with_replacement(range(n), k)), np.int8).reshape(
                -1 if k else 1, k)
            s, m = np.zeros((len(t), 23), np.int16), np.zeros(len(t), np.uint64)
            kinds = np.zeros(len(t), np.int8)
            for j in range(k):
                s += v[t[:, j]]
                m |= np.uint64(1) << t[:, j].astype(np.uint64)
                kinds |= kind[t[:, j]]
            h = s[:, :14].astype(np.int64) @ self.h
            o = np.argsort(h, kind="stable")
            self.tup[k] = s[o], h[o], m[o], kinds[o]

    def __call__(self, off, kmax):
        base = np.sum([np.zeros(23)] + [s5.Rules.vector(x) for x in off], 0).astype(np.int64)
        kinds, out = 0, []
        for x in off:
            kinds |= {1: 1, 2: 2, 4: 2, 3: 4}.get(x.a, 0)
        if len(off) <= 3:                                          # exact cubic terms
            out = [sum(1 << self.on.index(i) for i in set(t))
                   for t in sv.monomials(self.f, tuple(self.on), off, 3 - len(off))]
        shift, base = int(base[:14] @ self.h), base.astype(np.int16)
        for tot in range(max(0, 4 - len(off)), kmax + 1):
            a, b = self.tup[tot // 2], self.tup[tot - tot // 2]
            lo = np.searchsorted(b[1], -shift - a[1], "left")
            c = np.searchsorted(b[1], -shift - a[1], "right") - lo
            i = np.flatnonzero(c)
            for blk in np.array_split(i, int(c.sum() // 10**6) + 1):
                if not len(blk):
                    continue
                ia = np.repeat(blk, c[blk])
                ib = np.repeat(lo[blk] - np.cumsum(c[blk]) + c[blk], c[blk]) + np.arange(len(ia))
                s = a[0][ia] + b[0][ib] + base
                s1, s2 = -6 - s[:, 14], -6 - s[:, 15]
                ok = (~s[:, :14].any(1) & (s1 >= 0) & (s2 >= 0) & (s1 % 6 == 0) & (s2 % 6 == 0)
                      & ~((s[:, 16:] - np.array([0, 0, 0, 0, 0, 1, 1])) % sv.R6MOD).any(1))
                k = a[3][ia] | b[3][ib] | kinds
                ok &= ((k & 1) > 0) | ((k & 6) == 6)
                out += np.unique(a[2][ia[ok]] | b[2][ib[ok]]).tolist()
            out = minimal(out)
        return [frozenset(self.on[j] for j in range(self.n) if x >> j & 1) for x in minimal(out)]


class Search:
    def __init__(self, model, on=None, route="N", higgs=True, top=1, cap=8, wcap=12, mcap=10,
                 heavy=5, sources=True, lowers=None):
        """on: neutral fields allowed. sources = False: no F equation at all (up to order 8).
        lowers: doublets for the top when H L is not asked (higgs = None)."""
        self.m, self.on, m, g = model, sorted(range(len(model.n)) if on is None else on), model.m, \
            s5.matter(model.p)[0]
        self.o, self.flat, self.heavy = sv.Oracle(model), Flat(model.q, model.p.T), heavy
        self.higgs, self.sources = higgs, sources
        big = len(self.on) > 50
        self.mono = Monomials(model.n, self.on, 4 if big else 5)
        hu, dd, eb = m["H"], m.get("D", []), m.get("eb", [])
        lep, d = model.flip["H", "L"], model.flip["D", "d"]
        e = model.flip.get(("eb", "e"), m["e"])
        for x, y in ((lep, g["Q d L"][2]), (d, g["Q d L"][1]), (e, g["L e L"][1])):
            assert [t.key for t in x] == [t.key for t in y]
        w = np.round(np.array(model.p.rule[3]) * 6)
        up = [next(y for y in g["L e L"][0] if (y.a, y.r, y.d) == (x.a, x.r, x.d)
                   and np.allclose(np.array(y.q) - x.q, w)) for x in lep]
        self.sat, self.var, self.made, self.terms, self.cuts = z3.Solver(), [], {}, {}, set()
        self.x = {i: self.new() for i in self.on}
        self.pairs = [(dd, d), (eb, e)] + [(m[a], model.flip[a, b]) for a, b in (
            ("Qb", "Q"), ("ub", "u"), ("X", "Xb")) if a in m]

        def block(rows, cols, total):
            r, c = [self.new() for _ in rows], [self.new() for _ in cols]
            self.sat.add(z3.AtLeast(*(self.var[v] for v in r + c), total))
            return r, c
        rd, sd = block(dd, d, len(dd) + 3)
        zero, self.blocks = [(dd, d, rd, sd, heavy)], {"light d": sd}
        self.hl = (hu, lep) if higgs is not None else None
        if higgs:
            rh, sh = block(hu, lep, len(hu) + 4)
            zero.append((hu, lep, rh, sh, mcap))
            self.blocks |= {"light H": rh, "light L": sh}
        if route == "L":
            rl, sl = block(hu if higgs is not None else [], lep,
                           len(hu) + 3 if higgs is not None else 3)
            re, se = block(eb, e, len(eb) + 3)
            zero += [(hu if higgs is not None else [], lep, rl, sl, heavy), (eb, e, re, se, heavy)]
            self.blocks |= {"L'": sl, "light e": se}
        # (product, binaries, order): no monomial up to this order when the binaries are on
        ban = [((), (), wcap)] + [((x, y), (r[i], c[j]), k) for a, b, r, c, k in zero
                                  for i, x in enumerate(a) for j, y in enumerate(b)]
        if not sources:
            ban += [((x,), (), 8) for x in model.n]
        if route == "B":
            u, d1, d2 = g["u d d"]
            ban += [((a, d1[i], d2[j]), (sd[i], sd[j]), cap) for a in u
                    for i, j in permutations(range(len(d)), 2)]
        elif route == "L":
            ban += [((q, y, z), (sd[i], sl[j]), cap) for q in m["Q"] for i, y in enumerate(d)
                    for j, z in enumerate(lep)]
            ban += [((x, y, z), (sl[i], sl[j], se[k]), cap) for i, x in enumerate(up)
                    for j, z in enumerate(lep) if i != j for k, y in enumerate(e)]
        self.ban = ban
        for off, b, k in ban:
            for t in self.mono(off, min(k, 6 if off else 8 if big else 10)):
                self.cut(t, b)
        self.poly = {}
        if sources:
            self.equations()
        for a, b in self.pairs + ([self.hl] if higgs is False else []):
            for x in a:
                self.some([(x, y) for y in b])
        self.tops = self.top_terms(m, lowers or model.lower, top, rh if higgs else None)

    # ---------------------------------------------------------------- clauses

    def new(self):
        self.var.append(z3.Bool(f"v{len(self.var)}"))
        return len(self.var) - 1

    def clause(self, yes, no=()):
        self.sat.add(z3.Or(*(self.var[i] for i in yes), *(z3.Not(self.var[i]) for i in no)))

    def cut(self, t, b=()):
        """Not all the vevs of t and the binaries b."""
        if (t, b) not in self.cuts:
            self.cuts.add((t, b))
            self.clause((), [*(self.x[i] for i in t), *b])

    def present(self, t):
        if t not in self.made:
            v = self.made[t] = self.new()
            for i in t:
                self.clause([self.x[i]], [v])
        return self.made[t]

    def supports(self, off):
        key = tuple(id(x) for x in off)
        if key not in self.terms:
            self.terms[key] = self.mono(off, self.heavy)
        return self.terms[key]

    def some(self, offs):
        self.clause({self.present(t) for off in offs for t in self.supports(off)})

    def equations(self):
        """Necessary conditions on the F equations: as many as vevs - rank at most, and none with a
        single monomial."""
        for i, x in enumerate(self.m.n):
            ts = sorted(sv.monomials(self.m.n, tuple(self.on), (x,), 6))
            if ts:
                self.poly[i] = np.array([np.bincount(t, minlength=len(self.m.n)) for t in ts])
        ev = []
        for e in self.poly.values():
            sup = Counter(frozenset(np.flatnonzero(r).tolist()) for r in e)
            ev.append(self.new())
            for t, k in sup.items():
                self.clause([ev[-1]], [self.x[i] for i in t])
                if k == 1:
                    self.clause([self.present(z) for z in sup if z != t], [self.x[i] for i in t])
        self.sat.add(z3.AtLeast(*(self.var[v] for v in self.x.values()),
                                *(z3.Not(self.var[v]) for v in ev), self.m.need + len(ev)))

    def top_terms(self, m, lowers, order, rows):
        out = []
        for h, low in enumerate(lowers):
            at, use = defaultdict(set), None
            for (i, q), (j, u) in product(enumerate(m["Q"]), enumerate(m["u"])):
                for t in sv.monomials(self.m.n, tuple(self.on), (q, u, low), order):
                    at[frozenset(t)].add((i, j))
            one = {t: len({i for i, _ in z}) == 1 or len({j for _, j in z}) == 1
                   for t, z in at.items()}
            two = sv.least(t for t, z in one.items() if not z)
            for t in sv.least(t for t, z in one.items() if z):
                if any(z <= t for z in two):
                    continue
                if use is None:                                    # doublet h carries the top
                    use = self.new()
                    for z in two:
                        self.cut(z, (use,))
                    if rows:
                        self.clause([rows[h]], [use])
                v = self.new()
                for k in (use, *(self.x[i] for i in t)):
                    self.clause([k], [v])
                out.append((v, h, t, sorted(at[t])))
        self.clause([v for v, *_ in out])
        return out

    # ---------------------------------------------------------------- tests of one candidate

    def dflat(self, a):
        lam = self.flat.certificate(sorted(a)) if a else np.ones(self.flat.r)
        if lam is None:
            return True
        neg = [i for i in self.on if self.flat.q[i] @ lam < -1e-7]
        for _ in range(3):                                         # minimal clauses
            left, k = [neg[i] for i in self.rng.permutation(len(neg))], 0
            while k < len(left):
                rest = left[:k] + left[k + 1:]
                lam = self.flat.certificate([i for i in self.on if i not in rest])
                if lam is None:
                    k += 1
                else:
                    left = [i for i in rest if self.flat.q[i] @ lam < -1e-7]
                    k = min(k, len(left)) if set(rest[:k]) <= set(left) else 0
            self.clause([self.x[i] for i in left])
        return False

    def find(self, off, a, cap):
        """Support of a monomial of at most cap vevs of a that completes ``off``, or None."""
        if off and len(off) <= 3:
            for t in self.o.cubic(list(off), a):
                return frozenset(t)
        elif not off:
            for i, j in combinations_with_replacement(sorted(a), 2):
                for t in self.o.cubic([self.m.n[i], self.m.n[j]], a):
                    return frozenset({i, j, *t})
        r, a = self.o.r, sorted(a)
        n, k, t = len(a), len(r.MOD), np.zeros(r.a.shape[0])
        t[14] = t[15] = -6
        t[-2:] = 1, 4
        for x in off:
            t = t - r.vector(x)
        have = [any(x.a in s for x in off) for s in ((1,), (2, 4), (3,))]
        even, best = [i for i in (1, 2) if not have[i]], None
        for need in [[]] if have[0] or not even else [[0], even]:
            rows = [np.c_[r.a[:, a], r.a[:, len(self.m.n):]],
                    np.r_[np.ones(n), np.zeros(k + 2), 1.][None],
                    np.r_[np.ones(n), np.zeros(k + 3)][None]]
            rows += [np.r_[r.kinds[a, i], np.zeros(k + 3)][None] for i in need]
            one = np.ones(len(need))
            z = milp(np.r_[np.ones(n), np.zeros(k + 3)], integrality=np.ones(n + k + 3),
                     constraints=LinearConstraint(np.vstack(rows), np.r_[
                         t, max(0, 3 - len(off)), 0, one], np.r_[t, np.inf, cap, one * np.inf]),
                     bounds=Bounds(np.r_[np.zeros(n + 2), np.full(k, -999), 0], np.r_[
                         np.full(n, cap), 999, 999, np.full(k, 999), 1]), options={"time_limit": 5})
            self.late += z.status == 1                             # no cut: still exhaustive
            if z.x is not None and (best is None or round(z.fun) < best.sum()):
                best = np.round(z.x[:n])
        return None if best is None else frozenset(a[i] for i in np.flatnonzero(best))

    def massive(self, a, b, on, miss=0):
        """Generic rank of the mass matrix a x b >= len(a) - miss; else a Koenig clause."""
        z = np.array([[any(t <= on for t in self.supports((x, y))) for y in b] for x in a])
        mate = maximum_bipartite_matching(csr_matrix(z.astype(int)), perm_type="column")
        if (mate < 0).sum() <= miss:
            return True
        back = {int(c): i for i, c in enumerate(mate) if c >= 0}
        todo = [i for i in range(len(a)) if mate[i] < 0]
        rows, cols = set(todo), set()
        while todo:
            for j in np.flatnonzero(z[todo.pop()]).tolist():
                if j not in cols:
                    cols.add(j)
                    if back[j] not in rows:
                        rows.add(back[j])
                        todo.append(back[j])
        self.some([(a[i], b[j]) for i in rows for j in range(len(b)) if j not in cols])
        return False

    def solvable(self, a):
        """Bernstein: no set of F equations with more members than dimensions."""
        off = np.array([i not in a for i in range(len(self.m.n))])
        rng, eq = np.random.default_rng(0), {}
        for i, e in self.poly.items():
            z = e[~(e[:, off] > 0).any(1)] if i not in a else ()
            if len(z):
                eq[i] = (rng.normal(size=len(z) - 1) @ (z[1:] - z[0]) if len(z) > 1
                         else np.zeros(len(off)))

        def rank(js):
            return int(np.linalg.matrix_rank(np.array([eq[k] for k in js]))) if js else 0
        bad = sorted(eq)
        if rank(bad) == len(bad):
            return True
        for k in sorted(eq):
            if rank([i for i in bad if i != k]) < len(bad) - 1:
                bad.remove(k)
        sup = {frozenset(np.flatnonzero(r).tolist()) for j in bad for r in self.poly[j]}
        used = set().union(*(t for t in sup if t <= a))
        self.clause([self.present(t) for t in sv.least(t for t in sup if not t <= a)],
                    [self.x[i] for i in used])
        return False

    # ---------------------------------------------------------------- loop

    def run(self, seconds, log=None):
        """("infeasible" | "open" | "found", solution, number of candidates)."""
        t0, self.rng, self.late, it = time.time(), np.random.default_rng(0), 0, 0
        while (left := seconds - (time.time() - t0)) > 0:
            self.sat.set("timeout", int(1000 * max(5, left)))
            s, it = self.sat.check(), it + 1
            if s != z3.sat:
                return "infeasible" if s == z3.unsat else "open", None, it
            model = self.sat.model()
            x = [z3.is_true(model.eval(v)) for v in self.var]
            a = frozenset(i for i in self.on if x[self.x[i]])
            ok = [self.dflat(a)]
            for off, b, cap in self.ban:
                if all(x[v] for v in b) and (t := self.find(off, a, cap)) is not None:
                    ok.append(False)
                    self.cut(t, b)
                    for _ in range(0 if off else 12):              # more monomials of W
                        a2 = a - {int(self.rng.choice(sorted(t)))} if t else a
                        if (t := self.find(off, a2, cap)) is None:
                            break
                        self.cut(t, b)
                    if not off:
                        break
            ok += [self.massive(p, q, a) for p, q in self.pairs if p]
            if self.hl:
                ok.append(self.massive(*self.hl, a, 1 if self.higgs else 0))
            if self.sources:
                ok.append(self.solvable(a))
            if log and it % 100 == 0:
                log("   ", it, "candidates,", round(time.time() - t0), "s", flush=True)
            if all(ok):
                return "found", {"vevs": sorted(a), "top": [
                    [h, sorted(t), z] for v, h, t, z in self.tops if x[v]]} | {
                        k: [i for i, v in enumerate(z) if x[v]] for k, z in self.blocks.items()}, it
        return "open", None, it


# ------------------------------------------------------------------ one set in detail

def split(z, tol=1e-13):
    if not z.size:
        return np.eye(z.shape[0]), np.eye(z.shape[1]), np.zeros(0)
    u, s, v = np.linalg.svd(z)
    r = int((s > tol).sum())
    return u[:, r:].T, v[r:], s[:r]


def judge(model, a, v=.2, draws=9, mcap=10):
    """All orders in the vevs a, common size v, random coefficients; medians. H L masses above order
    mcap are left out. H_d = combination of L with the largest coupling to the top doublet."""
    a, o, g, m = frozenset(a), sv.Oracle(model), s5.matter(model.p)[0], model.m
    neq, rank, bad = sv.solvable(model, a, 6)
    out = {"vevs": sorted(a), "rank": int(np.linalg.matrix_rank(model.q[sorted(a)])),
           "first order of W, U(1)_R broken at": sv.breaking(o, a),
           "F equations, their rank, circuit": [neq, rank, len(bad)]}
    lists = {k: g[k] for k in ("D d", "Hu L", "Q u Hu", "Q d L", "L e L", "u d d", "Q Q D", "u e D",
                               "Q Q Q L", "u u d e")}
    if "eb" in m:
        lists["eb e"] = m["eb"], model.flip["eb", "e"]
    order = {k: np.array([-1 if (t := o.order(x, a)) is None else t for x in product(*z)]).reshape(
        [len(y) for y in z]) for k, z in lists.items()}
    order["Hu L"] = np.where(order["Hu L"] > mcap, -1, order["Hu L"])
    out["lowest orders"] = {k: sorted(set(z[z >= 0].tolist()))[:3] for k, z in order.items()}
    rows = []
    for seed in range(draws):
        rng = np.random.default_rng(seed)
        c = {k: np.where(z >= 0, rng.normal(size=z.shape) * v ** np.maximum(z, 0.), 0)
             for k, z in order.items()}
        d0, d, sd = split(c["D d"])
        h, lep, sh = split(c["Hu L"])
        e0, e, _ = split(c["eb e"]) if "eb e" in c else ((), np.eye(len(m["e"])), ())
        r = {"light D d, H L, eb e": [len(d0), len(h), len(e0)], "D d masses": np.sort(sd),
             "H L masses": np.sort(sh)}
        rows.append(r)
        if not len(h) or len(d0):
            continue
        q, r["up"], _ = np.linalg.svd(np.einsum("quh,h->qu", c["Q u Hu"], h[0]))
        dn = np.einsum("qdl,id,jl->jqi", c["Q d L"], d, lep)
        x = np.linalg.svd(np.einsum("jqi,q->ji", dn, q[:, 0]))[0]
        hd, ll = x[:, 0], x[:, 1:].T
        r["down"] = np.linalg.svd(np.einsum("j,jqi->qi", hd, dn))[1]
        r["bottom with the top doublet"] = np.linalg.norm(np.einsum("j,jqi,q->i", hd, dn, q[:, 0]))
        le = np.einsum("lem,al,ie,bm->aib", c["L e L"], lep, e, lep)
        le = le - le.transpose(2, 1, 0)
        r["lepton"] = np.linalg.svd(np.einsum("aib,b,ja->ji", le, hd, ll))[1]
        udd = np.einsum("uab,ia,jb->uij", c["u d d"], d, d)
        r["u d d"] = np.abs(udd - udd.transpose(0, 2, 1)).max()
        r["Q d L"] = np.abs(np.einsum("ja,aqi->jqi", ll, dn)).max()
        r["L L e"] = np.abs(np.einsum("aib,ja,kb->jik", le, ll, ll)).max()
        inv = np.linalg.pinv(c["D d"])
        r["Q Q Q L"] = np.abs(np.einsum("abcl,jl->abcj", c["Q Q Q L"], lep)).max()
        r["Q Q Q L by D"] = np.abs(np.einsum("abh,dh,qdl,jl->abqj", c["Q Q D"], inv, c["Q d L"],
                                             lep)).max()
        r["u u d e"] = np.abs(np.einsum("uvde,id,je->uvij", c["u u d e"], d, e)).max()
        r["u u d e by D"] = np.abs(np.einsum("ueh,dh,vdx,ix->uevi", c["u e D"], inv, c["u d d"],
                                             d)).max()
    for k in rows[0] | rows[-1]:
        z = [r[k] for r in rows if k in r]
        out[k] = z[0] if k.startswith("light") else [
            float(f"{t:.1e}") for t in np.atleast_1d(np.median(np.array(z), 0))]
    return s5.plain(out)


def main():
    folder, file, seconds = sys.argv[1], Path(sys.argv[2]), float(sys.argv[3])
    opts, flags = json.loads(sys.argv[4]), [x for x in sys.argv[5:] if x.startswith("--")]
    keys = [tuple(map(int, x.split(","))) for x in sys.argv[5:] if "," in x]
    out = json.loads(file.read_text()) if file.exists() else {}
    for key in keys:
        s = next(s for k, s, _ in scr.load(folder, [key[:2]]) if k == key)
        points, kw = top.loci(s), {}
        if "--union" in flags:
            low = {}
            here = {top.field_key(x) for x in sv.singlets(points[0][1])}
            for n, p in points:
                assert here == {top.field_key(x) for x in sv.singlets(p)}
                low |= {top.field_key(h): h for h in sv.Model(p, n).lower}
            points, kw = points[:1], {"higgs": None, "lowers": list(low.values())}
        elif "--tuned" not in flags:
            points = points[:1]
        for name, p in points:
            tag = json.dumps([key, name, opts, flags])
            if tag in out:
                continue
            t0, model = time.time(), sv.Model(p, name)
            if not Flat(model.q, p.T)(np.ones((1, len(model.n)), bool))[0]:
                out[tag] = {"result": "D = 0 leaves another U(1)"}
            else:
                z = Search(model, **opts, **kw)
                r = z.run(seconds, print)
                out[tag] = {"result": r[0], "solution": r[1], "candidates": r[2],
                            "tops": len(z.tops), "seconds": round(time.time() - t0)}
                if r[1] and opts.get("higgs", True) and not kw:
                    out[tag]["judge"] = judge(model, r[1]["vevs"])
            print(tag, json.dumps(s5.plain(out[tag])), flush=True)
            file.write_text(json.dumps(s5.plain(out), separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
