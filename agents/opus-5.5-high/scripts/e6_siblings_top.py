"""Exhaustive search of vacua with a heavy top in the supersymmetric siblings of S5c.

`Light`   the fields of one point of the plane-3 moduli with the labels of e6_siblings_screen.Field,
          in the format that e6_s5_vacua expects. No explicit labels of the fixed points are needed.
`Exact`   for one point, one matter parity (vevs E) and one choice of the parities of the light
          Higgs pair: every maximal subset A of E that is D-flat, has no monomial of W (at any
          order, or up to `cap`) and contains a monomial of Q u H_u of order <= 2. Loop: integer
          program for the largest A that is not inside a set already found and contains no known
          monomial; an integer program over the exponents looks for a monomial of W in A; if there
          is one, its support is a new cut. It ends when the first program is infeasible, so
          nothing is missed. More vevs can only help D = 0, the breaking of U(1)s, the masses of
          the pairs and the top, so if every maximal A fails one of these tests, every subset
          fails.
`verdict` rank of the broken charges, heavy pairs at any order, orders of the Yukawas.
`by_parity` first test for any sibling: which two-valued matter parities leave only Y with D = 0 on
          some torus, and the orders of top, bottom and tau with the vevs that they allow.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE DIR
[--every[=TOP]] [k,i ...]   (by_parity; with --every the maximal W-free sets; writes DIR/*.json)
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import e6_model_s5 as s5
import e6_s5_vacua as sv
import e6_siblings_screen as scr
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix

A2P = {0: ((0, 0),) * 3, 3: ((0, 0),) * 3, 1: ((1, -2), (1, 1), (-2, 1)),
       4: ((1, -2), (1, 1), (-2, 1)), 2: ((-1, 2), (2, -1), (-1, -1))}     # 3 p of the right A2


class LightField:
    def __init__(self, s, a, q, r, n, kind):
        """s: object with g, h (coordinates), pair, t; r = internal bosonic H-momentum."""
        f = scr.Field(s, a, q, tuple(int(6 * x) for x in r[:2]) if a == 0 else None)
        assert a == 0 or f.r == tuple(int(6 * x) for x in r[:2]), (a, r)
        self.a, self.q, self.r, self.n, self.b = a, tuple(q), tuple(r), n, 0
        self.d = (f.c, 0, 0, f.R3, f.R6)
        # exact right momenta, enough for the cubic terms without a theta field
        side = {0: 0, 1: 7, 2: 1, 4: -1, 3: 2 if f.R6 else -2}[a]
        self.p = (*(Fr(x, 3) for x in A2P[a][f.c]), side)
        self.colour, self.t3, self.y = kind(q)
        self.key = a, self.q, self.r, self.d
        self.zero = not any(q)

    neutral = property(lambda self: self.colour == (0, 0) and not self.t3 and not self.y)


class Light:
    """Same interface as e6_model_s5.Point."""

    def __init__(self, base, states):
        """base: SimpleNamespace(g, h, pair, t, gi, a, b, w, f); states {(a, q, r6): n}, r6 = six
        times the internal fermionic H-momentum of the left-handed fermion."""
        self.base, gi = base, base.gi
        g = base.g
        rule = base.f, 0, 1, g @ base.w / 2
        self.rule = rule
        self.st = SimpleNamespace(gi=gi, g=g, roots=[self.roots(base), []],
                                  simple=[[g @ base.a / 2, g @ base.b / 2]])
        self.gauginos, self.trace, self.fields = Counter(), Counter(), []
        got = Counter()
        for (a, q, r), n in states.items():
            self.trace[q] += n
            if a == 0 and len({x > 0 for x in r}) == 1:
                self.gauginos[q] += n
                continue
            r = tuple(-Fr(int(x), 6) - Fr(1, 2) for x in r)
            got[(4 if a == 2 and r[0] == Fr(-2, 3) else a), q, r] += n
        for (a, q, r), n in got.items():
            self.fields.append(LightField(base, a, q, r, n, self.kind))
        self.T = [sum(q[i] * n for q, n in self.trace.items()) for i in range(14)]

    @staticmethod
    def roots(b):
        x, y = b.g @ b.a / 2, b.g @ b.b / 2
        return [x, y, x + y, -x, -y, -x - y]

    def kind(self, q):
        b, q = self.base, np.array(q) / 6
        w = [q @ b.a, q @ b.b, q @ b.w]
        y = 6 * (q @ b.f) - 2 * w[0] - 4 * w[1] - 3 * w[2]
        w = [int(round(x)) for x in (*w, y)]
        return (w[0], w[1]), w[2], w[3]

    def content(self):
        c = Counter()
        for x in self.fields:
            c[x.q] += x.n
        rho = scr.pf.ns.RHO
        w = Counter()
        for q, n in c.items():
            k = self.kind(q)
            w[(*k[0], k[1], k[2])] += n
        out = {x: sum(s * (w[x[0] + i, x[1] + j, x[2], x[3]] - w[x[0] + i, x[1] + j, x[2] + 2,
                                                                 x[3]]) for (i, j), s in rho)
               for x in w if min(x[:3]) >= 0}
        return {x: n for x, n in sorted(out.items()) if n}


def base_of(s):
    """From an explicit lattice (e6_siblings_model.Sibling)."""
    m, st = s.w.m, s.st
    g = np.round(st.g).astype(int)
    pair = m.h @ m.g @ m.ib.T
    f, c, _, root = st.rule
    k = np.linalg.inv(g)
    a, b = (np.round(2 * k @ np.array(x)).astype(int) for x in st.simple[c])
    return SimpleNamespace(g=g, pair=pair, h=np.linalg.solve(g, pair), t=scr.kernel3(g),
                           gi=st.gi, f=np.round(f).astype(int), a=a, b=b,
                           w=np.round(2 * k @ root).astype(int), kind=lambda q: (None, None))


def from_ham(s, ham):
    """A point of the moduli space given by its Hamiltonian spectrum."""
    out = Counter()
    for (a, _, q, r), n in ham.items():
        out[a, q, r] += n
    return Light(base_of(s), out)


# ------------------------------------------------------------------ exhaustive search

class Exact:
    def __init__(self, model, on, up_h, cap=None, known=6, top=2):
        """on: the vevs allowed; up_h: indices of the H doublets of the parity of H_u."""
        self.m, self.on, self.cap = model, sorted(on), cap
        self.o = sv.Oracle(model)
        self.x = {i: k for k, i in enumerate(self.on)}
        m = model.m
        w = sv.least(t for t in sv.monomials(model.n, self.on, (), known)
                     if cap is None or len(t) <= cap)
        self.cuts, self.found = [frozenset(t) for t in w], []
        # tops: monomials that alone give rank 1; heavy: those that give two equal families
        self.tops, self.heavy = set(), set()
        for h in up_h:
            at = defaultdict(list)
            for i, x in enumerate(m["Q"]):
                for j, y in enumerate(m["u"]):
                    for t in sv.monomials(model.n, self.on, (x, y, model.lower[h]), top):
                        at[t].append((i, j))
            for t, ij in at.items():
                z = np.full((len(m["Q"]), len(m["u"])), -1)
                z[tuple(np.array(ij).T)] = 0
                (self.tops if generic_rank(z) == 1 else self.heavy).add(t)
        self.tops, self.heavy = sv.least(self.tops), sv.least(self.heavy)
        self.programs, self.cover, self.zero, self.gap = 0, [], {}, 0.

    def restrict(self, h, pairs, order=5):
        """Only sets with a one-family top of the doublet h, without the two-family monomials of h
        of order <= 2, and where each field of the given pairs has a mass term of order <= order.
        False if that is impossible with all of E on. Necessary for the rules 4 and 7."""
        m, at = self.m.m, defaultdict(set)
        if not hasattr(self, "short"):
            self.short = Short(self.m.n, self.on)
            self.cover = [sv.least(t for y in self.m.flip[p] for t in sv.monomials(
                self.m.n, self.on, (x, y), order)) for p in pairs for x in m[p[0]]]
        for (i, x), (j, y) in itertools.product(enumerate(m["Q"]), enumerate(m["u"])):
            for t in self.short((x, y, h), 2):
                at[t].add((i, j))
        one = {t: len({i for i, _ in ij}) == 1 or len({j for _, j in ij}) == 1
               for t, ij in at.items()}
        two = sv.least(t for t, z in one.items() if not z)
        self.tops = [t for t in sv.least(t for t, z in one.items() if z)
                     if not any(z <= t for z in two)]
        self.cuts += two
        return bool(self.tops) and all(self.cover)

    def light_higgs(self, hs, ls, some_h, some_l=(), order=5):
        """Only sets where the matrix H L of the parity of the Higgs has a block of zeros R x C with
        R + C = its size + 1, with one of ``some_h`` in R (and of ``some_l`` in C): a light pair to
        all orders."""
        g, self.lines = self.m.flip["H", "L"], (list(hs), list(ls), some_h, some_l)
        self.zero = {(i, j): sv.least(sv.monomials(self.m.n, self.on, (self.m.m["H"][i], g[j]),
                                                   order)) for i in hs for j in ls}

    def mass(self, a, rows, cols):
        """New monomial of the block of zeros inside a, or None."""
        g = self.m.flip["H", "L"]
        for i, j in itertools.product(rows, cols):
            off = self.m.m["H"][i], g[j]
            x = self.o.solve(off, a, 3)
            t = (frozenset(np.flatnonzero(x > .5).tolist()) if x is not None else
                 next(iter(self.o.cubic(list(off), a)), None))
            if t is not None:
                self.zero[i, j] = [*self.zero[i, j], frozenset(t)]
                return True
        return False

    def monomial(self, a):
        """Support of a monomial of W inside a, or None (None: none at any order / up to cap)."""
        a = sorted(a)
        for i, j in itertools.combinations_with_replacement(a, 2):
            for t in self.o.cubic([self.o.r.on[i], self.o.r.on[j]], a):
                return frozenset({i, j, *t})
        x = self.o.solve((), a, 3)
        if x is None or self.cap is not None and x.sum() > self.cap:
            return None
        best = frozenset(np.flatnonzero(x > .5).tolist())
        for i in sorted(best):                                 # shrink: a stronger cut
            y = self.o.solve((), best - {i}, 3) if len(best) > 1 else None
            if y is not None and (self.cap is None or y.sum() <= self.cap):
                best = frozenset(np.flatnonzero(y > .5).tolist())
                if i not in best and len(best) < 3:
                    break
        return best

    def largest(self):
        """Largest D-flat set without known cuts, with a top, not inside a found set."""
        n, tops = len(self.on), [t for z in (self.tops, *self.cover) for t in z]
        base, some = 2 * n + 1 + len(tops), 2 * n + 1
        hs, ls, *some_hl = self.lines if self.zero else ([], [])
        cols = base + len(hs) + len(ls)
        rows, lo, hi = [], [], []

        def add(terms, low, high):
            rows.append(terms)
            lo.append(low)
            hi.append(high)
        for i in range(n):
            add({n + i: 1, i: -1000}, -np.inf, 0)
            add({n + i: 1, i: -.01}, 0, np.inf)
        q = self.m.q[self.on]
        for k in range(14):
            add({**{n + i: q[i, k] for i in range(n)}, 2 * n: self.m.p.T[k] / 6}, 0, 0)
        for t in self.cuts:
            add({self.x[i]: 1 for i in t}, -np.inf, len(t) - 1)
        for f in self.found:
            add({self.x[i]: 1 for i in self.on if i not in f}, 1, np.inf)
        for j, t in enumerate(tops):
            for i in t:
                add({2 * n + 1 + j: 1, self.x[i]: -1}, -np.inf, 0)
        for z in (self.tops, *self.cover):
            add({some + j: 1 for j in range(len(z))}, 1, np.inf)
            some += len(z)
        for (i, j), ts in self.zero.items():
            for t in ts:
                add({**{self.x[i]: 1 for i in t}, base + hs.index(i): 1,
                     base + len(hs) + ls.index(j): 1}, -np.inf, len(t) + 1)
        if self.zero:
            add({k: 1 for k in range(base, cols)}, max(len(hs), len(ls)) + 1, np.inf)
            for z, at, off in ((some_hl[0], hs, base), (some_hl[1], ls, base + len(hs))):
                if z:
                    add({off + at.index(i): 1 for i in z}, 1, np.inf)
        r = [i for i, t in enumerate(rows) for _ in t]
        c = [j for t in rows for j in t]
        v = [float(z) for t in rows for z in t.values()]
        a = csr_matrix((v, (r, c)), (len(rows), cols))
        kind = np.r_[np.ones(n), np.zeros(base - n), np.ones(cols - base)]
        z = milp(np.r_[-np.ones(n), np.zeros(cols - n)], integrality=kind,
                 options={"mip_rel_gap": self.gap},
                 constraints=LinearConstraint(a, lo, hi), bounds=Bounds(
                     np.r_[np.zeros(2 * n), 1, np.zeros(cols - 2 * n - 1)],
                     np.r_[np.ones(n), np.full(n + 1, 1000.), np.ones(cols - 2 * n - 1)]))
        self.programs += 1
        assert z.status in (0, 2), z.message
        if z.x is None:
            return None
        self.block = ([i for k, i in enumerate(hs) if z.x[base + k] > .5],
                      [j for k, j in enumerate(ls) if z.x[base + len(hs) + k] > .5])
        return frozenset(i for i in self.on if z.x[self.x[i]] > .5)

    def maximal(self, until=np.inf):
        """All the maximal sets, one by one. Stops at the time ``until`` with complete = False."""
        self.complete = True
        if not self.tops:
            return
        while (a := self.largest()) is not None:
            if time.time() > until:
                self.complete = False
                return
            t = self.monomial(a)
            if t is None and self.mass(a, *self.block):
                continue
            if t is None:
                self.found.append(a)
                yield a
            else:
                self.cuts.append(t)


def generic_rank(z):
    z = np.asarray(z)
    if not z.size:
        return 0
    return int(np.linalg.matrix_rank(np.random.default_rng(3).normal(size=z.shape) * (z >= 0)))


def verdict(model, o, a, hs, ls):
    """Tests on a set a that can only fail more on its subsets. hs, ls: parity of H_u, H_d."""
    a, m = frozenset(a), model.m
    out = {"rank": int(np.linalg.matrix_rank(model.q[sorted(a)]))}
    ok = out["rank"] == model.need
    if ok:
        for (s, t), ys in model.flip.items():
            if s in "OT":
                continue
            z = o.matrix(m[s], ys, a)
            if s == "H":
                eh = [i for i in range(len(z)) if i not in hs]
                el = [j for j in range(z.shape[1]) if j not in ls]
                out["Higgs parity heavy"] = [generic_rank(z[np.ix_(hs, ls)]), min(len(hs), len(ls))]
                out["H L heavy"] = [generic_rank(z[np.ix_(eh, el)]), len(eh)]
            else:
                out[f"{s} {t} heavy"] = [generic_rank(z), len(m[s])]
    return out


def light_pairs(v):
    """(light pairs D d and other coloured, light H L without the Higgs) or None if rank fails."""
    if "H L heavy" not in v:
        return None
    x, y = v["Higgs parity heavy"], v["H L heavy"]
    return (sum(b[1] - b[0] for k, b in v.items() if k.endswith(" heavy") and " " in k[:-6]
                and not k.startswith("H")), max(0, x[1] - 1 - x[0]) + y[1] - y[0])


def parities(point, model):
    """[(vevs, character, choice of H_u and H_d, indices of H and L of these parities)]."""
    out = []
    for on, (x, info) in model.characters(2)[1].items():
        def odd(y, x=x):
            return int(np.array(model.g.cls(sv.int_vec(y)), dtype=np.int64) @ np.array(x) % 2)
        done = set()
        for c in info:
            pu, pd = c["H_u, H_d"]
            if (pu, pd) in done:
                continue
            done.add((pu, pd))
            hs = [i for i, y in enumerate(model.m["H"]) if odd(y) == pu]
            ls = [j for j, y in enumerate(model.flip["H", "L"]) if odd(y) == pd]
            out.append((on, x, (pu, pd), hs, ls))
    return out


def search(point, name, cap=None, log=print, top=2):
    """[{parity, sets, verdicts}] of one point."""
    model, out = sv.Model(point, name), []
    model.n_index = defaultdict(int)
    for on, _, c, hs, ls in parities(point, model):
        e = Exact(model, on, hs, cap, top=top)
        row = {"parity keeps": len(on), "parities of H_u, H_d": c, "top monomials": len(e.tops),
               "sets": [], "on": list(on)}
        for a in e.maximal():
            v = verdict(model, e.o, a, hs, ls)
            row["sets"].append([sorted(a), v, light_pairs(v)])
        row["cuts"], row["programs"] = len(e.cuts), e.programs
        row["summary"] = {str(k): n for k, n in Counter(
            "rank" if z is None else z for _, _, z in row["sets"]).items()}
        log(name, {k: v for k, v in row.items() if k not in ("sets", "on")}, flush=True)
        out.append(row)
    return out


# ------------------------------------------------------------------ all the subsets of one set

class Subsets:
    """Every subset B of a set without W: F equations, D = 0, light fields, orders of the Yukawas.

    Monomials up to `k` vevs. The order of an eigenvalue is its scaling with a common vev (two
    values of the vev, random coefficients), so the mixing of the light Higgs is included."""

    def __init__(self, point, model, on, hs, ls, k=7, seed=0, universe=None):
        self.p, self.m, self.on = point, model, sorted(on)
        self.hs, self.ls, f, m = hs, ls, model.n, model.m
        self.bit = {i: 1 << a for a, i in enumerate(self.on)}
        rng = np.random.default_rng(seed)

        def poly(*off, k=k):
            ts = sorted(sv.monomials(f, self.on, off, k))
            return [(self.mask(t), len(t), rng.normal()) for t in ts]
        self.f = {i: [(b, n) for b, n, _ in poly(f[i])] for i in range(len(f))}
        self.f = {i: t for i, t in self.f.items() if t}
        g, _ = s5.matter(point)
        (q, d, y1), (lp, e, y2) = g["Q d L"], g["L e L"]
        self.table = {"D d": [[poly(x, y) for y in d] for x in m.get("D", [])],
                      "H L": [[poly(x, y) for y in model.flip["H", "L"]] for x in m["H"]]}
        for (a, b), ys in model.flip.items():
            if a not in ("D", "H", "O", "T"):
                self.table[f"{a} {b}"] = [[poly(x, y) for y in ys] for x in m[a]]
        self.up = [[[poly(x, y, model.lower[h], k=5) for y in m["u"]] for x in m["Q"]] for h in hs]
        self.down = [[[poly(x, y, y1[j], k=5) for y in d] for x in q] for j in ls]
        self.lepton = [[[poly(x, y, y2[j], k=5) for y in e] for x in lp] for j in ls]

    def mask(self, t):
        return sum({self.bit[i] for i in t})

    @staticmethod
    def value(m, b, s):
        return np.array([[sum(c * s**n for t, n, c in e if t & ~b == 0) for e in r] for r in m])

    def tops(self, order):
        return {t for h in self.up for r in h for e in r for t, n, _ in e if n <= order}

    def candidates(self, order=2, tops=None):
        """Subsets with a top monomial, hypercharge only, D = 0 and enough free fields."""
        n, q = len(self.on), self.m.q[self.on]
        tops, out = tops or self.tops(order), []
        for b in range(1, 1 << n):
            if b.bit_count() < self.m.need or not any(t & ~b == 0 for t in tops):
                continue
            eq = [i for i, ts in self.f.items() if any(t & ~b == 0 for t, _ in ts)]
            if len(eq) > b.bit_count() - self.m.need or any(
                    len({t for t in ts if t[0] & ~b == 0}) == 1 for i in eq for ts in [self.f[i]]):
                continue
            at = [a for a in range(n) if b >> a & 1]
            if np.linalg.matrix_rank(q[at]) < self.m.need:
                continue
            on = sv.d_flat(q[at], self.p.T)
            if on is not None and len(on) == len(at):
                out.append(b)
        return out

    def light(self, b, s):
        """Numbers of light pairs and singular values at a common vev s."""
        def split(z):
            if not z.size:
                return np.eye(z.shape[0]), np.eye(z.shape[1]), []
            u, x, v = np.linalg.svd(z)
            r = int((x > 1e-13).sum())
            return u[:, r:].T, v[r:], x[:r]
        hl = self.value(self.table["H L"], b, s)
        eh = [i for i in range(len(hl)) if i not in self.hs]
        el = [j for j in range(hl.shape[1]) if j not in self.ls]
        h1, l1, _ = split(hl[np.ix_(self.hs, self.ls)])
        h0, l0, _ = split(hl[np.ix_(eh, el)])
        lost = {}
        d = None
        for k, m in self.table.items():
            if k != "H L" and m:
                x, y, _ = split(self.value(m, b, s))
                lost[k] = len(x)
                d = y if k == "D d" else d
        out = {"light": lost | {"H L": len(h0), "Higgs": len(h1)}}
        if len(h1):
            up = np.tensordot(h1, [self.value(x, b, s) for x in self.up], 1)
            dn = np.tensordot(l1, [self.value(x, b, s) for x in self.down], 1)
            le = np.tensordot(l1, [self.value(x, b, s) for x in self.lepton], 1)[:, el]
            dn = dn @ (d.T if d is not None else np.eye(dn.shape[2]))
            le = np.einsum("ab,cbe->cae", l0, le)
            for k, z in (("up", up), ("down", dn), ("lepton", le)):
                out[k] = max((np.linalg.svd(x, compute_uv=False) for x in z), key=lambda t: t[0])
        return out

    def scaling(self, b):
        """light pairs and the orders of the eigenvalues of the Yukawas (None: zero)."""
        x, y = self.light(b, .02), self.light(b, .01)
        out = {"light": x["light"]}
        for k in ("up", "down", "lepton"):
            if k in x:
                out[k] = [round(float(np.log2(u / v)), 1) if v > 1e-14 else None
                          for u, v in zip(x[k][:3], y[k][:3], strict=True)]
        return out

    def names(self, b):
        return [i for i in self.on if self.bit[i] & b]

    def run(self, order=2):
        """[(fields, scaling)] of the candidates whose F equations have a generic solution."""
        out = []
        for b in self.candidates(order):
            x = self.scaling(b)
            if x["light"]["Higgs"]:
                out.append((b, x))
        return out


# ------------------------------------------------------------------ all the tori of one sibling

def field_key(x):
    return x.a, x.q, x.r


def loci(s):
    """[(name, Light)]: the generic torus and one torus for each class of virtual doublets."""
    out, seen = [("generic", s.light())], set()
    for h in s.pick("H", s.virtual):
        p = s.light(h)
        k = frozenset(map(field_key, p.fields))
        if k not in seen:
            seen.add(k)
            out.append((f"theta^{h.a} doublet, q^2 = {h.norm:.3f}, 6 q = {h.q}", p))
    return out


def every_torus(s, top=2, cap=None, log=print):
    """Upper bound over all the tori with tuned doublets: for each set E of vevs allowed by a
    matter parity on some torus, all the maximal D-flat sets without W inside E that contain a
    monomial of Q u H of order <= top with ANY doublet H, fixed or tuned."""
    ls, sets = loci(s), {}
    neutral = {field_key(x) for x in sv.singlets(ls[0][1])}
    extra = [n for n, p in ls if {field_key(x) for x in sv.singlets(p)} != neutral]
    vec = [n for n, p in ls if p.gauginos != ls[0][1].gauginos]
    model = sv.Model(ls[0][1], "generic")
    at = {field_key(x): i for i, x in enumerate(model.n)}
    hs = {field_key(h): h for h in model.lower}
    for name, p in ls:
        m = sv.Model(p, name)
        hs |= {field_key(h): h for h in m.lower}
        for on, *_ in parities(p, m):
            e = frozenset(at.get(field_key(m.n[i]), -1) for i in on)
            if -1 not in e:
                sets.setdefault(e, []).append(name)
    model.lower, out = list(hs.values()), []
    model.m = {**model.m, "H": list(range(len(hs)))}
    for e, where in sorted(sets.items(), key=lambda t: (-len(t[0]), sorted(t[0]))):
        x = Exact(model, e, range(len(hs)), cap, top=top)
        row = {"vevs": len(e), "tori": len(where), "top monomials": len(x.tops),
               "top monomials with two families": len(x.heavy), "E": sorted(e),
               "sets": []}
        for a in x.maximal():
            r = {"rank": int(np.linalg.matrix_rank(model.q[sorted(a)])),
                 "top": min(len(t) for t in x.tops if t <= a)}
            for (u, v), ys in model.flip.items():
                if u not in "OTH":
                    r[f"{u} {v}"] = [generic_rank(x.o.matrix(model.m[u], ys, a)), len(model.m[u])]
            row["sets"].append([sorted(a), r])
            if len(row["sets"]) % 10 == 0:
                log("  ", len(row["sets"]), "sets", len(x.cuts), "cuts", r, flush=True)
        row["cuts"] = len(x.cuts)
        good = [r for _, r in row["sets"] if r["rank"] == model.need]
        row["light coloured pairs, sets"] = {str(k): n for k, n in sorted(Counter(sum(
            v[1] - v[0] for k, v in r.items() if k not in ("rank", "top")) for r in good).items())}
        log({k: v for k, v in row.items() if k not in ("sets", "E")}, "D-flat with Y only:",
            len(good), "of", len(row["sets"]), flush=True)
        out.append(row)
    return {"tori": len(ls), "tori with more neutral fields": extra,
            "tori with more vectors": vec, "doublets H": len(hs), "need": model.need, "E": out}


def light_charm(s, weak=False, seconds=900, first=False, log=print):
    """For each set E of vevs allowed by a matter parity on some torus and each doublet H (fixed
    or tuned) with a one-family top of order <= 2: all the maximal D-flat sets without W where
    that top is on, the two-family monomials of H of order <= 2 are off, and each exotic field
    has a mass term of order <= 5 (weak: the D are exempt). Every vacuum with the rules 1, 2, 4,
    5 and 7 is a subset of one of them."""
    ls, sets, doublets = loci(s), {}, {}
    model = sv.Model(ls[0][1], "generic")
    at = {field_key(x): i for i, x in enumerate(model.n)}
    for name, p in ls:
        m = sv.Model(p, name)
        for on, _, c, hs, _ in parities(p, m):
            e = frozenset(at[field_key(m.n[i])] for i in on)
            for i in hs:
                h = m.lower[i]
                doublets[field_key(h)] = h
                sets.setdefault((e, c), {}).setdefault(field_key(h), []).append(name)
    pairs = [p for p in model.flip if p[0] not in ("O", "T", "H") and not (weak and p[0] == "D")]
    out = []
    for (e, c), hs in sorted(sets.items(), key=lambda t: (-len(t[0][0]), sorted(t[0][0]))):
        x, done = Exact(model, e, []), {}
        cuts = list(x.cuts)
        for k in hs:
            x.cuts, x.found = list(cuts), []
            ok = x.restrict(doublets[k], pairs)
            if not x.tops:
                continue
            sign = frozenset(x.tops), frozenset(x.cuts)
            if sign in done:
                done[sign]["doublets"].append(k)
                continue
            row = done[sign] = {"vevs": len(e), "H_u, H_d": c, "doublets": [k], "where": hs,
                                "E": sorted(e),
                                "tops": [sorted(t) for t in x.tops],
                                "every exotic can be heavy": ok,
                                "sets": [], "complete": True}
            out.append(row)
            t0 = time.time()
            for a in x.maximal(t0 + seconds) if ok else ():
                v = {"rank": int(np.linalg.matrix_rank(model.q[sorted(a)]))}
                for p in model.flip:
                    if p[0] not in "OTH":
                        v[" ".join(p)] = [generic_rank(x.o.matrix(
                            model.m[p[0]], model.flip[p], a)), len(model.m[p[0]])]
                v["good"] = v["rank"] == model.need and all(
                    z[0] == z[1] for y, z in v.items()
                    if y != "rank" and not (weak and y == "D d"))
                row["sets"].append([sorted(a), v])
            row["complete"], row["cuts"] = x.complete if ok else True, len(x.cuts)
            log({y: z if y != "sets" else [len(z), sum(v["good"] for _, v in z)]
                 for y, z in row.items()
                 if y not in ("E", "doublets", "tops", "where")}, len(row["tops"]),
                f"tops, {time.time() - t0:.0f} s", flush=True)
            if first and any(v["good"] for _, v in row["sets"]):
                return {"tori": len(ls), "rows": out, "stopped": True}
    return {"tori": len(ls), "rows": out}


def shift(a, b):
    """Constant shift of 6 q that maps the fields a on b with the same sector, r and labels."""
    def key(x, s=0):
        return x.a, tuple(x.r), tuple(x.d), tuple(np.array(x.q) + s)
    want = Counter(map(key, b))
    for y in b if len(a) == len(b) else ():
        s = np.array(y.q) - np.array(a[0].q)
        if Counter(key(x, s) for x in a) == want:
            return s
    return None


def twins(s):
    """Are D, H and d^c, L twins at the generic torus (equal selection rules, opposite shifts)?
    If they are, each product D_i d_j has the monomials of H_i L_j, so at every vacuum the generic
    ranks agree: as many light D-d^c pairs as light H-L pairs."""
    m = sv.Model(s.light(), "generic", False)
    a, b = shift(m.m["D"], m.m["H"]), shift(m.flip["D", "d"], m.flip["H", "L"])
    c = [shift(m.m["Q"], m.m[x]) for x in "ue"]
    return {"D, H, d, L": [len(m.m[x]) for x in "DHdL"], "Q, u, e": [len(m.m[x]) for x in "Que"],
            "D d = H L": a is not None and b is not None and bool((a == -b).all()),
            "Q = u = e": all(x is not None for x in c)}


def tuned(s, seconds=60, one=False, gap=0., log=print):
    """Vacua with one light Higgs pair and every exotic heavy in a sibling with twins. The light
    pair must contain the tuned doublets, so only the tori with tuned doublets count. All the
    maximal D-flat sets without W, with a top of order <= 2 for some H of the light block (one
    or two families), each exotic field with a mass term of order <= 5 and a light Higgs to all
    orders. With one = True the top is a one-family monomial of the tuned doublet itself, and
    its two-family monomials of order <= 2 are off."""
    ls, out = loci(s), []
    old = {field_key(x) for x in ls[0][1].fields}
    for name, p in ls[1:]:
        m = sv.Model(p, name)
        new_h = [i for i, x in enumerate(m.m["H"]) if field_key(x) not in old]
        new_l = [i for i, x in enumerate(m.flip["H", "L"]) if field_key(x) not in old]
        pairs = [q for q in m.flip if q[0] not in ("O", "T", "H")]
        for on, _, c, hs, dn in parities(p, m):
            a, b = [i for i in new_h if i in hs], [j for j in new_l if j in dn]
            if not a or not b:
                continue
            x = Exact(m, on, [] if one else hs)
            if one:
                if not x.restrict(m.lower[a[0]], pairs):
                    continue
                a = a[:1]
            else:
                x.tops = sv.least([*x.tops, *x.heavy])
                x.cover = [sv.least(t for y in m.flip[q] for t in sv.monomials(
                    m.n, x.on, (z, y), 5)) for q in pairs for z in m.m[q[0]]]
            row = {"torus": name, "vevs": len(on), "H_u, H_d": c, "sets": [], "complete": True,
                   "tops": len(x.tops), "every exotic can be heavy": all(x.cover)}
            out.append(row)
            if not x.tops or not all(x.cover):
                continue
            x.light_higgs(hs, dn, a, b)
            x.gap = gap
            t0 = time.time()
            for z in x.maximal(t0 + seconds):
                v = verdict(m, x.o, z, hs, dn)
                row["sets"].append([sorted(z), v, light_pairs(v)])
            row["complete"], row["on"], row["programs"] = x.complete, list(on), x.programs
            row["Higgs parity"] = [list(hs), list(dn)]
            if row["sets"] or not x.complete:
                log({k: v for k, v in row.items() if k not in ("sets", "on", "Higgs parity")},
                    dict(Counter(str(z[2]) for z in row["sets"])), f"{time.time() - t0:.0f} s",
                    flush=True)
    return {"tori": len(ls), "rows": out}


class Short:
    """`e6_s5_vacua.monomials` up to order 3 with one lookup per product."""

    def __init__(self, fields, on):
        self.f, self.on = fields, tuple(on)
        self.v = np.array([s5.Rules.vector(fields[i]) for i in self.on])
        self.h = [defaultdict(list) for _ in range(4)]
        for k, h in enumerate(self.h):
            for t in itertools.combinations_with_replacement(range(len(self.on)), k):
                h[tuple(int(z) for z in self.v[list(t), :14].sum(0))].append(t)

    def __call__(self, off, kmax):
        base, out = np.sum([s5.Rules.vector(x) for x in off], 0), set()
        need = tuple(int(z) for z in -base[:14])
        for k in range(max(0, 2 - len(off)), kmax + 1):
            for t in self.h[k].get(need, ()):
                key, tot = tuple(self.on[i] for i in t), base + self.v[list(t)].sum(0)
                s = -1 - tot[14:16] / 6
                kinds = {self.f[i].a for i in key} | {x.a for x in off}
                if (s.min() > -1e-9 and np.abs(s - np.round(s)).max() < 1e-9
                        and not ((tot[16:] - [0, 0, 0, 0, 0, 1, 1]) % sv.R6MOD).any()
                        and (1 in kinds or (kinds & {2, 4} and 3 in kinds))
                        or k == 3 - len(off) and s5.any_cubic([*off, *(self.f[i] for i in key)])):
                    out.add(key)
        return out


def by_parity(s, seconds=300):
    """For each set E of vevs allowed by a matter parity on some torus, with the doublets H_u, H_d
    of its parities on all those tori: lowest orders inside E of the top (monomials of one family),
    of the bottom with the same Q and of the tau; heavy D d pairs with all of E on, to order 3 (a
    pair that this calls light can be heavy at a higher order)."""
    ls, sets, first, t0 = loci(s), {}, Counter(), time.time()
    for n, (name, p) in enumerate(ls):
        m = sv.Model(p, name)
        cnt = m.characters(2)[0]
        first[next((k for k in ("passes", "extra U(1) left", "not D-flat", "proton", "no lepton",
                                "no down", "no up", "more Higgs pairs") if cnt.get(k)),
                   "pairs")] += 1
        for on, _, c, hs, dn in parities(p, m):
            e = frozenset(field_key(m.n[i]) for i in on)
            z = sets.setdefault((e, c), {"tori": 0, "H": {}, "L": {}, "model": m, "on": on})
            z["tori"] += 1
            z["H"] |= {field_key(m.lower[i]): m.lower[i] for i in hs}
            z["L"] |= {field_key(x): x for x in (m.flip["H", "L"][j] for j in dn)}
        if time.time() - t0 > seconds:
            first["stopped at torus"] = n + 1
            break
    out = []
    for (e, c), z in sets.items():
        m = z["model"]
        mono = Short(m.n, z["on"])
        g, _ = s5.matter(m.p)
        (q, d, _), (lp, el, _) = g["Q d L"], g["L e L"]
        ups, downs = Counter(), []
        for h in z["H"].values():
            at = defaultdict(set)
            for (i, x), (j, y) in itertools.product(enumerate(m.m["Q"]), enumerate(m.m["u"])):
                for t in mono((x, y, h), 2):
                    at[t].add((i, j))
            for t, ij in at.items():
                one = len({i for i, _ in ij}) == 1 or len({j for _, j in ij}) == 1
                for i in {i for i, _ in ij}:
                    ups[i, len(t), one] += 1
        for h in z["L"].values():
            row = [sorted({len(t) for y in d for t in mono((x, y, h), 3)})
                   for x in q]
            tau = sorted({len(t) for x in lp for y in el for t in mono((x, y, h), 3)})
            downs.append((row, tau))
        names = [m.m["Q"].index(x) for x in q]
        rank = generic_rank([[0 if mono((x, y), 3) else -1
                              for y in m.flip["D", "d"]] for x in m.m["D"]])
        best = min(((k, r[names.index(i)][0], tau[0]) for (i, k, one), _ in ups.items() if one and k
                    for r, tau in downs if i in names and r[names.index(i)] and tau), default=None,
                   key=lambda t: (t[1] < 2 or t[2] < 2, t))
        out.append({"vevs": len(e), "tori": z["tori"], "H_u, H_d": c, "up monomials (order, one "
                    "family)": {str(k): n for k, n in sorted(Counter((k, one) for _, k, one in
                                                                    ups.elements()).items())},
                    "orders of top, bottom, tau": best,
                    "D d light to order 3": len(m.m["D"]) - rank})
    return {"tori": len(ls), "first test passed on each torus": dict(first), "sets": out}


def main():
    folder, words = Path(sys.argv[1]), [x for x in sys.argv[2:] if x.startswith("--every")]
    top = int((words[0].split("=") + ["2"])[1]) if words else 2
    keys = [tuple(map(int, x.split(","))) for x in sys.argv[2:] if "," in x]
    f = folder / ("siblings_every.json" if words else "siblings_parity.json")
    out = json.loads(f.read_text()) if f.exists() else {}
    for key, s, _ in scr.load(folder, keys or None):
        if str(key) not in out:
            r = every_torus(s, top) if words else by_parity(s)
            out[str(key)] = r
            f.write_text(json.dumps(out))
            print(key, r if not words else r["tori"], flush=True)


if __name__ == "__main__":
    main()
