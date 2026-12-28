# ruff: noqa: E501
r"""Which coefficients of W does a zero of M15 = 3D9BBDB6B447 need?  Branches of zeros at small vevs that follow from a short list of coefficients (task m15-exact).

problem   F and D of the 51 vevs of class 0 with everything calculated (data/m15_exact_coefficients.json), one drawn number per hidden invariant for the rest
Branch    sizes of the vevs |v_j| = t^(l_j): whole numbers decide which terms lead.  Wanted: l >= 0; the vevs with l = 0 alone carry the anomalous D term; in each of the 28 equations at least two terms lead, all of them
          calculated and not zero; every other term the charges allow, of ANY degree, is smaller by a power of t; every neutral product of vevs is small.  Then zeros exist for t small whatever the other coefficients are,
          as long as the Jacobian of the leading terms has full rank (checked with numbers in m15_exact_zero.py).
Terms and neutral products of high degree enter by columns: the least cost at the current l over all monomials (whole numbers, up to 40 of each vev).
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json DEGREE SECONDS ROUNDS OUT.json [MARGIN]
"""

import json
import os
import sys
import time
from collections import Counter

import m15_exact_coefficients as mc
import m1_m4_vacuum as mv
import numpy as np
import relations4_zero as rz
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

DRESS = ("68.0 69.0", "33.2 41.0 81.0", "33.0 41.0 81.2", "8.0 9.0 67.0 68.0", "41.0 69.0 87.0 100.0", "9.0 24.0 37.0 41.0 87.0", "9.0 37.0 41.0 67.0 68.0 110.0", "41.0 41.0 100.0 103.0 104.0 113.0", "8.0 9.0 41.0 67.0 87.0 100.0", "0.2 9.0 26.0 41.0 67.0 68.0 74.1")


def problem(labels, fields, cache, top=8, seed=1, on=None, gst=None):
    mc.register()
    if gst:
        mv.GST = gst
    return rz.problem(labels, on or mc.names(), top, seed, fields, cache)


class Branch:
    def __init__(self, p, rule=None):
        self.p, self.n, self.m, self.rule, self.top = p, p.t.n, p.ct.m, rule, int(p.k.max())   # RULE: generic_count_zeros.Rule
        self.names = [p.t.c.name[j] for j in p.t.on]
        self.eqs = [p.t.c.name[j] for j in p.rows]
        self.T = {f: {} for f in self.eqs}                                # {equation: {exponents: calculated (not zero)?}}
        weak = {(r["F of"], *sorted(r["vevs"])) for r in json.loads(mc.FILE.read_text())["rows"] if r["r"] is not None and abs(r["r"]) < 5 * r["error"] * (3 if r["degree"] > 6 else 1)}
        for r, e, k in zip(p.r, p.e, p.known, strict=True):               # an integral that may be zero (errors of degree 7 times three) does not count as calculated
            q = self.eqs[r], *sorted(self.names[j] for j in np.repeat(np.arange(self.n), e.astype(int)))
            self.T[self.eqs[r]][tuple(e.astype(int).tolist())] = bool(k) and q not in weak
        self.I = [np.bincount([self.names.index(v) for v in s.split()], minlength=self.n) for s in DRESS]
        m, on = self.m, p.t.on
        self.mod = np.array(m.mod)
        k = np.flatnonzero(self.mod > 0)
        a = np.zeros((len(self.mod) + 3, self.n + len(k)))
        a[: len(self.mod), : self.n] = np.array(m.x[on]).T
        a[k, self.n + np.arange(len(k))] = self.mod[k]
        a[len(self.mod) :, : self.n] = m.c.r[on].T
        self.a, self.k, self.out = a, k, {}                              # OUT: products that the charges allow and another rule forbids

    def bare(self, f, cost, cuts=(), most=40):
        """Cheapest product of vevs that fills W with the field F (None: neutral product), all degrees; CUTS: products whose multiples are left out."""
        m, c, n, k = self.m, self.m.c, self.n, len(self.k)
        if f is None:
            r, top = np.zeros(len(self.mod)), np.zeros(3)
        else:
            j = c.name.index(f)
            r, top = (m.t - m.x[j]).astype(float), -6 - c.r[j]
        nb = len(cuts)
        a = [np.c_[self.a, np.zeros((len(self.a), nb * n))]]
        lo, hi = [np.r_[r, np.full(3, -np.inf)]], [np.r_[r, top if f else np.full(3, np.inf)]]
        if f is None:
            hi[0][-3:] = 0
        w = n + k
        for q, cut in enumerate(cuts):                                     # some vev has fewer powers than in CUT
            ix = np.flatnonzero(cut)
            b = np.zeros((len(ix) + 1, w + nb * n))
            for i, j in enumerate(ix):
                b[i, j], b[i, w + q * n + j] = 1, most + 1
            b[-1, w + q * n + ix] = 1
            a.append(b)
            lo.append(np.r_[np.full(len(ix), -np.inf), 1])
            hi.append(np.r_[np.array(cut)[ix] - 1 + most + 1, np.inf])
        if f is None:
            b = np.zeros((1, w + nb * n))
            b[0, :n] = 1
            a.append(b)
            lo.append([1])
            hi.append([np.inf])
        s = milp(np.r_[cost + 1e-4, np.zeros(k + nb * n)], constraints=LinearConstraint(sp.csr_matrix(np.vstack(a)), np.concatenate(lo), np.concatenate(hi)), integrality=np.ones(w + nb * n),
                 bounds=Bounds(np.r_[np.zeros(n), np.full(k, -1e4), np.zeros(nb * n)], np.r_[np.full(n, most), np.full(k, 1e4), np.ones(nb * n)]), options={"time_limit": 30})
        if s.x is None:
            return None
        e = np.round(s.x[:n]).astype(int)
        return float(e @ cost), tuple(e.tolist())

    def real(self, f, e):
        """Do all the selection rules allow this term, with a hidden invariant?  To the degree of the list: is it listed (the list knows the exact zeros); above: also the closed rule of the coefficients, 5 s each."""
        c, e = self.p.t.c, tuple(map(int, e))
        if e in self.T[f] or sum(e) < self.top:
            return e in self.T[f]
        g = [c.name.index(f), *(self.p.t.on[a] for a in np.repeat(np.arange(self.n), e))]
        if not (c.allowed(g) and (v := c.vector(g)) is not None and np.abs(v).max(initial=0) > 1e-9):
            return False
        return self.rule is None or self.rule([tuple(c.q[j].tolist()) for j in g]) != "zero"

    def least(self, f, cost, cuts=(), tries=12):
        """The same with the rules that are not charges (half turn, hidden invariants) checked; a product that fails is left out with its multiples."""
        for _ in range(tries):
            r = self.bare(f, cost, [*self.out.get(f, []), *cuts])
            if r is None or f is None or self.real(f, r[1]):
                return r
            self.out.setdefault(f, []).append(r[1])
        return None                                                        # not found: the search stopped

    def program(self, margin, seconds, big=10.0, extra=(), gap=0.0, loose=None, core=None, keep=(), rest=0.0):
        """Sizes l with the fewest equations where a term that is not calculated leads; with LOOSE (those equations) the fewest such terms, at least two terms at the least cost in every equation. CORE: the vevs with l = 0 that carry D."""
        n, rows, lows, ups, ints, c = self.n, [], [0.0] * self.n, [big] * self.n, [0] * self.n, [0.001] * self.n

        def new(lo, hi, integ=0, cost=0.0):
            lows.append(lo)
            ups.append(hi)
            ints.append(integ)
            c.append(cost)
            return len(c) - 1
        self.tie = {}
        self.g = {}
        for f, es in self.T.items():
            u, zs, open_ = new(0, 3 * big), [], loose is None or f in loose or rest > 0
            pair = loose is not None and f in loose                        # its partner is chosen among the terms that are not calculated
            g = self.g[f] = new(0, 0 if pair else 1, 1, rest or 1.0)            # does a term that is not calculated lead here?
            for e, known in es.items():
                t = [(j, float(e[j])) for j in np.flatnonzero(e)]
                if not known and pair:
                    w = new(0, 1, 1, 1.0)
                    rows += [([*t, (u, -1), (w, margin)], margin, np.inf)]
                else:
                    rows.append(([*t, (u, -1)], 0, np.inf) if known else ([*t, (u, -1), (g, margin)], margin, np.inf) if open_ else ([*t, (u, -1)], margin, np.inf))
                    if not known:
                        continue
                z, m = new(0, 1, 1), big * float(sum(e))
                rows.append(([*t, (u, -1), (z, m)], -np.inf, m))
                if not known:
                    rows.append(([(z, 1), (w, -1)], -np.inf, 0))
                zs.append((z, 1))
                self.tie[f, e] = z
            rows.append(([*zs, (g, 1)], 2, np.inf) if open_ and not pair else (zs, 2, np.inf))
        if core is not None:                                               # the vevs that carry D, given
            for j in core:
                ups[j] = 0.0
        sel, y = ([], []) if core is not None else ([new(0, 1, 1) for _ in range(n)], [new(0, 0.5) for _ in range(n)])
        for j in range(n if core is None else 0):
            rows += [([(j, 1), (sel[j], big)], -np.inf, big), ([(y[j], 1), (sel[j], -0.5)], -np.inf, 0)]
        for a, b in zip(self.p.q, self.p.d0, strict=True):
            if core is None and np.abs(a).max() > 1e-12:
                rows.append(([(y[j], float(a[j])) for j in np.flatnonzero(np.abs(a) > 1e-12)], b - 1e-7, b + 1e-7))
        for e in self.I:
            rows.append(([(j, float(e[j])) for j in np.flatnonzero(e)], margin, np.inf))
        rows += list(extra)
        for f, e in keep:                                                  # ties taken over from another solution
            if (f, e) in self.tie:
                lows[self.tie[f, e]] = 1.0
        R, C, V = zip(*((k, v, a) for k, (it, _, _) in enumerate(rows) for v, a in it), strict=True)
        s = milp(np.array(c), constraints=LinearConstraint(sp.csr_matrix((V, (R, C)), shape=(len(rows), len(c))), [a for _, a, _ in rows], [b for *_, b in rows]), integrality=np.array(ints), bounds=Bounds(lows, ups), options={"time_limit": seconds, "mip_rel_gap": gap})
        if s.x is None:
            return None, s
        return s.x[:n], s

    def cores(self, tries, seed=1):
        """Smallest sets of vevs that alone satisfy the D equations of all the charges (corners of the polytope), found with random costs; {set: how often}."""
        rng, out = np.random.default_rng(seed), Counter()
        for _ in range(tries):
            s = linprog(rng.exponential(size=self.n), A_eq=self.p.q, b_eq=self.p.d0, bounds=[(0, None)] * self.n, method="highs-ds")
            if s.x is not None:
                out[tuple(np.flatnonzero(s.x > 1e-9).tolist())] += 1
        return out

    def leading(self, l, tol=1e-5):
        out = {}
        for f, es in self.T.items():
            v = {e: float(np.dot(e, l)) for e in es}
            u = min(v.values())
            out[f] = [(e, es[e]) for e in es if v[e] < u + tol], u, min([v[e] for e in es if v[e] >= u + tol], default=np.inf)
        return out

    def deepen(self, l, margin, more=5, alone=6):
        """Terms and neutral products of any degree that are cheaper than what the program assumed: number added."""
        k, lead = 0, self.leading(l)
        for f, es in self.T.items():
            u, cuts = lead[f][1], [e for e, _ in lead[f][0]]
            single = len(cuts) < 2                                         # no partner yet: the next ones are listed at any size
            for _ in range(alone if single else more):
                r = self.least(f, l, cuts)
                if not r or r[0] >= u + margin - 1e-5 and not single:
                    break
                k += r[1] not in es
                es.setdefault(r[1], False)
                cuts.append(r[1])
        cuts = []
        for _ in range(more):
            r = self.least(None, l, cuts)
            if not r or r[0] >= margin - 1e-5:
                break
            self.I.append(np.array(r[1]))
            cuts.append(r[1])
            k += 1
        return k

    def load(self, file):
        d = json.load(open(file))
        ex = lambda s: np.bincount([self.names.index(v) for v in s.split()], minlength=self.n)  # noqa: E731
        for f, s in d["deep"]:
            if self.real(f, ex(s)):
                self.T[f].setdefault(tuple(ex(s).tolist()), False)
        have = {tuple(e) for e in self.I}
        self.I += [e for e in map(ex, d["neutral"]) if tuple(e) not in have]

    def seed(self, points, more=4):
        """Terms of any degree that are the cheapest at given sizes and are not multiples of listed ones: every equation gets up to MORE per point."""
        k = 0
        for l in points:
            for f, es in self.T.items():
                low = sorted(es, key=lambda e: float(np.dot(e, l)))
                keep = []
                for e in low:
                    if not any((np.array(q) <= np.array(e)).all() for q in keep):
                        keep.append(e)
                if len(keep) > 6:
                    continue
                for _ in range(more):
                    r = self.least(f, l, keep)
                    if r is None:
                        break
                    es[r[1]] = False
                    keep.append(r[1])
                    k += 1
            r = self.least(None, l)
            if r and not any((np.array(q) <= np.array(r[1])).all() for q in self.I):
                self.I.append(np.array(r[1]))
        return k

    def word(self, e):
        return " ".join(self.names[j] for j in np.repeat(np.arange(self.n), np.array(e, int)))


def main(labels, fields, cache, top, seconds, rounds, out, margin="1"):
    t0 = time.time()
    p = problem(labels, fields, cache, int(top))
    b, margin = Branch(p), float(margin)
    print("terms", len(p.k), "known", int(p.known.sum()), f"misfit {p.worst:.3f}", f"{time.time() - t0:.0f} s", flush=True)
    if os.path.exists(out):
        b.load(out)
    pts = [-np.array(o["tuned"]["vevs"])[:, 0] for o in json.loads((mc.rx.DATA / "relations4_full.json").read_text()) if o["key"] == mc.rx.KEY]
    print("seeded", 0 if os.path.exists(out) else b.seed(pts), {f: len(v) for f, v in b.T.items() if len(v) < 12}, f"{time.time() - t0:.0f} s", flush=True)
    for it in range(int(rounds)):
        l, s = b.program(margin, float(seconds))
        if l is None:
            print(it, "none:", s.message, s.mip_dual_bound, f"{time.time() - t0:.0f} s", flush=True)
            break
        lead = b.leading(l)
        k = b.deepen(l, margin)
        bad = sum(not q for v, _, _ in lead.values() for _, q in v)
        print(it, "leading terms not calculated:", bad, "bound", s.mip_dual_bound, "| carry D:", [b.names[j] for j in np.flatnonzero(l < 1e-6)], "| largest l", round(l.max(), 2), "| added", k, f"{time.time() - t0:.0f} s", flush=True)
        json.dump({"l": dict(zip(b.names, np.round(l, 6).tolist(), strict=True)), "added": k, "leading": {f: {"terms": [[b.word(e), q] for e, q in v], "cost": u, "next": w} for f, (v, u, w) in lead.items()}, "neutral": [b.word(e) for e in b.I],
                   "deep": [[f, b.word(e)] for f, es in b.T.items() for e, q in es.items() if sum(e) + 1 > int(top)]}, open(out, "w"), indent=0)
        if not k:
            break


if __name__ == "__main__":
    main(*sys.argv[1:])
