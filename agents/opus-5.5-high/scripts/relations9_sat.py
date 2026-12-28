# ruff: noqa: E501, E741
r"""Pointed vacua as a problem of logic with exact cuts (task relations-9).  No coefficient is drawn.

Booleans: field k of class 0 is on (S); pair (i, j) is matched; equation F of the class-t singlet X is felt (some product of S has its charge).  Clauses:
  loops    S holds no neutral product                                        (every neutral product vanishes there)
  D = 0    -T lies in the cone of S                                          (Farkas cut: some field on the good side of a wall)
  masses   every heavy pair, class by class, has a product of the fields of S (list up to DEG vevs, then Farkas cuts, any degree)
  F        a felt equation has at least two products; felt equations are at most |S| - rank (S), the number of neutral combinations   (generic coefficients)
The lists of products up to DEG only speed things up: what S does beyond them is asked to integer programmes and returned as a clause, so "none" holds for any degree, except where a programme ran out of time.
"""

import time

import numpy as np
import z3
from relations9_full import Full, another, supports
from scipy.optimize import linprog


def wall(C, S, h):
    """A charge w with w.c >= 0 on S and w.h < 0, or None if h lies in the cone of S."""
    r = C.shape[1]
    z = linprog(h, A_ub=-C[S] if S else None, b_ub=np.zeros(len(S)) if S else None, bounds=[(-1, 1)] * r, method="highs")
    return z.x if z.fun < -1e-7 else None


def outside(C, S, h):
    """Few fields of which at least one must join S for h to enter its cone, or None if h is inside: a wall w (w.h = -1, w.c >= 0 on S) with the least total of its negative values."""
    n, r = C.shape
    o = [k for k in range(n) if k not in set(S)]
    A = np.zeros((n, r + len(o)))
    A[:, :r] = -C[[*S, *o]]
    A[len(S) :, r:] = -np.eye(len(o))
    z = linprog(np.r_[np.zeros(r), np.ones(len(o))], A_ub=A, b_ub=np.zeros(n), A_eq=np.r_[h, np.zeros(len(o))][None], b_eq=[-1], bounds=[(None, None)] * r + [(0, None)] * len(o), method="highs")
    if z.status:
        return None
    return [k for k in range(n) if z.x[:r] @ C[k] < -1e-7]


class Sat:
    def __init__(self, case, deg=6, kinds=None, fs=True, count=0, cap=3000, need=None):
        self.q, self.g = case, Full(case, deg)
        q, g, n = case, self.g, len(case.zero)
        self.n, self.s = n, [z3.Bool(f"s{k}") for k in range(n)]
        self.o, s = z3.Solver(), self.s
        self.o.set("random_seed", 1)
        self.r0 = int(np.linalg.matrix_rank(q.C))
        self.pairs, self.act, self.long = {}, {}, {}
        for m in g.loops:
            self.o.add(z3.Or([z3.Not(s[v]) for v in m]))
        for b, (k, _w, R, S, want) in enumerate(q.blocks):
            if kinds is not None and k not in kinds:
                continue
            a = {(i, j): z3.Bool(f"a{b}_{i}_{j}") for i in R for j in S}
            for i in R:
                self.o.add(z3.PbLe([(a[i, j], 1) for j in S], 1))
            for j in S:
                self.o.add(z3.PbLe([(a[i, j], 1) for i in R], 1))
            self.o.add(z3.PbGe([(v, 1) for v in a.values()], want))
            for (i, j), v in a.items():
                sup = g.mass[b, i, j]
                if sup and len(sup[0]) == 0:
                    continue
                far = z3.Bool(f"far{b}_{i}_{j}")                                # a product longer than the list
                self.o.add(z3.Implies(v, z3.Or([far, *(z3.And([s[x] for x in m]) for m in sup[:cap])])))
                self.pairs[b, i, j] = v, far
        if fs:
            for X, ms in g.F.items():
                e = self.act[X] = z3.Bool(f"f{X}")
                for m in supports(ms)[:cap]:
                    self.o.add(z3.Or([e, *(z3.Not(s[v]) for v in m)]))
                if len(ms) > 120:
                    self.long[X] = None
                    continue
                far = self.long[X] = z3.Bool(f"g{X}")
                z = []
                for a, m in enumerate(ms):
                    z.append(z3.Bool(f"z{X}_{a}"))
                    self.o.add(*(z3.Implies(z[-1], s[v]) for v in np.flatnonzero(m)))
                for a, m in enumerate(ms):
                    self.o.add(z3.Or([far, *(z3.Not(s[v]) for v in np.flatnonzero(m)), *(z[b] for b in range(len(ms)) if b != a)]))
            if count is not None:
                self.o.add(z3.PbGe([(v, 1) for v in s] + [(z3.Not(e), g.many[X]) for X, e in self.act.items()], self.r0 - count + sum(g.many[X] for X in self.act)))
        self.kinds, self.fs, self.count = kinds, fs, count

    def cuts(self, S):
        """Clauses that S breaks."""
        q, C, s, out = self.q, self.q.C, self.s, []
        T = -q.T.astype(float)
        w = outside(C, S, T / np.abs(T).max())
        if w is not None:
            out.append(z3.Or([s[k] for k in w]))
        # one charge y positive on all of S, or a neutral product
        z = linprog(np.zeros(C.shape[1]), A_ub=-C[S], b_ub=-np.ones(len(S)), bounds=[(None, None)] * C.shape[1], method="highs")
        if z.status == 2:
            u = linprog(np.ones(len(S)), A_eq=np.r_[C[S].T.astype(float), np.ones((1, len(S)))], b_eq=np.r_[np.zeros(C.shape[1]), 1], bounds=[(0, None)] * len(S), method="highs-ds")
            m = [k for k, v in zip(S, u.x, strict=True) if v > 1e-9]
            out.append(z3.Or([z3.Not(s[k]) for k in m]))
            return out                                                          # products are finite in number only without loops
        for (b, i, j), (v, far) in self.pairs.items():
            if z3.is_true(self.m.eval(v)) and z3.is_true(self.m.eval(far)):
                h = -q.f[i] - q.f[j]
                if (inside := wall(C, S, h / max(1, np.abs(h).max())) is None) and q.product(h, S) is not None:
                    continue
                w = None if inside else outside(C, S, h / max(1, np.abs(h).max()))
                far_ = w if w is not None else [k for k in range(self.n) if k not in S]
                out.append(z3.Or([z3.Not(v), z3.Not(far), *(s[k] for k in far_)]))
        for X, e in self.act.items():
            h, off = -q.f[X], [k for k in range(self.n) if k not in S]
            ms = self.g.F[X]
            ins = ms[~(ms[:, off] > 0).any(1)] if len(ms) else ms
            if len(ins) > 1 and z3.is_true(self.m.eval(e)):
                continue
            if not len(ins) and wall(C, S, h / max(1, np.abs(h).max())) is not None:
                continue
            a = ins[0][S] if len(ins) else q.product(h, S)
            if a is None or a.sum() < 2:
                continue
            m = [k for k, v in zip(S, a, strict=True) if v]
            if not z3.is_true(self.m.eval(e)):
                out.append(z3.Or([e, *(z3.Not(s[k]) for k in m)]))
            if len(ins) < 2 and not another(C[S], h, a):
                out.append(z3.Or([*(z3.Not(s[k]) for k in m), *(s[k] for k in range(self.n) if k not in S)]))
        return out

    def run(self, seconds=120, rounds=2000, log=False):
        t0 = time.time()
        for k in range(rounds):
            left = seconds - (time.time() - t0)
            if left <= 0:
                return "undecided", None, k
            self.o.set("timeout", int(1000 * left))
            r = self.o.check()
            if r != z3.sat:
                return ("none" if r == z3.unsat else "undecided"), None, k
            self.m = self.o.model()
            S = [k for k in range(self.n) if z3.is_true(self.m.eval(self.s[k]))]
            c = self.cuts(S)
            if log and k % log == 0:
                print("   round", k, "S", len(S), "cuts", len(c), round(time.time() - t0, 1), flush=True)
            if not c:
                return "found", S, k
            self.o.add(*c)
        return "undecided", None, rounds


def report(q, S, g):
    felt = [X for X in g.F if (a := q.product(-q.f[X], S)) is not None and a.sum() > 1]
    return {"S": len(S), "rank": int(np.linalg.matrix_rank(q.C[S])), "of": int(np.linalg.matrix_rank(q.C)), "felt F": sum(g.many[X] for X in felt), "short": [z for z in q.ranks(S) if z[2] < z[3]]}
