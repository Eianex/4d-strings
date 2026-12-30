# ruff: noqa: E501, E741
r"""CORE-64: M56 with the neutral field 25 on, and the other way to a light charm quark (report core-charm56.md, R11960 to R11979)

coupling   exact coefficients of every up, down and lepton term with one value (engine of m30_quartic), and the value for Q u H 25 in closed form
parity     the parities that make the three extra d pairs odd: is 25 even?  D = 0 for the whole group with 25 on, forces left
flat       25 on, D = 0 by charges, and no F equation of W to four fields with one term alone: integer programme for the 192 parities, and for every matter parity of M56
tree       the same by cases, one line for every step (one parity; the others are its images under the hidden SU(2) x SU(2) x SU(3))
mix        the other way: the light H_u is a mixture of the pair 182, 183 of the top and the single doublet 102 (or 100), with the value 111 (or 110); sets with an R symmetry that keeps W = 0 at every order
points     points with D = 0 and F = 0 (W to four fields, exact coefficients) of these sets: charm / top as the value 26 is lowered; forces left, orders of all masses
stored     the stored sets of core_forces_51.json (count from 0): the same test to all orders where an R symmetry is left (5 and 10)
light      orders of the masses of the light particles and of V_tb once the extra pairs are taken out, for the stored sets, one set with 197 and those of mix
set5       stored set 5 with the Higgs pair 60, 18: top, bottom and tau with one value and the same exact coefficient, second family with three
set6       stored set 6, Higgs pair 182, 212: F equations, points with D = F = 0 to four fields, forces, mass tables
down       which values give a first down mass to the doublet of the top
Values: X = |field|^2 in the units of few_values (D = 0: sum X p = -A / 12); one more value in a term costs lambda / (2 pi) g sqrt(X) / (2 pi), g^2 = 4 pi / 24.
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_charm56.py <command> [OUT.json]
"""
import itertools
import json
import os
import sys
import warnings
from collections import Counter
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, least_squares, linprog, milp

G0 = (4 * np.pi / 24)**.5
ETA = G0 / (2 * np.pi)


@lru_cache(None)
def string():
    from core_forces import load
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    D = load("m43_shift.json")
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    return build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))


class Exact:
    """Three- and four-field coefficients of W in units of g and g^2 sqrt(alpha'), in the basis of the two copies where every picture change uses one plane."""

    def __init__(self, M):
        import m30_engine as eng
        from sixth_susy_engine import ST
        args, sys.argv = sys.argv, [sys.argv[0], os.devnull]             # m30 programs read sys.argv
        import m30_fine
        sys.argv = args
        R = ST.Lx.R
        S = R[np.abs(R @ ST.x - 1 / 6) < 1e-6]
        A, B = np.round(S @ S.T).astype(int), np.round(eng.S6 @ eng.S6.T).astype(int)
        p = next(p for p in itertools.permutations(range(6)) if (A[np.ix_(p, p)] == B).all())
        m30_fine.FineQ.M, m30_fine.FineQ.perm = M, np.arange(len(M.P))
        q = self.q = m30_fine.FineQ(SimpleNamespace(P=M.P, q=M.k @ np.linalg.pinv(S[list(p)]) @ eng.S6, H=M.h, gauge=M.g, k=M.K))
        self.cb, self.cp, self.cm = q.co(q.b1), q.co(q.fp), q.co(q.fm)
        sp, sm = self.cp[0] - self.cb[0], self.cm[0] - self.cb[0]
        self.ep, self.em = np.array([q.eps(sp, x) for x in self.cb]), np.array([q.eps(sm, x) for x in self.cb])

    def __call__(self, *t):
        t, q = [int(i) for i in t], self.q
        i, j, k = t[:3]
        if len(t) == 3:
            return complex(self.ep[i] * self.em[j] * q.eps(self.cp[i], self.cm[j]) * q.eps(self.cp[i] + self.cm[j], self.cb[k]))
        v, pole = q.lam(*t)
        assert not pole
        return complex(v * self.ep[i] * self.em[j] / (2 * np.pi))


class Case:
    """M56 with its fields, hidden groups and the 192 good parities."""

    def __init__(self):
        from core_forces import Group
        from core_pairs import Copies
        from sixth_shifts_right import PLANE, R
        M = self.M = string()
        self.a, self.N, self.G, self.c = M.at, M.at["N"], Group(M), Copies(M.P, M.K)
        self.d4 = next(i for i, (n, _) in enumerate(M.al) if n == "D4")
        self.free = np.array([i for i in self.N if np.abs(M.al[self.d4][1] @ M.P[i]).max() < 1e-6])
        self.X, self.w = np.c_[M.P, M.k, M.h], M.P.shape[1]
        self.rows = np.array([np.r_[np.zeros(self.w), R[i], -np.eye(3)[a]] for a, p in enumerate(PLANE) for i in p])   # one more picture change
        self.goal = np.r_[np.zeros(self.w + 8), 1, 1, 1]
        self.hid = [(f"{n}.{i}", s) for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw)]

    def __getitem__(self, i):
        q = [f"{n}{tuple(np.round(self.M.P[i] @ s.T).astype(int).tolist())}" for n, s in self.hid if np.abs(self.M.P[i] @ s.T).max() > .1]
        return self.c(i) + "".join("[" + x + "]" for x in q)

    @lru_cache(None)                                                   # noqa: B019
    def parities(self):
        from sixth_susy_parity import parities
        _, X, Z = parities(self.M)
        return [((X @ z % 2).astype(bool), z.tolist()) for z in Z]

    @lru_cache(None)                                                   # noqa: B019
    def good(self):
        """Parities with every d odd, one heavy up, no U(1) left on matter by charges, every pair with a mass allowed (the 192 of core-forces)."""
        from low_ky_pass import left
        from m43_shift_screen import rule
        from sixth_lattices_parity import neutral_doublets
        from sixth_susy_parity import Even, pairs
        M, a, seen, out = self.M, self.a, {}, []
        known = np.concatenate([a[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
        for o, z in self.parities():
            if o[a["d"]].all() and o[a["~d"]].all():
                seen.setdefault((o[self.N].tobytes(), o[known].tobytes()), (o, z))
        for o, z in seen.values():
            v = Even(M, o, [])
            if len(v.p) and v.solvable():
                v = v.prepare()
                if rule(M, o) == "one" and not left(v)[1] and not sum(x[3] for x in pairs(v, o) + neutral_doublets(v, o)):
                    out.append((o, z))
        return len(seen), out

    def classes(self, P):
        """{even neutral fields without SO(8): [(odd, z)]}"""
        out = {}
        for o, z in P:
            out.setdefault(tuple(self.free[~o[self.free]].tolist()), []).append((o, z))
        return dict(sorted(out.items()))

    def few(self, o, whole=True, on=(), off=(), clash=False, deg=4):
        from core_forces import charges
        from few_values_ilp import Few
        from guarded_build_sets import Fields
        W = Few(self.M, Fields(self.M, o), o, [self.d4] if whole else [], deg=deg, clash=clash, off=off)
        W.directions = lambda x: charges(self.M, np.array(x))
        for f in on:
            W.add({W.at[f]: 1}, 1, np.inf)
        return W

    def terms(self, o, on, top):
        from guarded_build_sets import Fields
        from m33_orders import Terms
        return Terms(Fields(self.M, o), list(on), top)

    def lattice(self, on):
        """t -> is t in the lattice of the charges of the values `on` and of the picture changes?  If not, a symmetry that leaves every value whole forbids it at every order."""
        from asym_planes_scan import basis
        B = basis(np.vstack([self.X[list(on)], self.rows]))
        inv = np.linalg.pinv(B)

        def f(t):
            y = t @ inv
            return bool(np.abs(y @ B - t).max() < 1e-5 and np.abs(y - np.round(y)).max() < 1e-4)
        return f

    def split(self, o, on):
        """order of the R symmetry left (1: none, 0: continuous), even neutral fields that it leaves whole, fields whose F it allows."""
        f, E = self.lattice(on), [int(i) for i in self.free if not o[i]]
        return next((k for k in range(1, 200) if f(k * self.goal)), 0), [x for x in E if f(self.X[x])], [x for x in E if f(self.goal - self.X[x])]

    def least(self, on, x=None, top=60):
        """Least product of the values in front of x (or alone): {field: power}; None: there is none to `top` fields."""
        t = self.goal - (0 if x is None else self.X[x].reshape(-1, len(self.goal)).sum(0))
        A = np.c_[self.X[on].T, self.rows.T]
        U = np.linalg.svd(np.c_[A, t], full_matrices=False)
        U, n = U[0][:, U[1] > 1e-8].T, len(on)
        c = np.r_[np.ones(n), np.zeros(len(self.rows))]
        z = milp(c, constraints=[LinearConstraint(U @ A, U @ t - 1e-6, U @ t + 1e-6), LinearConstraint(c[None], max(3 - (0 if x is None else np.size(x)), 0), top)], integrality=np.ones(len(c)), bounds=Bounds(0, top), options={"time_limit": 60})
        assert z.status in (0, 2), z.status
        return None if z.x is None else {on[i]: int(round(z.x[i])) for i in range(n) if z.x[i] > .5}

    def rank(self, S0, S1, T, tops=(2, 4, 5, 6)):
        """Generic rank of dF over the fields S0, terms of up to `top` values besides the varied one (coefficients drawn, seed 1); T: Terms of the values that are on."""
        r = np.random.default_rng(1)
        val, co, out = {f: r.normal() + 1j * r.normal() for f in T.on.tolist()}, {}, {}
        for top in tops:
            J = np.zeros((len(S1), len(S0)), complex)
            for i, j in itertools.product(range(len(S1)), range(len(S0))):
                for ms in T.coupled((S1[i], S0[j]), top=top).values():
                    for m in ms:
                        k = tuple(sorted((S1[i], S0[j], *m)))
                        co.setdefault(k, r.normal() + 1j * r.normal())
                        J[i, j] += co[k] * k.count(S0[j]) * np.prod([val[f] for f in m])
            out[top] = int(np.linalg.matrix_rank(J, tol=1e-8))
        return out


def coupling():
    C = Case()
    M, a, W = C.M, C.a, Exact(C.M)
    T, worst, n = C.terms(np.zeros(len(M.P), bool), a["N"], 1), 0, 0
    for nm, A, B, H in (("up", "Q+", "u", "Hu-"), ("down", "Q-", "d", "L+"), ("lepton", "L-", "e", "L+")):
        for t in itertools.product(a[A], a[B], a[H]):
            for k, ms in T.coupled(t).items():
                for m in ms:
                    v = W(*t, *m)
                    q = [W(*p) for p in itertools.permutations((*t, *m))]
                    worst, n = max(worst, max(abs(x - v) for x in q)), n + len(q)
                    print(nm, *[C[i] for i in t], "| value", *[C[i] for i in m], f"| |lambda| / 2 pi = {abs(v):.5f}" if k else "| first order, |C| = 1")
    from scipy.special import gamma
    print("orderings of the fields tried", n, "; largest change of a coefficient", f"{worst:.1e}")
    print("Q u H 25: |lambda| =", 2 * np.pi * abs(W(220, 132, 182, 25)), "; pi (Gamma(1/3) / Gamma(2/3))^3 / sqrt 6 =", np.pi * (gamma(1 / 3) / gamma(2 / 3))**3 / 6**.5)


def parity():
    from core_forces import acting
    C = Case()
    P = C.parities()
    n, good = C.good()
    print("matter parities of M56", len(P), "; 25 even in", sum(not o[25] for o, _ in P))
    print("different ones with the three extra d pairs odd", n, "; that pass the rest", len(good), "; 25 even in", sum(not o[25] for o, _ in good))
    K = C.classes(good)
    print("even neutral fields without SO(8): different sets", len(K), "of", {len(k) for k in K}, "fields, parities for each", {len(v) for v in K.values()})
    for k, l in K.items():
        for seed in range(20):
            e, x = C.G.solve(np.array(k), seed=seed)
            if e < 1e-24 and abs(x[25]) > .1:
                break
        r, L, gen = C.G.left(x)
        print("   D = 0 for the whole group with 25 on: violation", f"{e:.0e}", "X25", round(abs(x[25])**2, 2), "; forces left", r, "; ours, all that act on ordinary matter", acting(C.M, C.G, L, gen), "; parities", len(l), flush=True)


def flat():
    C = Case()
    good = C.good()[1]
    for whole in (True, False):
        S = {}
        for o, z in good:
            S.setdefault(tuple(x for x in C.N if not o[x] and (whole is False or x in C.free)), (o, z))
        t = Counter((C.few(o, whole, (25,)).solve({0: 0.}, 60)[0], C.few(o, whole).solve({0: 0.}, 60)[0]) for o, _ in S.values())
        print("SO(8) whole" if whole else "SO(8) free to break", "| different sets of even neutral fields", len(S), "| (with 25, without) 0 = there is one, 2 = none:", dict(t), flush=True)
    t = Counter()
    ok = {tuple(C.free[~o[C.free]].tolist()) for o, _ in good}
    for k, l in C.classes(C.parities()).items():
        o = l[0][0]
        d = {int((~q[C.a["~d"]]).sum()) for q, _ in l}
        t[f"even extra d pairs {sorted(d)}", "among the 192" if k in ok else "not", "25 possible" if C.few(o, True, (25,)).solve({0: 0.}, 60)[0] == 0 else "25 impossible"] += len(l)
    print("every matter parity of M56, SO(8) whole:", *sorted(t.items()), sep="\n   ")


def tree():
    C = Case()
    M, A = C.M, C.G.anom
    k, l = next(iter(C.classes(C.good()[1]).items()))
    F = C.few(l[0][0]).F

    def d_zero(E, need, one=None, off=None):
        P = M.P[E].T
        U = np.linalg.svd(np.c_[P, A], full_matrices=False)
        U = U[0][:, U[1] > 1e-6].T
        b = [(.01 if f in need or f == one else 0, 0 if f == off else None) for f in E]
        return linprog(np.zeros(len(E)), A_eq=U @ P, b_eq=-U @ A / 12, bounds=b).status == 0

    def go(E, need, d):
        p = "   " * d
        E = [f for f in E if d_zero(E, need, one=f)]
        if not set(need) <= set(E):
            return print(p, "D = 0 is impossible")
        new = {f for f in E if f not in need and not d_zero(E, need, off=f)}
        if new:
            print(p, "D = 0 needs on:", *[C[f] for f in sorted(new)])
        need = need | new
        L = {x: [set(m) for m in ms if set(m) <= set(E)] for x, ms in F.items()}
        for x, ms in L.items():
            if len(ms) == 1 and ms[0] <= need:
                return print(p, "F of", C[x], "=", " x ".join(C[f] for f in sorted(ms[0])), "alone, all of them needed: IMPOSSIBLE")
        for x, ms in L.items():
            if len(ms) == 1 and len(ms[0] - need) == 1:
                f = next(iter(ms[0] - need))
                print(p, "F of", C[x], "=", " x ".join(C[f] for f in sorted(ms[0])), "alone, so off:", C[f])
                return go([y for y in E if y != f], need, d)
        f = Counter(f for ms in L.values() if len(ms) == 1 for f in ms[0] - need).most_common(1)[0][0]
        print(p, "case", C[f], "on")
        go(E, need | {f}, d + 1)
        print(p, "case", C[f], "off")
        go([y for y in E if y != f], need, d + 1)
    print("25 on; even neutral fields", len(k))
    go(list(k), {25}, 0)


def needs(C, o, k):
    """The three things on: value of the charm term, H_u single x L-type, H_u pair x L-type (two values)."""
    h = next(int(i) for i in (100, 102) if not o[i])
    T, L = C.terms(o, k, 3), [int(i) for i in C.a["L+"] if not o[i]]
    g = lambda *H: {t for i in H for x in L for m, ms in T.coupled((i, x)).items() if m < 3 for t in ms}     # noqa: E731
    return h, [{({100: 110, 102: 111}[h],)}, g(h), g(182, 183)]


def mix(path):
    C, out = Case(), []
    for n, (k, l) in enumerate(C.classes(C.good()[1]).items()):
        o, z = l[0]
        h, Q = needs(C, o, k)
        W = C.few(o, clash=True)
        for q in Q:
            W.need([m for m in q if set(m) <= set(W.C)])
        if n:
            print("class", n, "single doublet", C[h], "status", W.solve({0: 0.}, 60)[0], flush=True)
            continue
        for q in range(60):                                              # every least set: cut the monomials of the values alone, then the set itself
            r = W.least(limit=60, steps=60)
            if not r["X"]:
                print("no more sets, status", r["status"])
                break
            on = sorted(r["X"])
            R, S0, S1 = C.split(o, on)
            m = None if R != 1 else C.least(on)
            print(q, "single doublet", C[h], "|", r["values"], "values, free", r["free"], "least number proved", r["proved"], "| order of the R symmetry left", R, "| least term of W with these values alone", m, "|", on, flush=True)
            if R != 1:
                T = C.terms(o, on, 6)
                out.append({"z": z, "on": on, "free": r["free"], "whole under R": S0, "F allowed": S1, "rank of dF, terms to (values)": C.rank(S0, S1, T)})
                print("    fields whole under R", len(S0), "; F equations allowed", len(S1), "; generic rank of dF by number of values", out[-1]["rank of dF, terms to (values)"], flush=True)
            W.add({W.at[f]: 1 for f in m or on}, -np.inf, len(m or on) - 1)
    json.dump({"string": "M56", "sets": out}, open(path, "w"), indent=0)


class Point:
    """D = 0 and F = 0 with W to four fields and exact coefficients, on the values `on`."""

    def __init__(self, C, W, o, on, S0, S1):
        self.C, self.o, self.on, self.ix, k = C, o, on, {f: i for i, f in enumerate(on)}, len(on)
        self.W = W
        self.T = C.terms(o, on, 7)
        self.F = [[(m, W(x, *m) * ETA**(len(m) - 2)) for ms in self.T.coupled((x,), top=3).values() for m in ms] for x in S1]
        self.F = [f for f in self.F if f]
        P = C.M.P[on]
        U = np.linalg.svd(np.c_[P.T, C.G.anom], full_matrices=False)
        U = U[0][:, U[1] > 1e-6].T
        self.H, self.b, self.k = U @ P.T, -U @ C.G.anom / 12, k
        assert not any(m[np.ix_(on, on)].any() for m in C.G.E.values())    # no hidden root joins two values: the other D terms vanish

    def val(self, p, x):
        return sum(c * np.prod([x[self.ix[f]] for f in m]) for m, c in p)

    def res(self, v):
        x = v[:self.k] + 1j * v[self.k:]
        f = np.array([self.val(p, x) for p in self.F])
        return np.r_[self.H @ np.abs(x)**2 - self.b, f.real, f.imag]

    def poly(self, F, top):
        return [(m, self.W(*F, *m) * ETA**(len(F) + len(m) - 3)) for ms in self.T.coupled(F, top=top).values() for m in ms]

    def solve(self, target=None, start=None, seed=0):
        """target: {field: X} asked for."""
        def f(v):
            x = v[:self.k]**2 + v[self.k:]**2
            return np.r_[self.res(v), [np.log(max(x[self.ix[q]], 1e-30) / t) for q, t in (target or {}).items()]]
        v = np.random.default_rng(seed).normal(size=2 * self.k) if start is None else start
        s = least_squares(f, v, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        return 2 * s.cost, s.x


def points(path):
    from core_forces import acting
    C = Case()
    W, a = Exact(C.M), C.a
    D = json.load(open(path))
    P = {tuple(z): o for o, z in C.good()[1]}
    for n, r in enumerate(D["sets"]):
        o, on = P[tuple(r["z"])], r["on"]
        p = Point(C, W, o, on, r["whole under R"], r["F allowed"])
        h = next(int(i) for i in (100, 102) if not o[i])
        L = next(int(i) for i in a["L+"] if not o[i] and p.poly((182, int(i)), 2))
        R = [p.poly((i, L), 2) for i in (h, 182)]
        Y = {(i, j): [p.poly((q, u, H), 1) for H in (h, 182)] for i, q in enumerate(a["Q+"]) for j, u in enumerate(a["u"])}

        def up(v, p=p, R=R, Y=Y):
            x = v[:p.k] + 1j * v[p.k:]
            q = np.array([p.val(t, x) for t in R])
            B = np.array([q[1], -q[0]]) / np.linalg.norm(q)               # massless mixture of the single doublet and 182
            return np.linalg.svd(np.array([[sum(b * p.val(t, x) for b, t in zip(B, Y[i, j], strict=True)) for j in range(3)] for i in range(3)]), compute_uv=False), np.abs(B)
        rows = []
        for t in (None, 1., .1, .01, 1e-3, 1e-4, 1e-5):                      # the value 26 lowered by hand
            best = None
            for seed in range(10):
                e, v = p.solve(None if t is None else {26: t}, seed=seed)
                X = v[:p.k]**2 + v[p.k:]**2
                if e < 1e-24 and X.min() > 1e-9:
                    s, B = up(v)
                    if best is None or X.max() < max(best["X"].values()):
                        best = {"X26": float(X[p.ix[26]]), "violation": float(e), "up masses / (g v)": s.tolist(), "charm / top": float(s[1] / s[0]), "light H_u: single, 182": B.tolist(), "X": dict(zip(on, X.tolist(), strict=True)), "v": v.tolist()}
            if best:
                rows.append(best)
                print("set", n, len(on), f"X26 {best['X26']:.1e} | charm / top {best['charm / top']:.4f} | top / g {s_(best):.3f} | share of the single doublet {best['light H_u: single, 182'][0]:.4f} | largest X {max(best['X'].values()):.1f} | violation {best['violation']:.0e}", flush=True)
        r["points"] = rows
        if rows:
            z = np.zeros(len(C.M.P), complex)
            v = np.array(rows[-1]["v"])
            z[on] = v[:p.k] + 1j * v[p.k:]
            g, K, gen = C.G.left(z)
            r["forces left; ours, acting on ordinary matter"] = [g, *acting(C.M, C.G, K, gen)]
            print("    forces left", g, "; ours and all that act on ordinary matter", r["forces left; ours, acting on ordinary matter"][1:], flush=True)
    json.dump(D, open(path, "w"), indent=0)


def s_(b):
    return b["up masses / (g v)"][0]


def orders(C, o, on, top=6):
    """Mass tables: least number of values; '-' forbidden to all orders by the symmetries that the values leave."""
    f, T, a = C.lattice(on), C.terms(o, on, top), C.a
    ev, od = (lambda s: [int(i) for i in a[s] if not o[i]]), (lambda s: [int(i) for i in a[s] if o[i]])
    for nm, A, B, H in (("H_u x L-type", ev("Hu-"), ev("L+"), (None,)), ("up", od("Q+"), od("u"), ev("Hu-")), ("down", od("Q-"), od("d"), ev("L+")), ("lepton", od("L-"), od("e"), ev("L+")), ("extra d", od("d"), od("~d"), (None,))):
        print("  ", nm, "(columns", *[C.c(j) for j in B], ")")
        for h, i in itertools.product(H, A):
            t = [(i, j) if h is None else (i, j, h) for j in B]
            r = ["-" if not f(C.goal - C.X[list(x)].sum(0)) else str(T.least(x) if T.least(x) is not None else f">{top}") for x in t]
            if set(r) != {"-"}:
                print("      ", *([C.c(h)] if h is not None else []), C.c(i), ":", *r)


def tables(path, n, k=-1):
    C = Case()
    r = json.load(open(path))["sets"][int(n)]
    o = {tuple(z): o for o, z in C.good()[1]}[tuple(r["z"])]
    print("set", n, [C[f] for f in r["on"]])
    if r["points"]:
        print("X", {k: round(x, 5) for k, x in r["points"][int(k)]["X"].items()})
    orders(C, o, r["on"])


def stored():
    from core_forces import load
    C = Case()
    P, W = {tuple(z): o for o, z in C.parities()}, Exact(C.M)
    S = [q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"]]
    for n, q in enumerate(S):
        on, o = sorted(map(int, q["X"])), P[tuple(q["z"])]
        R, S0, S1 = C.split(o, on)
        print("stored set", n, len(on), "values | order of the R symmetry left", R, "| least term of W with the values alone", None if R != 1 else C.least(on), "| 25 on", 25 in on, flush=True)
        if R == 1:
            continue
        T = C.terms(o, on, 7)
        p = Point(C, W, o, on, S0, S1)
        print("    fields whole under R", len(S0), "(25 among them:", 25 in S0, "); F equations allowed", len(S1), "; generic rank of dF by number of values", C.rank(S0, S1, T))
        print("    least number of values in F:", {C[x]: T.least((x,)) or sum((C.least(on, x) or {}).values()) or "none to 60" for x in S1})
        e, v = p.solve()
        print("    D = 0 violation", f"{e:.0e}", "; no term of F to four fields:", not p.F, "; X", dict(zip(on, np.round(v[:p.k]**2 + v[p.k:]**2, 3).tolist(), strict=True)))
        print("    charm, Q 220 x u 140 x H 182 times", [[C[f] for f in m] for m in T.coupled((220, 140, 182), top=4).get(4, [])])
        orders(C, o, on)


def down():
    C = Case()
    k, l = next(iter(C.classes(C.good()[1]).items()))
    o, a = l[0][0], C.a
    T = C.terms(o, k, 1)
    for q, d, h in itertools.product(a["Q-"], a["d"], a["L+"]):
        if not o[h]:
            for m in T.coupled((q, d, h)).get(1, []):
                print("one value:", C[q], "x", C[d], "x", C[h], "x", C[m[0]], "| partner of the top" if q == 269 else "")
    h, Q = needs(C, o, k)
    for tag, on, off, mixed in (("197 on", (197,), (), 0), ("197 on, 267 and 268 off", (197,), (267, 268), 0), ("267 and 268 off", (), (267, 268), 0), ("197 on with the charm mixture", (197,), (), 1)):
        W = C.few(o, True, on, off, clash=True)
        for q in Q if mixed else ():
            W.need([m for m in q if set(m) <= set(W.C)])
        r = W.least(limit=60, steps=60)
        print(tag, "->", r["X"] and (r["values"], sorted(r["X"]), "order of the R symmetry left", C.split(o, sorted(r["X"]))[0], "least term of W", C.least(sorted(r["X"]))), "" if r["X"] else f"status {r['status']}", flush=True)


def light(path):
    """Orders of the masses of the light particles: least number of values of each entry (charges and picture changes), coefficients drawn, value = 1e-3^number; the heavy fields are taken out exactly."""
    import mpmath as mp
    from core_forces import load
    mp.mp.dps, C = 150, Case()
    E, a, M = mp.mpf(10)**-3, C.a, C.M
    P = {tuple(z): o for o, z in C.parities()}
    S = [(f"stored {n}", q["z"], sorted(map(int, q["X"]))) for n, q in enumerate(q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"])]
    S += [("197 on", C.good()[1][0][1], [26, 46, 66, 73, 76, 111, 121, 162, 191, 197, 199, 265, 268, 283, 308])]
    S += [(f"mix {n}", q["z"], q["on"]) for n, q in enumerate(json.load(open(path))["sets"])]
    root = M.P[269] - M.P[270]
    part = {int(j): next(int(i) for i in a[A] if np.abs(M.P[i] - M.P[j] - s * root).max() < 1e-6 and np.abs(C.X[i, C.w:] - C.X[j, C.w:]).max() < 1e-6) for A, B, s in (("Q-", "Q+", 1), ("L-", "L+", 1), ("L-", "L+", -1)) for j in a[B] if any(np.abs(M.P[i] - M.P[j] - s * root).max() < 1e-6 for i in a[A])}
    lg = lambda x: float(mp.log10(abs(x)) / -3) if x else np.inf         # noqa: E731
    mat = lambda A, B, f: mp.matrix([[f(i, j) for j in B] for i in A])          # noqa: E731
    for n, z, on in S:
        o, r = P[tuple(z)], np.random.default_rng(3)
        ev, od = (lambda s, o=o: [int(i) for i in a[s] if not o[i]]), (lambda s, o=o: [int(i) for i in a[s] if o[i]])

        @lru_cache(None)
        def w(*t, on=on, r=r):
            m = C.least(on, list(t))
            return mp.mpf(0) if m is None else mp.mpf(r.uniform(.5, 1.5) * r.choice([-1, 1])) * E**sum(m.values())

        def null(A):
            """light combinations of the rows of A (rows x columns)"""
            U, s, _ = mp.svd_r(A, full_matrices=True)
            k = sum(1 for i in range(len(s)) if s[i] > mp.mpf(10)**-100)
            return U[:, k:].T, [round(lg(s[i]), 1) for i in range(k)]
        Hu, Hd, Q, u, d, D, L, e = ev("Hu-"), ev("L+"), od("Q+"), od("u"), od("d"), od("~d"), od("L+"), od("e")
        mH = mat(Hu, Hd, w)
        (NU, h1), (ND, _) = null(mH), null(mH.T)
        (Nd, h2), (Nl, h3) = null(mat(d, D, w)), null(mat(L, od("Hu-"), w))
        print(n, "| order of the R symmetry left", C.split(o, on)[0], "| masses of the extra pairs in numbers of values: H", h1, "extra d", h2, "L", h3, "| light H_u, H_d, d, L:", NU.rows, ND.rows, Nd.rows, Nl.rows)

        def pure(N, F):
            """basis of the light doublets, one per leading field"""
            N, c = N.copy(), []
            for i in range(N.rows):
                j = max((j for j in range(N.cols) if j not in c), key=lambda j: abs(N[i, j]))
                c.append(j)
                for k in range(N.rows):
                    N[k, :] = N[k, :] / N[k, j] if k == i else N[k, :] - N[i, :] * (N[k, j] / N[i, j])
            return [(C.c(F[j]), {F[k]: N[i, k] for k in range(N.cols)}) for i, j in enumerate(c)]

        def yuk(A, B, NA, NB, h):
            Y = mp.matrix(len(A), len(B))
            for H, c in h.items():
                Y += c * mat(A, B, lambda i, j, H=H, w=w: w(i, j, H))      # noqa: B023
            Y = Y if NB is None else Y * NB.T
            Y = Y if NA is None else NA * Y
            U, s, _ = mp.svd_r(Y)
            return U, [abs(round(lg(x), 1)) if x > mp.mpf(10)**-100 else "zero" for x in s]
        up = [(nm, *yuk(Q, u, None, None, h)) for nm, h in pure(NU, Hu)]
        for nm, _, s in up:
            print("    H_u along", nm, ": up masses", s)
        for nm, h in pure(ND, Hd):
            U, s = yuk([part[q] for q in Q], d, None, Nd, h)
            _, l = yuk([part[x] for x in L], e, Nl, None, h)
            print("    H_d along", nm, ": down masses", s, "; lepton masses", l, "; the heaviest down with the top:", *[f"V_tb {'zero' if (x := lg(mp.fsum(U[i, 0] * V[i, 0] for i in range(3)))) > 25 else f'~ value^{abs(round(x, 1))}'} ({t})" for t, V, _ in up], flush=True)


def set6():
    """Stored set 6 (no R symmetry, 21 values): least order of W and of every F equation, directions of the values that D = 0 leaves, mass tables."""
    from core_forces import load
    C = Case()
    q = [q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"]][6]
    on, o = sorted(map(int, q["X"])), {tuple(z): o for o, z in C.parities()}[tuple(q["z"])]
    print("X", {C[f]: round(x, 3) for f, x in sorted((int(f), x) for f, x in q["X"].items())})
    print("least term of W with the values alone", C.least(on), "| free directions of D = 0:", len(on) - np.linalg.matrix_rank(np.c_[C.M.P[on], ]))
    R, S0, S1 = C.split(o, on)
    F = {x: C.least(on, x) for x in S1}
    print("fields", len(S0), "; F equations that the charges allow", len(S1), "; with a term to 60 fields", sum(m is not None for m in F.values()))
    for x, m in F.items():
        if m:
            print("   F of", C[x], ":", sum(m.values()), "values", {C[f]: k for f, k in m.items()})
    S1 = [x for x in S1 if F[x]]
    p, T = Point(C, Exact(C.M), o, on, S0, S1), C.terms(o, on, 5)
    print("rank of dF over the even fields, terms to (values)", C.rank(S0, S1, T, (2, 4, 5)), "of", len(S1), "; equations with terms to four fields", [len(f) for f in p.F])
    for seed in range(4):
        e, v = p.solve(seed=seed)
        x = v[:p.k]**2 + v[p.k:]**2
        print("D = F = 0 to four fields: violation", f"{e:.0e}", "X", dict(zip(on, np.round(x, 5).tolist(), strict=True)))
    z = np.zeros(len(C.M.P), complex)
    z[on] = v[:p.k] + 1j * v[p.k:]
    from core_forces import acting
    g, K, gen = C.G.left(z)
    print("forces left", g, "; ours, acting on ordinary matter", acting(C.M, C.G, K, gen), flush=True)
    orders(C, o, on, 5)


def set5():
    """Stored set 5 with the Higgs pair 60, 18: terms of the third family with exact coefficients at a point with D = F = 0, terms of the second."""
    from core_forces import acting, load
    C = Case()
    q = [q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"]][5]
    on, o = sorted(map(int, q["X"])), {tuple(z): o for o, z in C.parities()}[tuple(q["z"])]
    R, S0, S1 = C.split(o, on)
    p = Point(C, Exact(C.M), o, on, S0, S1)
    print("weak partners (same charges but the weak one, same right side):", [(C.c(i), C.c(j)) for i, j in ((221, 223), (270, 269), (220, 222), (221, 222)) if np.abs(C.X[i, C.w:] - C.X[j, C.w:]).max() < 1e-6 and np.abs(C.M.P[i] - C.M.P[j]).max() > .1 and np.abs(np.abs(C.M.P[i] - C.M.P[j]) - np.abs(C.M.P[270] - C.M.P[269])).max() < 1e-6])
    third, second = {"top": (221, 132, 60), "bottom": (223, 240, 18), "tau": (233, 234, 18)}, {"charm": (270, 140, 60), "strange": (269, 243, 18), "muon": (275, 244, 18)}
    for seed in range(3):
        e, v = p.solve(seed=seed)
        x = v[:p.k] + 1j * v[p.k:]
        print("violation", f"{e:.0e}", "; Yukawa / g of the terms with one value:", {n: round(float(abs(p.val(p.poly(t, 1), x))), 4) for n, t in third.items()}, "; X of 268", round(abs(x[p.ix[268]])**2, 3))
    X = np.abs(x)**2
    for n, t in second.items():
        for m in p.T.coupled(t, top=3).get(3, []):
            print(n, [C[f] for f in m], "three factors eta sqrt(X), coefficient not computed:", f"{np.prod([ETA * X[p.ix[f]]**.5 for f in m]):.1e}")
    z = np.zeros(len(C.M.P), complex)
    z[on] = x
    g, K, gen = C.G.left(z)
    print("forces left", g, "; ours, acting on ordinary matter", acting(C.M, C.G, K, gen))
    T = C.terms(o, on, 7)
    print("rank of dF by number of values", C.rank(S0, S1, T, (6, 7)), "of", len(S1), "| F equations, least values in front of one more field:", {C.c(x): min((sum(m.values()) for y in S0 if (m := C.least(on, [x, y]))), default="none to 60") for x in S1}, "| extra pair 39: least values with each d", {C.c(d): C.least(on, [int(d), 39]) for d in C.a["d"]})


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
