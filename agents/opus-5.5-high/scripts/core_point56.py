# ruff: noqa: E501, E731, E741
r"""CORE-70: M56 with every test at one point, structure first (report core-point56.md, R12080 to R12099)

rule       the zero of the charm: three glue classes of the right lattice E6, and the reflection of the single plane; test on terms of the neutral fields and on the mass terms with up to three values
copies     the two copies of a paired field are a doublet of a group of 24 turns: terms with exactly two paired fields and equal copies vanish
break      quark against lepton: charge of every field under the broken root by sector; the force that stays with values of the unturned and order-3 sectors only
texture    exact one-value matrices of bottom and tau for any mixture of the Higgs 17, 18 and of the values 267, 268
list       every up, down and lepton term with up to four values: allowed, and not seen to vanish in two orders (an upper bound of the true ones) (writes yuk4.json in CORE_TMP; needed by the programmes)
seta       the 27 values of core-m56: masses of the three families for the three choices of the light Higgs
joint X    the integer programme X of JOBS (D = 0, F to six fields, only our forces, orders of the extra pairs, charm, muon against strange)
sizes ms x  the same programme with the three forces at m_S = ms and 1/alpha = x and the sizes of the values
point X    D = 0 of the whole hidden group and F to four fields with exact coefficients on the set X (stored = the 27 values of core-m56)
full X h pair part  the solution of `point X`: masses, forces, proton, F to eight fields, families
shift X    which longer products a small move of the values cancels (second derivatives of W)
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_point56.py <command>
"""
import itertools
import json
import os
import sys
import time
import warnings
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from few_values_ilp import Few
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from scipy.sparse import coo_matrix

TMP = Path(os.environ.get("CORE_TMP", "/tmp"))
CAP = {"(3,1) -2": 8, "(3,1) 1": 8, "(1,2) 3": 8, "(1,1) 3": 8, "(1,2) 0": 11}      # largest number of values in the mass of an extra pair: what the set of core-m56 uses


@lru_cache(None)
def base():
    """Case and Tree of the earlier programs, broken root, glue class and copy sign of every field, parity of the set of core-m56"""
    from core_ratio56 import setup
    from sixth_shifts_rclass import BETA
    from sixth_shifts_right import R
    C, T, _, _, _, al = setup()
    M = C.M
    from asym_planes_scan import basis
    b = basis(R)
    w = next(x for x in np.linalg.inv(b @ b.T) @ b if abs(x @ x - 4 / 3) < 1e-6)            # a weight of the 27: k.w mod 1 tells the class of E6* / E6
    f, off = M.k @ w, {}
    for s, x in zip(M.K.tolist(), f, strict=True):
        off.setdefault(s, x)
    cl = np.array([round(3 * (x - off[s])) % 3 for s, x in zip(M.K.tolist(), f, strict=True)])
    sg = np.zeros(len(M.P), int)
    for i in range(len(M.P)):
        if C.c.n[i] == 2:
            j = C.c.mate[i][0]
            sg[i] = (1 if M.h[i][0] > .5 else -1) if M.K[i] == 0 else (1 if abs((M.k[i] - M.k[j]) @ BETA / 3 % 1 - 1 / 3) < .01 else -1)
    q = stored()["sizes chosen at 1e9 GeV, F to 4 fields"]
    o = {tuple(z): o for o, z in C.parities()}[tuple(q["z"])]
    return C, T, al, cl, sg, o


@lru_cache(None)
def stored():
    p = Path(__file__).resolve().parents[1] / "data" / "core_m56.json"
    return json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / "core_m56.json").read_text())


def number3(f):
    """number of currents of the single plane in the term f"""
    return round(base()[0].M.h[list(f)].sum(0)[2] - 1)


def aligned(f):
    """all order-3 fields of f in one class (a sector-1 field counts as twice its class)"""
    C, _, _, cl, _, _ = base()
    K = C.M.K
    return len({cl[i] for i in f if K[i] == 2} | {2 * cl[i] % 3 for i in f if K[i] == 1}) < 2


def vanishes(f, tries=4, seed=0):
    """exact: some order of the fields in which every piece cancels (the coefficient does not depend on the order)"""
    if len(f) == 3:
        return False
    T, r = base()[1], np.random.default_rng(seed)
    return any(not T.pieces([f[i] for i in r.permutation(len(f))]) for _ in range(tries))


def sample(n, k, seed=1):
    C = base()[0]
    N = [int(i) for i in C.a["N"]]
    ms = C.terms(np.zeros(len(C.M.P), bool), N, 6).coupled((), lo=n, top=n)[n]
    return len(ms), [ms[i] for i in np.random.default_rng(seed).permutation(len(ms))[:k]]


def rule():
    C, _, _, cl, _, o = base()
    print("fields by (sector, class)", dict(sorted(Counter(zip(C.M.K.tolist(), cl.tolist(), strict=True)).items())))
    print("class of the families:", {n: [f"{C.c(i)}:{cl[i]}" for i in C.a[n]] for n in ("Q+", "u", "d", "L-", "e", "Hu-", "L+")})
    for n in (4, 5, 6):
        tot, ms = sample(n, 10**6)
        D = Counter(("one class" if aligned(f) else "mixed", "odd" if number3(f) % 2 else "even", "zero" if vanishes(f, 3) else "not zero") for f in ms)
        print("neutral terms with", n, "fields", tot, "| (classes, currents of the single plane, coefficient)", dict(sorted(D.items())), flush=True)
    W, D = C.terms(o, [int(i) for i in C.free if not o[i]], 3), Counter()
    for A, B, H in (("Q+", "u", "Hu-"), ("Q-", "d", "L+"), ("L-", "e", "L+")):
        for t in itertools.product(*([int(i) for i in C.a[x] if o[i] == p] for x, p in ((A, 1), (B, 1), (H, 0)))):
            for ms in W.coupled(t, top=3).values():
                for m in ms:
                    f = (*t, *m)
                    D[A[0], "one class" if aligned(f) else "mixed", "odd" if number3(f) % 2 else "even", "zero" if vanishes(f, 30) else "not zero"] += 1
    print("mass terms with up to three values (parity of core-m56)", *sorted(D.items()), sep="\n   ")


def copies():
    C, _, _, _, sg, _ = base()
    for n in (4, 5, 6):
        D = Counter()
        for f in sample(n, 10**6)[1]:
            p = [i for i in f if C.c.n[i] == 2]
            if len(p) == 2:
                e = sg[p[0]] * sg[p[1]]
                D["equal copies" if e > 0 else "different copies", "zero" if vanishes(f, 60 if e > 0 else 4) else "not zero"] += 1
        print("neutral terms with", n, "fields, two of them paired:", dict(sorted(D.items())), flush=True)


def broken():
    C, _, al, _, _, o = base()
    M, q = C.M, C.M.P @ al
    D = defaultdict(Counter)
    for i in range(len(q)):
        D[int(M.K[i])][abs(round(float(q[i]), 2))] += 1
    print("|charge| under the broken root by sector, all fields:", {k: dict(v) for k, v in sorted(D.items())})
    sm = np.vstack([M.c, M.w, M.Y[None]])
    x = al - np.linalg.pinv(sm) @ (sm @ al)
    N = [int(i) for i in C.a["N"]]
    print("what is left of the root without colour, weak force and Y: anomaly", f"{abs(C.G.anom @ x):.0e}", {n: sorted({round(float(M.P[i] @ x), 2) for i in C.a[n]}) for n in ("Q+", "u", "d", "L-", "e", "Hu-", "L+")})
    good = C.good()[1]
    print("largest charge of an even neutral field of sectors 0 and 2 over the", len(good), "good parities:", max(abs(q[i]) for p, _ in good for i in N if not p[i] and M.K[i] % 2 == 0).round(6))
    print("forces left on matter with all of them on:", len(C.few(o).directions([int(i) for i in C.free if not o[i] and M.K[i] % 2 == 0])), "; with sectors 1 and 3 too:", len(C.few(o).directions([int(i) for i in C.free if not o[i]])))


def texture():
    from core_charm56 import Exact
    C = base()[0]
    W = Exact(C.M)
    B = np.array([[[[W(a, b, h, v) for v in (267, 268)] for h in (17, 18)] for b in (239, 240)] for a in (222, 223)])
    t = np.array([[W(233, 234, h, v) for v in (267, 268)] for h in (17, 18)])
    print("|bottom terms| / 2 pi: rows Q 222, 223; columns d 239, 240; Higgs 17, 18; values 267, 268\n", np.round(np.abs(B) / 2 / np.pi, 4).tolist(), "\n|tau| ", np.round(np.abs(t) / 2 / np.pi, 4).tolist())
    r, v = np.random.default_rng(0), []
    for _ in range(20000):
        h, p = (x / np.linalg.norm(x) for x in r.normal(size=(2, 2)) + 1j * r.normal(size=(2, 2)))
        s, a = np.linalg.svd(np.einsum("abhv,h,v->ab", B, h, p))[1], abs(np.einsum("hv,h,v", t, h, p))
        v.append((s[0]**2 + s[1]**2 + a * a, s[0]**2 + s[1]**2, a * a, s[0] / a, s[1] / s[0]))
    v = np.array(v)
    k = (W(221, 132, 60, 268) * W(221, 132, 60, 268).conjugate()).real
    print("(b^2 + s^2 + tau^2) / (top term)^2 for any mixture: from", (v[:, 0].min() / k).round(9), "to", (v[:, 0].max() / k).round(9), "; tau^2 at most", (v[:, 2].max() / k).round(4), "; b^2 + s^2 at least", (v[:, 1].min() / k).round(4))
    w = v[v[:, 4] < .1]
    print("mixtures with s < b / 10:", len(w), "; b / tau from", w[:, 3].min().round(3), "to", w[:, 3].max().round(1))


def fields(n, p):
    C, *_, o = base()
    return [int(i) for i in C.a[n] if o[i] == p]


def table():
    C, *_, o = base()
    W, out, c = C.terms(o, [int(i) for i in C.free if not o[i]], 4), [], Counter()
    for nm, A, B, H in (("up", "Q+", "u", "Hu-"), ("down", "Q-", "d", "L+"), ("lepton", "L-", "e", "L+")):
        for t in itertools.product(fields(A, 1), [i for i in fields(B, 1) if nm != "down" or i in (239, 240, 243)], fields(H, 0)):
            for k, ms in W.coupled(t, top=4).items():
                g = [m for m in ms if not vanishes((*t, *m), 2)]
                out.append([nm, t, k, len(ms), g])
                c[nm, t[2], k, "allowed"] += len(ms)
                c[nm, t[2], k, "not zero"] += len(g)
                if k < 2 or k < 4 and nm == "up":
                    print(nm, [C.c(i) for i in t], "values", k, "allowed", len(ms), "not zero", [[C.c(i) for i in m] for m in g])
    for k in sorted({x[:3] for x in c}, key=str):
        print(k[0], "Higgs", k[1], "values", k[2], ": allowed", c[*k, "allowed"], "not zero", c[*k, "not zero"])
    (TMP / "yuk4.json").write_text(json.dumps(out))


class Masses:
    """mass matrices with a set of values X: size of a term = product of 0.317 g sqrt(X), coefficient of size 1 with a drawn phase, terms that vanish exactly left out"""

    def __init__(self, X, x=19.5):
        C, *_, o = base()
        self.C, self.o, self.g = C, o, (4 * np.pi / x)**.5
        self.size, self.T, self.memo = {i: .317 * self.g * X[i]**.5 for i in X}, C.terms(o, sorted(X), 7), {}

    def terms(self, t, top):
        if (t, top) not in self.memo:
            self.memo[t, top] = [(k, tuple(sorted((*t, *m))), float(np.prod([self.size[i] for i in m]))) for k, ms in self.T.coupled(t, top=top).items() for m in ms if len(t) + k > 8 or not vanishes((*t, *m), 20 if len(t) + k < 8 else 4)]
        return self.memo[t, top]

    def matrix(self, F, top, phase):
        Y, n = np.zeros([len(f) for f in F], complex), np.full([len(f) for f in F], 99)
        for ix in np.ndindex(Y.shape):
            for k, f, s in self.terms(tuple(f[i] for f, i in zip(F, ix, strict=True)), top):
                Y[ix] += phase(f) * s
                n[ix] = min(n[ix], k)
        return Y, n


def families(X, tune, draws=12, say=True):
    """quantiles of the light masses (units of the Higgs value) for one entry of the Higgs mass matrix tuned to leave a light pair"""
    m = Masses(X)
    C, g = m.C, m.g
    M = C.M
    Hu, Hd, Q, Qm, u, d, e, D, L, Lp, Hx = fields("Hu-", 0), fields("L+", 0), fields("Q+", 1), fields("Q-", 1), fields("u", 1), fields("d", 1), fields("e", 1), fields("~d", 1), fields("L-", 1), fields("L+", 1), fields("Hu-", 1)
    w = M.w[0]
    pm = [int(np.argmin([np.abs(M.P[i] + w * (1 if M.P[i] @ w < 0 else -1) - M.P[j]).max() + abs(M.K[i] - M.K[j]) + np.abs(M.k[i] - M.k[j]).max() + np.abs(M.h[i] - M.h[j]).max() for j in Lp])) for i in L]
    rows = []
    for seed in range(draws):
        r, co = np.random.default_rng(seed), {}
        ph = lambda f, co=co, r=r: co.setdefault(f, np.exp(2j * np.pi * r.random()))
        mu, nmu = m.matrix((Hd, Hu), 6, ph)
        ij = Hd.index(tune[0]), Hu.index(tune[1])
        a, b = mu.copy(), mu.copy()
        a[ij], b[ij] = 0, 1
        a[ij] = -np.linalg.det(a) / (np.linalg.det(b) - np.linalg.det(a))
        U, _, V = np.linalg.svd(a)
        hu, hd = V[-1].conj(), U[:, -1].conj()
        heavy = lambda x, k: np.linalg.svd(x)[0][:, len(x) - k:].conj()
        (yu, nu), (yd, nd), (yl, nl), (md, nx), (ml, nlx) = m.matrix((Q, u, Hu), 5, ph), m.matrix((Qm, d, Hd), 5, ph), m.matrix((L, e, Hd), 5, ph), m.matrix((d, D), 8, ph), m.matrix((Lp, Hx), 7, ph)
        A, B, E = yu @ hu, yd @ hd @ heavy(md, 3), heavy(ml, 3)[pm].T @ (yl @ hd)
        (x, su, _), (y, sd, _) = np.linalg.svd(A), np.linalg.svd(B)
        rows.append([*su * g, *sd * g, *np.linalg.svd(E)[1] * g, abs(x[:, 0].conj() @ y[:, 0])])
        if not seed and say:
            print("Higgs mass orders, rows", Hd, "columns", Hu, nmu.tolist(), "\norders by Higgs: up", nu.tolist(), "\n   down", nd.tolist(), "\n   lepton", nl.tolist(), "\n   extra d", nx.tolist(), "extra L", nlx.ravel().tolist())
    q = np.exp(np.quantile(np.log(np.array(rows) + 1e-14), [0, .5, 1], axis=0)).T
    return dict(zip(("top", "charm", "up", "bottom", "strange", "down", "tau", "muon", "electron", "V_tb"), [[float(f"{x:.2g}") for x in v] for v in q], strict=True))


def seta():
    X = {int(k): v for k, v in next(v for k, v in stored().items() if k.startswith("the same with F"))[1].items()}
    print("values", len(X))
    for n, t in enumerate(((17, 183), (212, 60), (292, 100))):
        print("light Higgs pair from the entry", t, "| least, median, largest of 12 draws of the phases:", families(X, t, say=not n), flush=True)


@lru_cache(None)
def fterms():
    """{even neutral field: [(values, number)]}: its F equation from W to six fields, terms that vanish exactly left out"""
    f = TMP / "fterms.json"
    if not f.exists():
        C, *_, o = base()
        E, c, W = [int(i) for i in C.free if not o[i]], Counter(), set()
        T = C.terms(o, E, 6)
        for n, ms in T.coupled((), lo=3, top=6).items():
            for m in ms:
                z = vanishes(m, 6)
                c[n, "zero" if z else "not zero"] += 1
                if not z:
                    W.add(m)
        print("W of the 50 even neutral fields, terms allowed by the charges:", dict(sorted(c.items())), flush=True)
        f.write_text(json.dumps(sorted(W, key=lambda m: (len(m), m))))
    out = defaultdict(list)
    for m in json.loads(f.read_text()):
        for k in set(m):
            r = list(m)
            r.remove(k)
            out[k].append((tuple(r), len(r)))
    return dict(out)


class Programme(Few):
    """Few (D = 0, forces, W to four fields, no lone term at any degree) with longer F terms and the orders of the extra pairs added only when a proposal breaks them.  Every added row is a necessary condition, so 'none' is a proof within the stated bounds."""

    def __init__(self, h, deg=6, cap=CAP, needs=(), on=(), off=(), only=None, floor=.01, clash=True):
        from guarded_build_sets import Fields, kinds
        from guarded_build_window import partner
        C, *_, o = base()
        self.Ca, self.o, self.fields = C, o, Fields(C.M, o)
        super().__init__(C.M, self.fields, o, [C.d4], deg=3, floor=floor, off=off, clash=clash)       # no lone F term of two values
        self.long = {k: [(m, n) for m, n in l if n < deg and set(m) <= set(self.C)] for k, l in fterms().items()} if deg > 3 else {}
        for l in self.long.values():
            for m, n in l:
                if n == 3:
                    self.alone(m, [a for a, b in l if b <= n])
        for n in needs:
            self.need(n)
        for f in on:
            self.add({self.at[f]: 1}, 1, np.inf)
        self.kinds, self.memo, self.done = [], {}, set()
        for nm, y, q, R, K in kinds(C.M, o):
            R = [a for a in R if a != partner(C.M, h)]
            if R and (only is None or nm + f" {y:g}" in only):
                self.kinds.append((nm, y, q, *((K, R) if len(R) > len(K) else (R, K)), cap[f"{nm} {y:g}"]))

    def alone(self, m, ms):
        d = {}
        for a in ms:
            if a != m:
                d[self.mono(a)] = 1
        v = self.mono(m)
        d[v] = d.get(v, 0) - 1
        self.add(d, 0, np.inf)

    def directions(self, on):
        from core_forces import charges
        return charges(self.M, np.array(on))

    def solve(self, cost=None, limit=200, xcost=0., gap=.5):
        t = [(a, k, v) for a, d in enumerate(self.rows) for k, v in d.items()]
        A = coo_matrix(([q[2] for q in t], ([q[0] for q in t], [q[1] for q in t])), shape=(len(self.rows), self.nv)).tocsr()
        c, ub, it = np.zeros(self.nv), np.ones(self.nv), np.ones(self.nv)
        for k, v in (cost or {}).items():
            c[k] = v
        ub[self.n:2 * self.n], it[self.n:2 * self.n] = 6., 0
        z = milp(c, constraints=LinearConstraint(A, self.lo, self.hi), integrality=it, bounds=Bounds(np.zeros(self.nv), ub), options={"time_limit": limit, "mip_rel_gap": gap})
        return z.status, z.mip_dual_bound, None if z.x is None else {self.C[i]: float(z.x[self.n + i]) for i in range(self.n) if z.x[i] > .5}

    def lone(self, on):
        """[(field, monomial, degree)] of the F equations with one term at their lowest degree"""
        s, out = set(on), []
        for k, l in self.long.items():
            a = [(m, n) for m, n in l if set(m) <= s]
            if a:
                n0 = min(n for _, n in a)
                b = [m for m, n in a if n == n0]
                if len(b) == 1:
                    out.append((k, b[0], n0))
        return out

    def term(self, a, b, on, cap):
        """is there a mass term of a and b with at most cap of the values on (any number of times)?  Exact right-moving rule"""
        good, bad = self.memo.setdefault((a, b), ([], []))
        s = frozenset(on)
        if any(w <= s for w in good) or any(s <= w for w in bad):
            return any(w <= s for w in good)
        from sixth_shifts_right import PLANE, R
        E, on = self.fields, sorted(on)
        w, v, B = E.w, E.X[[a, b]].sum(0) / 72, E.X[on] / 72
        if not hasattr(self, "U"):
            u = np.linalg.svd(E.X[:, :w] / 72, full_matrices=False)
            self.U, self.r = u[2][u[1] > 1e-6], np.concatenate([R[p] for p in PLANE])
            self.pl = np.concatenate([-np.eye(3)[:, [k] * len(p)] for k, p in enumerate(PLANE)], axis=1)
        A = np.vstack([np.c_[self.U @ B[:, :w].T, np.zeros((len(self.U), len(self.r)))], np.c_[B[:, w:w + 8].T, self.r.T], np.c_[B[:, w + 8:].T, self.pl]])
        c, y = np.r_[np.ones(len(on)), np.zeros(len(self.r))], np.r_[-self.U @ v[:w], -v[w:w + 8], 1 - v[w + 8:]]
        z = milp(np.zeros(len(c)), constraints=[LinearConstraint(A, y - 1e-5, y + 1e-5), LinearConstraint(c[None], 1, cap)], integrality=np.ones(len(c)), bounds=Bounds(0, cap), options={"time_limit": 60})
        assert z.status in (0, 2), z.status
        if z.x is None:
            bad.append(s)
        else:
            good.append(frozenset(on[i] for i in range(len(on)) if z.x[i] > .5))
        return z.x is not None

    def missing(self, k, on):
        """number of extra pairs of the kind k without a mass"""
        _, _, _, R, K, cap = k
        m = np.array([[self.term(a, b, on, cap) for b in K] for a in R])
        return len(R) - int(m[linear_sum_assignment(-m.astype(int))].sum())

    def run(self, cost=-1., gap=.5, limit=200, tmax=1500, say=True, seed=0):
        """cost -1: as many values as possible, 1: as few"""
        r, t0, cuts = np.random.default_rng(seed), time.time(), Counter()
        end = lambda a, **k: {"answer": a, **k, "cuts": dict(cuts), "s": round(time.time() - t0)}
        E = [int(i) for i in self.C]
        for step in range(1000):
            s, _, X = self.solve(dict.fromkeys(range(self.n), cost), limit, gap=gap)
            if X is None:
                return end("none, proved" if s == 2 else "open")
            on = sorted(X)
            k = self.directions(on)
            if len(k):
                v = r.normal(size=len(k)) @ k
                self.add({self.at[f]: 1 for f in self.C if abs(self.M.P[f] @ v) > 1e-6}, 1, np.inf)
                cuts["force"] += 1
                continue
            L = self.lone(on)
            for f, m, n in L:
                if (f, m) not in self.done:
                    self.done.add((f, m))
                    self.alone(m, [a for a, b in self.long[f] if b <= n])
                    cuts["F"] += 1
            B = [(k, n) for k in self.kinds if (n := self.missing(k, on))]
            for k, _ in B:
                for _ in range(3):                                      # a larger set that still leaves a pair of this kind massless: one value outside it is needed
                    w = set(on)
                    for f in r.permutation([f for f in E if f not in w]):
                        if self.missing(k, w | {int(f)}):
                            w.add(int(f))
                    self.add({self.at[f]: 1 for f in self.C if f not in w}, 1, np.inf)
                    cuts["mass"] += 1
            if say:
                print("  step", step, "values", len(on), "lone F", [(self.Ca.c(x[0]), x[2]) for x in L], "pairs without mass", {f"{k[0]} {k[1]:g} {k[2]}": n for k, n in B}, round(time.time() - t0), "s", flush=True)
            if not L and not B:
                return end("set", X=X)
            if time.time() - t0 > tmax:
                return end("open")


def charm(h):
    """terms (at most four values, not zero) that give a second up mass: with the Higgs 60 the top uses the column u 132, with 182 and 183 the row Q 270"""
    return sorted({tuple(m) for nm, t, k, _, g in json.loads((TMP / "yuk4.json").read_text()) for m in g if nm == "up" and k and (t[2] == 60 and t[1] != 132 if h == 60 else t[2] in (182, 183) and t[0] != 270)})


def split():
    """terms (at most four values, not zero) of the second lepton family with the Higgs 17, 18 and values of sectors 1, 3"""
    K = base()[0].M.K
    return sorted({tuple(m) for nm, t, k, _, g in json.loads((TMP / "yuk4.json").read_text()) for m in g if nm == "lepton" and t[2] in (17, 18) and t[0] != 233 and t[1] != 234 and any(K[i] % 2 for i in m)})


ALL = list(CAP)
JOBS = {
    "six": {}, "six182": {"h": 182}, "wide": {"clash": False, "floor": 1e-3}, "half": {"only": ["(1,1) 3", "(1,2) 0"]}, "singlets": {"only": ["(1,1) 3"]}, "doublets": {"only": ["(1,2) 0"]}, "coloured": {"only": ["(3,1) -2", "(3,1) 1", "(1,2) 3"]},
    "loose": {"cap": dict.fromkeys(CAP, 11)}, "looser": {"cap": dict.fromkeys(CAP, 14)}, "all24": {"cap": dict.fromkeys(CAP, 24), "charm": 1, "split": 1},
    "families": {"only": [], "charm": 1, "split": 1}, "families182": {"h": 182, "only": [], "charm": 1, "split": 1, "on": [197]},
    "four": {"deg": 4, "charm": 1, "split": 1}, "four182": {"h": 182, "deg": 4, "charm": 1, "split": 1, "on": [197]}, "joint": {"charm": 1, "split": 1}, "joint182": {"h": 182, "charm": 1, "split": 1, "on": [197]}, "few": {"charm": 1, "split": 1, "run": {"cost": 1.}}}


def joint(*names):
    for n in names:
        j = dict(JOBS[n])
        h, needs, run = j.pop("h", 60), [], j.pop("run", {})
        needs += [charm(h)] if j.pop("charm", 0) else []
        needs += [split()] if j.pop("split", 0) else []
        r = Programme(h, needs=needs, **j).run(**run)
        r["job"] = n
        print("RESULT", {k: v for k, v in r.items() if k != "X"}, {base()[0].c(k): round(v, 3) for k, v in r.get("X", {}).items()}, flush=True)
        with open(TMP / "joint.jsonl", "a") as f:
            f.write(json.dumps(r) + "\n")


def sizes(ms="1e8", x="17.5", err="0.5", limit="900", h="60", top="5", tmax="3000", need="cs", loose="1", xmax="6"):
    """charm, muon against strange, D = 0, F to six fields (true terms) and the three forces at m_S in ONE programme that also chooses the sizes.
    A pair without a term up to `top` values weighs a term of top + 1 values of size `loose` in the programme; whether it has a real one (CAP) is checked on every proposal"""
    from core_m56 import Joint, string
    from guarded_build_window import partner
    C, *_, o = base()
    M, r = string(51)
    J = Joint(M, r, stored()["sizes chosen at 1e9 GeV, F to 4 fields"]["z"], ms=float(ms), x0=float(x), loose=float(loose), xmax=float(xmax), deg=4, top=int(top), light=partner(M, int(h)), mu=False)
    P = Programme(int(h))
    assert (J.odd == o).all()
    W, t0 = J.W, time.time()
    J.ub[J.e] = float(err)
    for ms_ in ([charm(int(h))] if "c" in need else []) + ([split()] if "s" in need else []):
        ms_ = [m for m in ms_ if set(m) <= set(W.C)]
        W.add({J.mono(m): 1 for m in ms_}, 1, np.inf)
    F = {k: [(m, n) for m, n in l if set(m) <= set(W.C)] for k, l in fterms().items()}
    rng = np.random.default_rng(0)
    while time.time() - t0 < float(tmax):
        z = J.solve(float(limit), {J.e: 0.})
        if z.x is None:
            print("RESULT", ms, x, "Higgs", h, "needs", need, "masses to", top, "miss", err, "largest value", xmax, "none, proved" if z.status == 2 else "open", z.message, round(time.time() - t0), "s", flush=True)
            return
        X = {W.C[j]: float(z.x[W.n + j]) for j in range(W.n) if z.x[j] > .5}
        cut, k = [], W.directions(sorted(X))
        if len(k):
            v = rng.normal(size=len(k)) @ k
            W.add({W.at[f]: 1 for f in W.C if abs(M.P[f] @ v) > 1e-6}, 1, np.inf)
            cut.append("force")
        for f, l in F.items():
            a = [(m, n) for m, n in l if set(m) <= set(X)]
            n0 = min((n for _, n in a), default=0)
            b = [m for m, n in a if n == n0]
            if len(b) == 1:
                d = Counter({J.mono(m): 1 for m, n in l if n <= n0 and m != b[0]})
                d[J.mono(b[0])] -= 1
                W.add(d, 0, np.inf)
                cut.append((C.c(f), n0))
        for q in P.kinds:
            if P.missing(q, X):
                for _ in range(3):
                    w = set(X)
                    for f in rng.permutation([int(f) for f in W.C if f not in w]):
                        if P.missing(q, w | {int(f)}):
                            w.add(int(f))
                    W.add({W.at[f]: 1 for f in W.C if f not in w}, 1, np.inf)
                cut.append(f"{q[0]} {q[1]:g} {q[2]}")
        print("  values", len(X), "miss", round(z.x[J.e], 2), "cuts", cut, round(time.time() - t0), "s", flush=True)
        if not cut:
            print("RESULT", ms, x, "Higgs", h, "needs", need, "masses to", top, "miss", err, "largest value", xmax, "set", len(X), {C.c(k): round(v, 3) for k, v in X.items()}, flush=True)
            with open(TMP / "sizes.jsonl", "a") as g:
                g.write(json.dumps({"ms": ms, "x": x, "h": h, "need": need, "top": top, "err": err, "xmax": xmax, "X": X}) + "\n")
            return
    print("RESULT", ms, x, "Higgs", h, "needs", need, "masses to", top, "miss", err, "largest value", xmax, "open: time", flush=True)


def chosen(which, floor=.05):
    """sizes chosen by the programmes: stored (27 values of core-m56), a job of `joint`, or sizes0, sizes1, ... (lines of `sizes`)"""
    if which == "stored":
        return {int(k): v for k, v in stored()["sizes chosen at 1e9 GeV, F to 4 fields"]["X"].items()}
    if which.startswith("sizes"):
        X = json.loads((TMP / "sizes.jsonl").read_text().splitlines()[int(which[5:])])["X"]
    else:
        X = next(r["X"] for r in map(json.loads, reversed((TMP / "joint.jsonl").read_text().splitlines())) if r["job"] == which and "X" in r)
    return {int(k): max(v, floor) for k, v in X.items()}


def point(which="stored", floor="0.05", seeds="8"):
    """D = 0 of the whole hidden group and F = 0 to four fields with the exact coefficients on a set of values (stored: the 27 of core-m56; joint: the last set of `joint joint`), values lowered or raised from the chosen sizes as little as possible"""
    from core_charm56 import ETA, Exact, Point
    from scipy.optimize import least_squares
    C, *_, o = base()
    X = chosen(which, float(floor))
    on, E = sorted(X), [int(i) for i in C.free if not o[i]]
    p = Point(C, Exact(C.M), o, on, E, E)
    print("set", which, "values", len(on), "| rank of D", len(p.H), "| F equations with terms, exact coefficients / 2 pi:")
    for x in E:
        t = [(m, p.W(x, *m) * ETA**(len(m) - 2)) for ms in p.T.coupled((x,), top=3).values() for m in ms]
        if t:
            print("   F of", C.c(x), [([C.c(i) for i in m], np.round(abs(c) / 2 / np.pi, 4).item(), f"phase {np.degrees(np.angle(c)):.0f}") for m, c in t])
    out = []
    for s in range(int(seeds)):
        r = np.random.default_rng(s)
        a = np.sqrt([X[i] for i in on]) * np.exp(2j * np.pi * r.random(len(on)))
        L = np.log([X[i] for i in on])
        f = lambda v, w, L=L: np.r_[p.res(v), w * (np.log(np.maximum(v[:p.k]**2 + v[p.k:]**2, 1e-12)) - L)]
        v = np.r_[a.real, a.imag]
        for w in (.3, .1, .03, .01, 1e-3, 1e-4):
            v = least_squares(f, v, args=(w,), max_nfev=300).x
        v = least_squares(p.res, v, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000).x
        x = v[:p.k]**2 + v[p.k:]**2
        z = np.zeros(len(C.M.P), complex)
        z[on] = v[:p.k] + 1j * v[p.k:]
        D = max(np.abs(C.G.U @ (C.M.P.T @ abs(z)**2) + C.G.U @ C.G.anom / 12).max(), max(abs(z.conj() @ m @ z) for m in C.G.E.values()))
        out.append({"violation": float(np.abs(p.res(v)).max()), "D of the whole group": float(D), "forces left": int(C.G.left(z)[0]), "least X": float(x.min()), "largest change of log X": float(np.abs(np.log(x) - L).max()), "X": {str(i): float(q) for i, q in zip(on, x, strict=True)}, "v": {str(i): [float(v[j]), float(v[j + p.k])] for j, i in enumerate(on)}})
        print("   seed", s, {k: v for k, v in out[-1].items() if k != "X"}, flush=True)
    b = min((q for q in out if q["violation"] < 1e-11), key=lambda q: q["largest change of log X"], default=None)
    print("closest solution", b and {C.c(int(k)): (round(X[int(k)], 3), round(v, 3)) for k, v in b["X"].items()})
    (TMP / f"point_{which}.json").write_text(json.dumps(out))


def full(which="stored", h="182", pair="17 183", part="masses F families", ms="1e7 1e8 1e9"):
    """the closest solution of `point`: true orders and masses of every pair, forces, proton, F equations with one term to eight fields, families with one entry of the Higgs mass tuned"""
    from core_m56 import forces, proton, spectrum, string
    from guarded_build_window import partner
    C, *_, o = base()
    M, r = string(51)
    X0 = chosen(which)
    b = [q for q in json.loads((TMP / f"point_{which}.json").read_text()) if q["violation"] < 1e-11 and q["least X"] > 1e-3]
    if not b:
        print("set", which, "no solution with every value on")
        return
    X = {int(k): v for k, v in min(b, key=lambda q: q["largest change of log X"])["X"].items()}
    light, on = partner(M, int(h)), sorted(X)
    for nm, Y in (("chosen sizes", X0), ("sizes that solve D = F = 0", X)) if "masses" in part else ():
        S = spectrum(M, o, Y, light, top=8, x=19.)
        print(which, nm, "| miss", {m: min((round(forces(S, r["kY"], float(m), x), 2), float(x)) for x in np.arange(12., 26., .5)) for m in ms.split()}, "\n   orders", {f"{a} {b:g} {'odd' if w else 'even'}": [e[0] for e in v] for a, b, w, v in S}, "\n   lightest pair (GeV)", min((e[1] for *_, v in S for e in v if e[1]), default=None), "\n   proton", proton(M, o, Y, light, x=19., top=8, S=S), flush=True)
    T, F = C.terms(o, on, 7), {}
    for k in [int(i) for i in C.free if not o[i]] if "F" in part else ():
        n = {d: g for d, t in T.coupled((k,), lo=1, top=7).items() if (g := sum(not vanishes((k, *m), 6) for m in t))}
        if n:
            F[C.c(k)] = n
    if "F" in part:
        print(which, "F equations, {values: terms that are not zero}", F, flush=True)
    if "families" in part:
        print(which, "Higgs", h, "families", families(X, tuple(map(int, pair.split()))), flush=True)


def shift(which="sizes0"):
    """second derivatives of W (three and four fields, exact) at the solution of `point`, over the 50 even neutral fields: the directions without mass, and which lone terms of longer products a small move of the values can cancel"""
    from core_charm56 import ETA, Exact, Point
    C, *_, o = base()
    q = min((q for q in json.loads((TMP / f"point_{which}.json").read_text()) if q["violation"] < 1e-11), key=lambda q: q["largest change of log X"])
    on, E = sorted(map(int, q["X"])), [int(i) for i in C.free if not o[i]]
    p = Point(C, Exact(C.M), o, on, E, E)
    v = np.array([q["v"][str(i)] for i in on])
    x = v[:, 0] + 1j * v[:, 1]
    H = np.zeros((len(E), len(E)), complex)
    for i, a in enumerate(E):
        for j, b in enumerate(E[i:], i):
            for ms in p.T.coupled((a, b), lo=1, top=2).values():
                for m in ms:
                    assert len({a, b, *m}) == 2 + len(m), m                  # no field twice in a term: the derivative has no extra factor
                    H[i, j] += p.W(a, b, *m) * ETA**(len(m) - 1) * np.prod([x[p.ix[k]] for k in m])
            H[j, i] = H[i, j]
    s = np.linalg.svd(H)
    k = s[2][s[1] < 1e-9 * s[1][0]]
    g = np.zeros((len(E), C.M.P.shape[1]), complex)
    for i, a in enumerate(E):
        if a in p.ix:
            g[i] = C.M.P[a] * x[p.ix[a]]
    print(which, "fields", len(E), "rank of W''", len(E) - len(k), "| massless", len(k), "of them gauge directions", np.linalg.matrix_rank(g, tol=1e-6), "| size of W'' on them", f"{np.abs(H @ g).max():.0e}", "| least mass / largest", f"{s[1][s[1] > 1e-9 * s[1][0]].min() / s[1][0]:.1e}")
    print("   weight of each field on the massless directions (0: a lone term in its equation is cancelled by a small move)", {C.c(a): round(float(w), 3) for a, w in zip(E, (np.abs(k)**2).sum(0), strict=True)})


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    {"rule": rule, "copies": copies, "break": broken, "texture": texture, "list": table, "seta": seta, "joint": joint, "sizes": sizes, "point": point, "full": full, "shift": shift}[sys.argv[1]](*sys.argv[2:])
