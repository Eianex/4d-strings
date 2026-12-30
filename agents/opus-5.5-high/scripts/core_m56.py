# ruff: noqa: E501, E741
r"""CORE-56: daughter 51 of M43 (M56), everything in ONE set of values  (report core-m56.md, R11800 to R11819)

One convention for sizes, everywhere: a term with n values weighs |v| g (0.317 g)^(n-1) X^(n/2) with |v| = 1.94e17 g GeV (m43_proton.py), coefficient 1, X the size of a value; a mass may be up to SLACK = 3 above that and anything below it down to m_S.
Commands, in the order of the report:
count, bound  : classes of parities under the hidden gauge symmetries; every even field on at one size X: least orders and miss of the forces
decide        : one integer programme: a set with a miss of at most 0.5, or a proof that there is none under the stated conventions
place, balance: a set found, with the mass of every pair at its true order, half charges, proton, F to nine values; sizes that also solve F to four fields with coefficients 1
stored        : the 12 stored sets of core_forces_51.json with the real sizes
rsym, exact   : symmetries of order 2 and 3 under which W is charged, and the four sets they leave with every pair massive
hidden, heavy : the leftover hidden force; most pairs of each kind that can have a mass
bound: for every parity, EVERY even field that D = 0 lets on is on at the same X: least orders, least miss of the forces.  A parity that fails here fails for every set of values with that X or less.
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_m56.py <command> ...
"""
import json
import os
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from core_forces import Group, charges, load
from scipy.optimize import linprog

TMP = Path(os.environ.get("CORE_TMP", "/tmp"))
SLACK, MF = 3., 3e3


def string(content):
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    D = load("m43_shift.json")
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == content)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    return build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"])), r


def good(M, whole, content):
    """[(z, odd, tops, fields that D = 0 lets on)] of the parities that pass the first filters of core-forces.md section 5 (51: every d odd)"""
    f = TMP / f"good_{content}_{int(whole)}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    from low_ky_pass import left
    from m43_shift_hidden import hidden_lost
    from m43_shift_screen import rule, tops
    from sixth_lattices_parity import neutral_doublets, neutrinos
    from sixth_susy_parity import Even, pairs, parities
    _, X, Z = parities(M)
    N = M.at["N"]
    d4 = next(i for i, (n, _) in enumerate(M.al) if n == "D4")
    known = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    seen, out, c = {}, [], Counter()
    for z in Z:
        o = (X @ z % 2).astype(bool)
        if content == 51 and not (o[M.at["d"]].all() and o[M.at["~d"]].all()):
            continue
        seen.setdefault((o[N].tobytes(), o[known].tobytes()), (o, z))
    c["different"] = len(seen)
    memo = {}
    for o, z in seen.values():
        if rule(M, o) != "one":
            c["not one heavy up"] += 1
            continue
        k = o[N].tobytes()
        if k not in memo:
            v = Even(M, o, [f"D4:{d4}"] if whole else [])
            memo[k] = v.prepare() if len(v.p) and v.solvable() else None
        v = memo[k]
        if v is None:
            c["no D = 0"] += 1
        elif left(v)[1]:
            c["U(1) on matter"] += 1
        elif neutrinos(v, o) < 2:
            c["Majorana"] += 1
        elif sum(x[3] for x in pairs(v, o) + neutral_doublets(v, o)) or whole and hidden_lost(v, o, M.al[d4][1]):
            c["a pair never massive"] += 1
        else:
            c["good"] += 1
            out.append((z.tolist(), o, {int(h): a for h, a in tops(M, o).items()}, sorted(int(i) for q in v.i for i in v.kinds[q])))
    print("SO(8) whole" if whole else "nothing whole", dict(c), flush=True)
    f.write_bytes(pickle.dumps(out))
    return out


def shifts2(a, y):
    from asym_planes2_forces import shifts
    return np.array(shifts(f"{a} {y:g}")) * 2


def bare(x, ms, mf):
    from m32_forces import bare as b
    return b(x, ms) - (np.log(ms / mf) / 2 / np.pi * np.array([2 / 3, 2, 2]) if mf else 0)


def cap(x, n, X):
    g = (4 * np.pi / x)**.5
    return 1.94e17 * g * g * X**.5 * (.317 * g * X**.5)**(n - 1)


def window(N, kY, ms, X, mf=MF, grid=None, slack=SLACK):
    """(least error, 1/alpha of the string): every pair between m_S and its largest mass"""
    from m32_forces import top
    c = Counter((a, n) for a, l in N.items() for n in l)
    k = list(c)
    G = np.array([shifts2(*a) * c[a, n] for a, n in k])
    best = (9e9, 0)
    for x in np.arange(6, 36, 1.) if grid is None else grid:
        M = top(x)
        hi = np.log(M / ms) / 2 / np.pi
        lo = np.array([np.clip(np.log(M / (slack * cap(x, n, X))) / 2 / np.pi, 0, hi) for _, n in k])
        r = bare(x, ms, mf) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(k)), 1], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*((a, hi) for a in lo), (0, None)])
        best = min(best, (round(float(z.fun), 3), float(x)))
    return best


def bound(content):
    from guarded_build_window import order_list, partner
    content = int(content)
    M, r = string(content)
    res, memo = [], {}
    for whole in (True, False):
        for z, o, t, on in good(M, whole, content):
            for h in t:
                l = partner(M, h)
                k = tuple(on), o.tobytes(), l
                if k not in memo:
                    t0 = time.time()
                    N = order_list(M, o, on, light=l, top_=4)
                    memo[k] = N, {f"X {X:g}, {ms:.0e}": window(N, r["kY"], ms, X) for X in (1., 6.) for ms in (1e9, 1e10, 1e11)}, time.time() - t0
                    print(len(memo), "whole" if whole else "-", len(on), "on, light", l, {f"{a} {b:g}": dict(Counter(n)) for (a, b), n in memo[k][0].items()}, memo[k][1], round(memo[k][2], 1), "s", flush=True)
                res.append({"whole": whole, "z": z, "light": l, "on": len(on), "miss": memo[k][1], "orders": {f"{a} {b:g}": v for (a, b), v in memo[k][0].items()}})
    json.dump(res, open(TMP / f"bound_{content}.json", "w"), default=float)
    for k in res[0]["miss"]:
        for w in (True, False):
            v = [x["miss"][k][0] for x in res if x["whole"] == w]
            print(k, "SO(8) whole" if w else "nothing whole", "least, largest miss", min(v), max(v), "below 0.5:", sum(a < .5 for a in v), "of", len(v))


class Joint:
    """One integer programme for a set of values: D = 0, no lone F term up to `deg` fields, masses with the real sizes, least miss of the forces.

    Few (few_values_ilp.py) gives D = 0, F and the monomials.  Added: L_i >= tangents of log X_i from above (a relaxation, so the miss found is a LOWER bound of the true one and is recomputed after),
    an assignment of every pair to one term, the logarithm t of its mass, 1/alpha = x in [x0 - 1/2, x0 + 1/2] and the miss e.  A pair without a term up to `top` values is given the weight of a term of top + 1 values of size X = `loose`."""

    def __init__(self, M, r, z, ms=1e10, x0=21., deg=4, top=4, loose=6., mf=MF, xmax=6., light=None, slack=SLACK, only=None, mu=True, clash=True, whole=True, floor=.01, four=False, nested=False):
        from few_values_ilp import Few
        from guarded_build_sets import Fields, kinds
        from guarded_build_window import partner
        from m32_forces import top as mtop
        from m33_orders import Terms
        from sixth_susy_parity import parities
        self.M, self.r, self.ms, self.x0, self.top, self.mf, self.slack = M, r, ms, x0, top, mf, slack
        o = self.odd = (parities(M)[1] @ np.array(z) % 2).astype(bool)
        self.light = light or partner(M, 182)
        ks = [tuple(k) for k in kinds(M, o)]
        if four:
            o, ks = quarter(M, o, ks)
            self.odd = o
        d4 = [i for i, (n, _) in enumerate(M.al) if n == "D4"]
        E = self.E = Fields(M, o)
        W = self.W = Few(M, E, o, d4 if whole else (), deg=deg, clash=clash, floor=floor, xmax=xmax, off=() if only is None else set(map(int, M.at["N"])) - set(only))
        n = W.n
        if nested:                                                          # no lone term at any lower degree either: a short term balanced only by a longer one is refused
            for ms_ in W.F.values():
                for k in range(2, deg - 1):
                    low = [m for m in ms_ if len(m) <= k]
                    for m in low:
                        d = {}
                        for a in low:
                            if a != m:
                                d[W.mono(a)] = d.get(W.mono(a), 0) + 1
                        d[W.mono(m)] = d.get(W.mono(m), 0) - 1
                        W.add(d, 0, np.inf)
        T = self.T = Terms(E, W.C, top)
        self.int = [1] * n + [0] * n + [1] * (W.nv - 2 * n)
        self.lb, self.ub = [0.] * W.nv, [1.] * n + [xmax] * n + [1.] * (W.nv - 2 * n)
        L = [self.new(np.log(floor), np.log(xmax)) for _ in range(n)]
        for i in range(n):
            for p in (.05, .15, .4, .8, 1.4, 2.2, 3.2, 4.5, 6.):
                W.add({L[i]: 1, n + i: -1 / p}, -np.inf, np.log(p) - 1)
        hi = np.log(mtop(x0) / ms) / 2 / np.pi
        self.e, self.x = self.new(0, 50), self.new(x0 - .5, x0 + .5)
        G = []
        self.slots, self.u = [], {}
        for nm, y, q, A, B in ks:
            A = [a for a in A if a != self.light]
            if not A:
                continue
            f = .5 if (nm, y) == ("(1,2)", 0.) else 1.
            sw = len(A) > len(B)
            R, C = (B, A) if sw else (A, B)
            col = {b: {} for b in C}
            for a in R:
                t = self.new(0, hi)
                G.append((t, f * shifts2(nm, y)))
                u = self.new(0, 1, 1)
                self.u.setdefault((nm, y), []).append(u)
                row = {u: 1}
                agg = {t: 1, u: -(min(hi, self.c(top + 1, loose)) if loose else hi)}      # the same for all its terms at the largest size: tightens the relaxation
                W.add({t: 1, u: -(min(hi, self.c(top + 1, loose)) if loose else hi)}, 0, np.inf)   # loose = 0: a pair without a term weighs m_S
                for b in C:
                    ms_ = sorted({tuple(sorted(m)) for l in T.coupled((a, b)).values() for m in l}, key=len)
                    keep = []
                    for m in ms_:
                        if not any(set(k) <= set(m) for k in keep):
                            keep.append(m)
                    for m in keep:
                        v = self.new(0, 1, 1)
                        row[v] = 1
                        col[b][v] = 1
                        W.add({v: 1, self.mono(m): -1}, -np.inf, 0)
                        c = self.c(len(m), 1.)
                        big = c + len(m) * np.log(1 / floor) / 4 / np.pi
                        agg[v] = -max(0., self.c(len(m), xmax))
                        d = {t: 1, v: -big}
                        for i in m:
                            d[L[W.at[i]]] = d.get(L[W.at[i]], 0) + 1 / 4 / np.pi
                        W.add(d, c - big, np.inf)
                        self.slots.append((nm, y, q, a, b, m, v))
                W.add(row, 1, 1)
                W.add(agg, 0, np.inf)
            for d in col.values():
                if d:
                    W.add(d, -np.inf, 1)
        b0 = bare(x0, ms, mf)
        for j, k in enumerate((r["kY"], 1, 1)):
            d = {t: s[j] for t, s in G if s[j]}
            W.add({**d, self.x: k, self.e: -1}, -np.inf, b0[j])
            W.add({**d, self.x: k, self.e: 1}, b0[j], np.inf)
        # the doublet of the cubic top stays light: no mass term up to `top` values
        Ld = [int(i) for i in M.at["L+"] if not o[i]]
        Bs = next(B for nm, y, q, A, B in ks if (nm, y, q) == ("(1,2)", 3., False))
        assert len(Ld) == len(Bs)
        self.mu = {m for b in Bs for l in T.coupled((self.light, b)).values() for m in l}
        for m in self.mu if mu else ():
            W.add({self.mono(m): 1}, 0, 0)
        W.directions = lambda on: charges(M, np.array(on))

    def c(self, n, X):
        """log(M_string / largest mass) / 2 pi of a term with n values of size X"""
        from m32_forces import top
        return np.log(top(self.x0) / (self.slack * cap(self.x0, n, X))) / 2 / np.pi

    def new(self, a, b, whole=0):
        v = self.W.var()
        self.lb.append(a)
        self.ub.append(b)
        self.int.append(whole)
        return v

    def mono(self, m):
        k = self.W.nv
        v = self.W.mono(m)
        for _ in range(k, self.W.nv):
            self.lb.append(0.)
            self.ub.append(1.)
            self.int.append(1)
        return v

    def solve(self, limit, cost=None, gap=.02):
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import coo_matrix
        W = self.W
        t = [(a, k, v) for a, d in enumerate(W.rows) for k, v in d.items()]
        A = coo_matrix(([q[2] for q in t], ([q[0] for q in t], [q[1] for q in t])), shape=(len(W.rows), W.nv)).tocsr()
        c = np.zeros(W.nv)
        for k, v in (cost or {self.e: 1.}).items():
            c[k] = v
        z = milp(c, constraints=LinearConstraint(A, W.lo, W.hi), integrality=np.array(self.int), bounds=Bounds(np.array(self.lb), np.array(self.ub)), options={"time_limit": limit, "mip_rel_gap": gap})
        return z

    def least(self, limit=600, steps=40, cost=None, say=print):
        W, n = self.W, self.W.n
        for i in range(steps):
            t0 = time.time()
            z = self.solve(limit, cost)
            if z.x is None:
                say("cut", i, "status", z.status, z.message, "bound", z.mip_dual_bound, round(time.time() - t0))
                return None, z
            X = {W.C[j]: float(z.x[n + j]) for j in range(n) if z.x[j] > .5}
            k = W.directions(sorted(X))
            say("cut", i, "status", z.status, "miss", round(z.x[self.e], 3), "bound", round(z.mip_dual_bound, 3), "x", round(z.x[self.x], 2), "values", len(X), "forces left on matter", len(k), round(time.time() - t0), "s")
            if not len(k):
                return X, z
            v = np.random.default_rng(i).normal(size=len(k)) @ k
            W.add({W.at[f]: 1 for f in W.C if abs(self.M.P[f] @ v) > 1e-6}, 1, np.inf)
        return None, z


def joint(x0="21", ms="1e10", loose="6", deg="4", limit="600", mf="3e3", top="4", content="51", h="182", mu="1"):
    from guarded_build_window import partner
    M, r = string(int(content))
    z = good(M, True, int(content))[0][0]
    J = Joint(M, r, z, ms=float(ms), x0=float(x0), loose=float(loose), deg=int(deg), mf=float(mf), top=int(top), light=partner(M, int(h)), mu=mu == "1")
    print("programme:", J.W.nv, "variables,", len(J.W.rows), "rows,", len(J.slots), "mass terms; mu terms put off", len(J.mu), flush=True)
    X, q = J.least(float(limit), say=lambda *a: print(*a, flush=True))
    if X:
        print({k: round(v, 3) for k, v in sorted(X.items())})
        json.dump({"x0": x0, "ms": ms, "loose": loose, "deg": deg, "z": z, "X": X}, open(TMP / f"joint_{x0}_{ms}_{loose}_{deg}_{top}.json", "w"))


def decide(ms="1e10", top="5", deg="4", loose="0", mu="0", limit="900", xs="18,19,20,21,22,23,24", content="51", mf="3e3", h="182", xmax="6", slack="3", wide="0", err="0.5", cl="0", four="0", nested="0"):
    """wide = 1: only necessary conditions (D = 0 of the commuting part, SO(8) may break, values down to X = 1e-3).
    Is there a set of values with a miss of at most err?  For every 1/alpha of the string in [x - 1/2, x + 1/2]: a set, or a proof that there is none, or no answer in the time given"""
    from guarded_build_window import partner
    content = int(content)
    M, r = string(content)
    z = (orbits(M, good(M, True, content))[int(cl)][0] if cl != "0" else good(M, True, content)[0])[0]
    f = TMP / f"decide_{content}.jsonl"
    for x in xs.split(","):
        J = Joint(M, r, z, ms=float(ms), x0=float(x), loose=float(loose), deg=int(deg), mf=float(mf), top=int(top), light=partner(M, int(h)), mu=mu == "1", xmax=float(xmax), slack=float(slack), four=four == "1", nested=nested == "1", **({"clash": False, "whole": False, "floor": 1e-3} if wide == "1" else {}))
        J.ub[J.e] = float(err)
        t0 = time.time()
        X, q = J.least(float(limit), say=lambda *a: None, cost={J.e: 0.})
        o = {"content": content, "m_S": ms, "gauginos": mf, "masses to": top, "F to": deg, "loose": loose, "Higgs forced light": mu, "x": x, "xmax": xmax, "slack": slack, "h": h, "wide": wide, "miss allowed": err, "class": cl, "parity of order 4": four, "no lone term at every degree": nested, "answer": "set" if X else "none, proved" if q.status == 2 else "open", "X": X, "s": round(time.time() - t0)}
        print({k: v for k, v in o.items() if k != "X"}, len(X or ()), flush=True)
        open(f, "a").write(json.dumps(o) + "\n")


def orbits(M, Q):
    """classes of parities (z, odd, ...) under the hidden Weyl reflections, which are gauge symmetries: [(representative, number)]"""
    P, K, sm = M.P, np.c_[M.k, M.h], np.vstack([M.c, M.w, M.Y[None]])
    f = lambda x: [tuple(q) for q in np.round(np.c_[x, K] * 720).astype(int)]      # noqa: E731
    at = {q: i for i, q in enumerate(f(P))}
    G = [np.array([at[q] for q in f(P - np.outer(P @ a, a) * 2 / (a @ a))]) for a in M.g if np.abs(sm @ a).max() < 1e-6]
    N = M.at["N"]
    left = {}
    for q in Q:
        left.setdefault(q[1][N].tobytes(), []).append(q)
    out = []
    while left:
        k = next(iter(left))
        q, n, todo, seen = left[k][0], 0, [left[k][0][1]], {k}
        while todo:
            o = todo.pop()
            n += len(left.pop(o[N].tobytes(), []))
            for g in G:
                if (b := o[g][N].tobytes()) not in seen:
                    seen.add(b)
                    todo.append(o[g])
        out.append((q, n))
    return out


def count(content="51", whole="1"):
    M, _ = string(int(content))
    Q = good(M, whole == "1", int(content))
    a = M.at
    for q, n in orbits(M, Q):
        o = q[1]
        print(n, "parities; fields on", len(q[3]), "top doublets", list(q[2]), "odd and all: d", int(o[a["d"]].sum()), len(a["d"]), "~d", int(o[a["~d"]].sum()), len(a["~d"]), "Q", int(o[a["Q+"]].sum()), len(a["Q+"]), "H_u", int(o[a["Hu-"]].sum()), len(a["Hu-"]), "z", q[0], flush=True)


def heavy(top="5", deg="3", content="51", limit="600"):
    """forces apart: the largest number of extra pairs of every kind with a mass term up to `top` values, in one set with D = 0 and no lone F term up to `deg` fields"""
    M, r = string(int(content))
    z = good(M, True, int(content))[0][0]
    J = Joint(M, r, z, loose=0, deg=int(deg), top=int(top), mu=False)
    for k, u in J.u.items():
        q = J.solve(float(limit), cost=dict.fromkeys(u, 1.), gap=1e-6)
        print("masses to", top, "F to", deg, k, "rows", len(u), "without a term: least", None if q.x is None else round(q.fun), "proved bound", q.mip_dual_bound, flush=True)


def leftover(M, on):
    """charges, over all massless fields, of the one force that the fields `on` leave besides ours and the whole hidden groups (least charge 1), and its generator"""
    sm = np.vstack([M.c, M.w, M.Y[None]])
    s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    hid = M.g[(np.abs(M.g @ np.vstack([sm, M.P[on]]).T) < 1e-6).all(1)]
    A = np.vstack([sm, M.P[on], hid]) @ B.T
    K = np.linalg.svd(A)[2][np.linalg.matrix_rank(A, tol=1e-6):] @ B
    assert len(K) == 1, len(K)
    q = M.P @ K[0]
    u = np.abs(q[np.abs(q) > 1e-6]).min()
    return np.round(q / u).astype(int), K[0] / u


def quarter(M, o, ks):
    """The parity times a quarter turn of the leftover force: it squares to (-1)^q, q = 0 on ordinary matter, q odd exactly on the fields of fractional charge.
    Neutral fields of charge +-2 that were odd become even and may be on; the fractional pairs are no longer split by parity."""
    q, _ = leftover(M, np.array([i for i in neutral_even(M, o)]))
    N = M.at["N"]
    two = N[np.abs(q[N]) == 2]
    assert o[two].all() and not np.abs(q[N])[np.abs(q[N]) != 2].any()
    p = o.copy()
    p[two] = False
    out = {}
    for nm, y, par, A, B in ks:
        frac = {abs(int(q[i])) % 2 for i in (*A, *B)}
        assert len(frac) == 1
        k = (nm, y, "both") if frac == {1} else (nm, y, par)
        a, b = out.setdefault(k, ([], []))
        a += A
        b += B
    return p, [(*k, *v) for k, v in out.items()]


def spectrum(M, o, X, light, top=9, x=20., deep=24, four=False):
    """[(kind, 6Y, parity, list of (least number of values or None, largest mass in GeV or None, row, column))] with the real sizes; assignment with the largest product; pairs without a term up to `top` values are asked again up to `deep`"""
    from guarded_build_sets import Fields, kinds
    from m33_orders import Terms, least
    from scipy.optimize import linear_sum_assignment
    on, E = sorted(X), Fields(M, o)
    T, g = Terms(E, on, top), (4 * np.pi / x)**.5
    l = {i: np.log(.317 * g * X[i]**.5) for i in on}
    ks, out = [tuple(k) for k in kinds(M, o)], []
    if four:
        ks = quarter(M, o, ks)[1]
    for nm, y, q, A, B in ks:
        A = [a for a in A if a != light]
        if not A:
            continue
        t = [[max(((sum(l[i] for i in m), len(m)) for z in T.coupled((a, b)).values() for m in z), default=(-99., None)) for b in B] for a in A]
        i, j = linear_sum_assignment(-np.array([[c[0] for c in r] for r in t]))
        v = []
        for a, b in zip(i, j, strict=True):
            c = t[a][b]
            v.append((c[1], 1.94e17 * g / .317 * float(np.exp(c[0])) if c[1] else None, A[a], B[b]))
        n0 = sum(e[0] is None for e in v)
        if n0 and deep:
            L = np.array([[99 if (n := (t[a][b][1] or least(E, (A[a], B[b]), on, top=deep))) is None or n < 0 else n for b in range(len(B))] for a in range(len(A))])
            i, j = linear_sum_assignment(L)
            v = [(int(L[a, b]) if L[a, b] < 99 else None, 1.94e17 * g / .317 * float(np.exp(t[a][b][0])) if t[a][b][1] else None, A[a], B[b]) for a, b in zip(i, j, strict=True)]
        out.append((nm, y, q, sorted(v, key=lambda e: (e[0] is None, e[0] or 0, -(e[1] or 0)))))
    return out


def forces(S, kY, ms, x, mf=MF, slack=SLACK):
    """least miss at one 1/alpha: every pair between m_S and slack times its mass; a pair with a term but no size here gets 0.2^n of the unit (only for n > 9); one without a term weighs m_S"""
    from m32_forces import top
    G, b, hi = [], [], np.log(top(x) / ms) / 2 / np.pi
    for nm, y, _, v in S:
        for n, m, *_ in v:
            m = m or (cap(x, n, 1.) if n else 0.)
            G.append((.5 if (nm, y) == ("(1,2)", 0.) else 1.) * shifts2(nm, y))
            b.append((float(np.clip(np.log(top(x) / max(slack * m, ms)) / 2 / np.pi, 0, hi)), hi))
    G, r = np.array(G), bare(x, ms, mf) - x * np.array([kY, 1, 1])
    z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
    return float(z.fun)


def proton(M, o, X, light, x=20., top=9, S=None):
    """largest direct QQQL, uude and exchange of the even d pairs (coefficient 1, every mixing 1), and the least m_S for 2.4e34 years with gauginos at 3 TeV (bounds of m43_proton.py)"""
    import itertools

    from a2cubed_5_proton import LIMIT
    from guarded_build_sets import Fields
    from m33_orders import Terms
    on, a, g = sorted(X), M.at, (4 * np.pi / x)**.5
    T = Terms(Fields(M, o), on, top)
    l = {i: np.log(.317 * g * X[i]**.5) for i in on}
    f = lambda k, w: [int(i) for i in a[k] if o[i] == w]        # noqa: E731
    best = lambda F: max(((float(np.exp(sum(l[i] for i in m))), len(m)) for t in F for z in T.coupled(t, 0, True).values() for m in z), default=(0., None))   # noqa: E731
    two = itertools.combinations_with_replacement
    Q, L, u, d, e, D, Db = f("Q+", 1), f("L-", 1), f("u", 1), f("d", 1), f("e", 1), f("d", 0), f("~d", 0)
    r = {"QQQL": best([(*t, k) for t in two(Q, 3) if len(set(t)) > 1 for k in L]), "uude": best([(*t, i, j) for t in itertools.combinations(u, 2) for i in d for j in e]),
         "QQ~d": best([(*t, k) for t in two(Q, 2) for k in Db]), "QLd": best([(i, j, k) for i in Q for j in L for k in D]), "ue~d": best([(i, j, k) for i in u for j in e for k in Db]), "udd": best([(i, j, k) for i in u for j in d for k in D])}
    lim = lambda ms: LIMIT * ms * ms / MF * 16 * np.pi**2 / g**2          # largest coefficient 1 / GeV over g^2 of a term of four matter fields    # noqa: E731
    # direct: g^2 c / M_string (one more field: 1 / 5.27e17 g);  exchange: g c1 g c2 / M_d
    direct = max(r["QQQL"][0], r["uude"][0]) * g / 5.27e17
    md = min((m for nm, y, q, v in S or [] if (nm, y, q) == ("(3,1)", -2., False) for _, m, *_ in v if m), default=None)
    ex = max(r["QQ~d"][0] * r["QLd"][0], r["ue~d"][0] * r["udd"][0]) * g * g / md if md else 0.
    need = {k: (c / lim(1.))**.5 if c else 0. for k, c in (("direct", direct), ("exchange", ex))}
    return r, {"lightest even d pair": md, "least m_S (GeV)": need}


def stored(path):
    """the 12 stored sets of core_forces_51.json with the real sizes: masses, half charges, forces at several m_S, proton"""
    from guarded_build_window import partner
    from sixth_susy_parity import parities
    M, r = string(51)
    XP, out = parities(M)[1], []
    hid = M.g[(np.abs(M.g @ np.vstack([M.c, M.w, M.Y[None]]).T) < 1e-6).all(1)]
    free = np.abs(M.P @ hid.T).max(1) < 1e-6
    for n, q in enumerate(q for q in json.loads(Path(path).read_text())["sets"] if q["deg"] == 4 and q["whole"] and q["X"]):
        o, X = (XP @ np.array(q["z"]) % 2).astype(bool), {int(k): float(v) for k, v in q["X"].items()}
        S = spectrum(M, o, X, partner(M, 182), top=8, x=19.)
        half = [(nm, *e) for nm, y, _, v in S if y in (3., 0.) and nm != "(1,2)" or (nm, y) == ("(1,2)", 0.) for e in v]
        fr = [e for e in half if free[e[3]] or free[e[4]]]
        pr = proton(M, o, X, partner(M, 182), x=19., top=8, S=S)
        fo = {f"{ms:.0e}": min((round(forces(S, r["kY"], ms, x), 2), x) for x in np.arange(14., 24., .5)) for ms in (1e7, 1e8, 1e9, 1e10)}
        low = min((m for *_, m, _, _ in half if m), default=0)
        res = {"set": n, "values": len(X), "orders of the half charges": [e[1] for e in half], "never to 24": sum(e[1] is None for e in half), "components without hidden force": len(fr), "their orders": [e[1] for e in fr], "lightest with a term to 8 values (GeV)": low, "all orders": {f"{a} {b:g} {c}": [e[0] for e in v] for a, b, c, v in S}, "proton": pr, "miss": fo}
        out.append(res)
        print(res, flush=True)
    json.dump(out, open(TMP / "stored.json", "w"), default=float)


def final(file, ms="1e10", top="7", deg="6", limit="120"):
    """every set of a `decide` file again with its real masses (terms to `top` values in the sizes, none free), F to `deg` fields; spectrum and proton of the best sizes found"""
    out = []
    for n, q in enumerate(json.loads(t) for t in open(file)):
        if not q["X"] or q["m_S"] != ms or q["miss allowed"] != "0.5" or q["F to"] != "4":
            continue
        c = q["content"]
        M, r = string(c)
        k = q.get("class", "0")
        z = (orbits(M, good(M, True, c))[int(k)][0] if k != "0" else good(M, True, c)[0])[0]
        X0 = {int(a): b for a, b in q["X"].items()}
        from guarded_build_window import partner
        light = partner(M, int(q["h"]))
        four = q.get("parity of order 4", "0") == "1"
        J = Joint(M, r, z, light=light, four=four)
        g = {"set": n, "content": c, "h": q["h"], "values": len(X0), "F to 4, as found, real masses": None}
        for tag, d in (("F to 4", 4), (f"F to {deg}", int(deg))):
            J2 = Joint(M, r, z, ms=float(ms), x0=21., loose=0, deg=d, top=int(top), light=light, only=X0, mu=False, four=four)
            t = [(float(p.x[J2.e]), float(p.x[J2.x]), Y) for Y, p in [J2.least(float(limit), steps=5, say=lambda *a: None)] if Y]
            g[tag] = t[0][:2] + (len(t[0][2]),) if t else None
            if not t:
                break
            X0 = t[0][2]
        S = spectrum(M, J.odd, X0, light, top=int(top), x=21., deep=16, four=four)
        g |= {"X": X0, "miss": {m: min((round(forces(S, r["kY"], float(m), x), 2), x) for x in np.arange(15., 26., .5)) for m in ("1e7", "1e8", "1e9", "1e10")}, "orders": {f"{a} {b:g} {w}": [e[0] for e in v] for a, b, w, v in S}, "masses": {f"{a} {b:g} {w}": [e[1] and float(f"{e[1]:.1e}") for e in v] for a, b, w, v in S}, "proton": proton(M, J.odd, X0, light, x=21., top=int(top), S=S)}
        out.append(g)
        print(g, flush=True)
        json.dump(out, open(TMP / f"final_{Path(file).stem}.json", "w"), default=float)


def lost(M, C, ks, sets):
    """for every set of fields that a symmetry with W charged leaves neutral: how many extra pairs that symmetry leaves without mass at every order (a mass term needs the pair to have the charge of W)"""
    from asym_planes_scan import basis
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching as match
    from sixth_shifts_right import PLANE, R
    n, V, W = M.P.shape[1], np.c_[M.P, M.k, M.h], np.r_[np.zeros(M.P.shape[1] + 8), 1, 1, 1]
    lam = np.vstack([[np.r_[np.zeros(n), -x, np.eye(3)[a]] for a in range(3) for x in R[PLANE[a]]], [np.r_[a, np.zeros(11)] for a in (*M.c, *M.w, *next(s for a, s in M.al if a == "D4"))]])
    B = basis(np.vstack([V[C], lam, W]))
    f = lambda x: np.round(x @ np.linalg.pinv(B)).astype(int)            # noqa: E731
    K = kernel(f(lam), 3)
    XK, wK, T = f(V[C]) @ K.T % 3, f(W) @ K.T % 3, []
    for nm, y, q, A, D in ks:
        s = (V[A][:, None] + V[D][None]).reshape(-1, V.shape[1])
        c = f(s)
        T.append((nm, y, q, A, D, (np.abs(c @ B - s).max(1) < 1e-6).reshape(len(A), len(D)), (c @ K.T % 3).reshape(len(A), len(D), -1)))
    out, best, full = Counter(), (99,), []
    m = lambda a: int((match(csr_matrix(a)) >= 0).sum()) if a.size and a.any() else 0      # noqa: E731
    for y in sets:
        ch, n = kernel(XK[y], 3), {}
        for nm, y6, q, _, _, ins, c in T:
            a = ins & (((c - wK) @ ch.T % 3) == 0).all(2)
            if (nm, y6, q) == ("(1,2)", 3., False):
                n["Higgs doublets, beyond one light pair"] = max(min(a.shape) - 1 - m(a), 0)
            else:
                n[f"{nm} {y6:g} {q}"] = (min(a.shape) - m(a)) / (2 if (nm, y6) == ("(1,2)", 0.) else 1)
        k = sum(n.values())
        out[k] += 1
        if not k:
            full.append(([C[i] for i in np.flatnonzero(y)], ch))
        if k < best[0]:
            best = k, int(y.sum()), n
    print("    extra pairs that the symmetry keeps without mass: number of sets", dict(sorted(out.items())), "; best", best, flush=True)
    pickle.dump(full, open(TMP / "full.pkl", "wb"))


def exact(ms="1e8", top="8", limit="200"):
    """the sets with a symmetry of order 3 under which W is charged, D = 0, only our forces and no pair kept massless by it: F, masses, Higgs, forces, proton"""
    from guarded_build_sets import Fields
    from guarded_build_window import partner
    from m33_orders import Terms, least
    M, r = string(51)
    z, _, tops, _ = good(M, True, 51)[0]
    G, out = Group(M), []
    for n, (S, _) in enumerate(pickle.loads((TMP / "full.pkl").read_bytes())):
        for h in tops:
            light = partner(M, h)
            J = Joint(M, r, z, light=light, four=True, only=S)
            o, E = J.odd, Fields(M, J.odd)
            C, a = neutral_even(M, o), M.at
            T = Terms(E, S, int(top))
            F = {k: {d: len(v) for d, v in t.items()} for k in C if (t := T.coupled((k,)))}
            g = {"set": n, "h": h, "on": S, "commuting forces left on matter": len(charges(M, np.array(S))), "rank": int(np.linalg.matrix_rank(M.P[S], tol=1e-6)), "W of the set alone": {d: len(v) for d, v in T.coupled(()).items()}, "F equations not empty {field: {values: terms}}": F}
            L = [int(i) for i in a["L+"] if not o[i]]
            g["mu orders to 24: rows H_u, columns H_d"] = {int(i): [least(E, (int(i), j + 0), S, top=24) for j in [int(partner_down(M, l)) for l in L]] for i in [partner(M, int(k)) for k in a["Hu-"] if not o[k]]}
            for x in (18., 19., 20., 21.):
                J2 = Joint(M, r, z, ms=float(ms), x0=x, loose=0, deg=4, top=int(top), light=light, only=S, mu=False, four=True)
                Y, p = J2.least(float(limit), steps=6, say=lambda *a: None)
                if Y and ("miss, 1/alpha" not in g or p.x[J2.e] < g["miss, 1/alpha"][0]):
                    g["miss, 1/alpha"], g["X"] = (round(float(p.x[J2.e]), 3), round(float(p.x[J2.x]), 2)), Y
            if "X" in g:
                X = g["X"]
                Sp = spectrum(M, o, X, light, top=int(top), x=19., deep=24, four=True)
                g |= {"values": len(X), "miss at m_S": {m: min((round(forces(Sp, r["kY"], float(m), x), 2), float(x)) for x in np.arange(12., 26., .5)) for m in ("1e7", "1e8", "1e9", "1e10")},
                      "orders": {f"{a_} {b:g} {w}": [e[0] for e in v] for a_, b, w, v in Sp}, "masses": {f"{a_} {b:g} {w}": [e[1] and float(f"{e[1]:.1e}") for e in v] for a_, b, w, v in Sp}, "proton": proton(M, o, X, light, x=19., top=int(top), S=Sp)}
                v = np.zeros(len(M.P))
                v[list(X)] = np.sqrt(list(X.values()))
                g["D: commuting, roots"] = float(np.abs(G.U @ (M.P.T @ v**2) + G.U @ G.anom / 12).max()), float(max(abs(v @ m @ v) for m in G.E.values()))
                g["forces left, of"] = G.left(v)[0], G.dim
            out.append(g)
            print(g, flush=True)
            json.dump(out, open(TMP / "exact.json", "w"), default=lambda t: t.item() if hasattr(t, "item") else str(t))


def partner_down(M, l):
    """the component of the same doublet with the other weak charge"""
    j = np.flatnonzero((np.abs(M.P - M.P[l] + M.w[0]).max(1) < 1e-6) & (np.abs(M.k - M.k[l]).max(1) < 1e-6) & (np.abs(M.h - M.h[l]).max(1) < 1e-6))
    assert len(j) == 1
    return int(j[0])


def heaviest(E, F, on, l, top=30):
    """(number of values, log of the product of 0.317 g X^(1/2)) of the heaviest term of any order up to `top` with the fields F: the programme of m33_orders.least with the real sizes as cost"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from sixth_shifts_right import PLANE, R
    w, v = E.w, (E.X[list(F)].sum(0) if len(F) else np.zeros(E.X.shape[1])) / 72
    B, X = E.X[on] / 72, E.X / 72
    U = np.linalg.svd(X[:, :w], full_matrices=False)
    U = U[2][U[1] > 1e-6]
    r = np.concatenate([R[p] for p in PLANE])
    pl = np.concatenate([-np.eye(3)[:, [a] * len(p)] for a, p in enumerate(PLANE)], axis=1)
    A = np.vstack([np.c_[U @ B[:, :w].T, np.zeros((len(U), len(r)))], np.c_[B[:, w:w + 8].T, r.T], np.c_[B[:, w + 8:].T, pl]])
    b = np.r_[-U @ v[:w], -v[w:w + 8], 1 - v[w + 8:]]
    n = np.r_[np.ones(len(on)), np.zeros(len(r))]
    z = milp(np.r_[[-l[i] for i in on], np.zeros(len(r))], constraints=[LinearConstraint(A, b - 1e-5, b + 1e-5), LinearConstraint(n[None], max(0, 3 - len(F)), top)], integrality=np.ones(len(n)), bounds=Bounds(0, top), options={"time_limit": 60})
    return None if z.x is None else (int(round(n @ z.x)), -float(z.fun))


def place(file, ms="1e8", deg="6", content="51", top="7", x="19", fix="0"):
    """a stored set: sizes chosen again for the forces at m_S (terms to `top` values), then everything with the mass of every pair at its true order"""
    from guarded_build_sets import Fields, kinds
    from guarded_build_window import partner
    from m33_orders import least
    from scipy.optimize import linear_sum_assignment
    q = json.loads(Path(file).read_text())
    q = q[0] if isinstance(q, list) else q
    M, r = string(int(content))
    z = q.get("z") or good(M, True, int(content))[0][0]
    light, X0 = partner(M, int(q["h"])), {int(a): b for a, b in q["X"].items()}
    J = Joint(M, r, z, ms=float(ms), x0=float(x), loose=0, deg=int(deg), top=int(top), light=light, only=X0, mu=False)
    Y, p = (X0, None) if fix == "1" else J.least(300, steps=5)
    if not Y:
        print("no sizes", p.message)
        return
    o, on, E, xs = J.odd, sorted(Y), Fields(M, J.odd), p.x[J.x] if p else float(x)
    g = (4 * np.pi / xs)**.5
    l = {i: np.log(.317 * g * Y[i]**.5) for i in on}
    S, half = [], []
    hid = M.g[(np.abs(M.g @ np.vstack([M.c, M.w, M.Y[None]]).T) < 1e-6).all(1)]
    free = np.abs(M.P @ hid.T).max(1) < 1e-6
    for nm, y, par, A, B in kinds(M, o):
        A = [a for a in A if a != light]
        if not A:
            continue
        t = [[heaviest(E, (a, b), on, l) for b in B] for a in A]
        c = np.array([[99. if u is None else -u[1] for u in v] for v in t])
        i, j = linear_sum_assignment(c)
        v = [(t[a][b] and t[a][b][0], t[a][b] and 1.94e17 * g / .317 * float(np.exp(t[a][b][1])), A[a], B[b]) for a, b in zip(i, j, strict=True)]
        S.append((nm, y, par, sorted(v, key=lambda e: -(e[1] or 0))))
        if (nm, y) in (("(1,1)", 3.), ("(1,2)", 0.)):
            half += [(nm, *e, bool(free[e[2]] and free[e[3]])) for e in v]
    G = Group(M)
    v = np.zeros(len(M.P))
    v[on] = np.sqrt([Y[i] for i in on])
    C = neutral_even(M, o)
    from m33_orders import Terms
    T = Terms(E, on, 9)
    alone = {}
    for k in C:
        for d, t in T.coupled((k,), top=9).items():
            alone.setdefault(k, {})[d] = len(t)
    out = {"file": str(Path(file).name), "z": z, "h": q["h"], "m_S": ms, "F to": deg, "X": Y, "values": len(Y), "free scales": len(Y) - int(np.linalg.matrix_rank(M.P[on], tol=1e-6)), "miss, 1/alpha (terms to top)": p and [round(float(p.x[J.e]), 3), round(float(xs), 2)],
           "miss with every true mass": {m: {str(s): min((round(forces(S, r["kY"], float(m), a, slack=s), 2), float(a)) for a in np.arange(12., 26., .5)) for s in (1, 3, 10)} for m in ("1e7", "1e8", "1e9", "1e10")},
           "pairs: values, GeV": {f"{a} {b:g} {'odd' if w else 'even'}": [(e[0], e[1] and float(f"{e[1]:.1e}")) for e in t] for a, b, w, t in S}, "half charges without a hidden force: values, GeV": sorted((e[1], float(f"{e[2]:.1e}")) if e[1] else (99, 0.) for e in half if e[5]),
           "proton": proton(M, o, Y, light, x=float(xs), top=9, S=S), "D: commuting, roots": [float(np.abs(G.U @ (M.P.T @ v**2) + G.U @ G.anom / 12).max()), float(max(abs(v @ m @ v) for m in G.E.values()))], "forces left, of": [G.left(v)[0], G.dim],
           "least term of W made of the values alone, to 30": least(E, (), on, top=30), "F equations with a term to 9 values {field: {values: terms}}": alone,
           "mu of the light doublet, least order to 24": [least(E, (light, b), on, top=24) for b in next(B for nm, y, w, A, B in kinds(M, o) if (nm, y, bool(w)) == ("(1,2)", 3., False))]}
    print(json.dumps(out, default=float), flush=True)
    json.dump(out, open(TMP / f"place_{content}_{ms}_{deg}_{Path(file).stem}.json", "w"), default=float, indent=0)


def hidden(file=None):
    """the force that the values of the 192 parities leave: who feels it, traces, mixing with Y (tree level, and one loop with the masses of a `place` file)"""
    M, _ = string(51)
    _, o, _, on = good(M, True, 51)[0]
    q, v = leftover(M, np.array(on))
    P, Y, N = M.P, M.P @ M.Y, M.at["N"]
    t3 = np.round(P @ M.w[0]) / 2
    a = np.round(P @ M.c.T)
    f = np.round(Y + t3 - (a[:, 0] * 2 + a[:, 1] * 4) / 3 * 1., 4)
    print("charges {q: fields}", dict(Counter(q.tolist())), "; q odd exactly for fractional charge (centre of colour taken out):", bool(((np.abs(f - np.round(f)) > 1e-3) == (q % 2 != 0)).all()))
    print("on ordinary matter: greatest |q|", int(np.abs(q[np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "L-", "e", "Hu-")])]).max()), "; neutral fields with q = 2 or -2:", [int(i) for i in N if abs(q[i]) == 2], "all odd:", bool(o[N][np.abs(q[N]) == 2].all()))
    print("sums over the massless fields: q", q.sum(), "q^3", (q**3).sum(), "q Y^2", round(float((q * Y * Y).sum()), 6), "q^2 Y", round(float((q * q * Y).sum()), 6), "q Y", round(float((q * Y).sum()), 6), "; tree overlap with Y", float(v @ M.Y), "; |v|^2", round(float(v @ v), 4))
    if file:
        from guarded_build_sets import kinds
        from m32_forces import top
        d = json.loads(Path(file).read_text())
        x, e = 19.5, 0.
        for nm, y, w, A, B in kinds(M, o):
            m = d["pairs: values, GeV"].get(f"{nm} {y:g} {'odd' if w else 'even'}")
            if m and any(q[i] for i in (*A, *B)):
                dim = {"(3,1)": 3, "(1,1)": 1, "(1,2)": 1}[nm]
                mean = np.mean([np.log(top(x) / t[1]) for t in m])               # which charge sits in which pair is not followed: the mean logarithm of the kind
                e += dim * mean * float((q[A] * Y[A]).sum() + (q[B] * Y[B]).sum())
        g2 = 4 * np.pi / x
        print("one-loop kinetic mixing, about", g2 / (5 / 3 * 2 * v @ v)**.5 / 8 / np.pi**2 * e)


def balance(file, ms="1e10", top="9"):
    """the F equations up to four fields of a `place` set with coefficients 1: every one has two terms; sizes with equal terms and D = 0 (phases counted apart), as near as possible to the stored ones, and the forces there"""
    from guarded_build_sets import Fields
    from guarded_build_window import partner
    from m33_orders import Terms
    from scipy.optimize import least_squares
    from sixth_susy_parity import parities
    d = json.loads(Path(file).read_text())
    M, r = string(51)
    o = (parities(M)[1] @ np.array(d["z"]) % 2).astype(bool)
    X = {int(a): b for a, b in d["X"].items()}
    on, at = sorted(X), {f: n for n, f in enumerate(sorted(X))}
    T = Terms(Fields(M, o), on, 3)
    R = []
    for k in neutral_even(M, o):
        m = [t for l in T.coupled((k,)).values() for t in l]
        if m:
            assert len(m) == 2, (k, m)
            e = np.zeros(len(on))
            for i in m[0]:
                e[at[i]] += 1
            for i in m[1]:
                e[at[i]] -= 1
            R.append(e)
    R = np.array(R)
    P, A = M.P[on], M.P.sum(0)
    s = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    q, a = P @ B.T, B @ A / 12
    print("equations", len(R), "independent ratios", np.linalg.matrix_rank(R), "; with the charges", np.linalg.matrix_rank(np.vstack([R, q.T])), "values", len(on))
    x0, best = np.log([X[i] for i in on]), None
    for n in range(20):
        g = np.random.default_rng(n).normal(size=len(on)) * .5 * (n > 0)
        z = least_squares(lambda t: np.r_[(q.T @ np.exp(t) + a) * 30, R @ t * 10, (t - x0) * .01], np.clip(x0 + g, np.log(.011), np.log(5.99)), bounds=(np.log(.01), np.log(6.)), xtol=1e-14, ftol=1e-14)
        z = least_squares(lambda t: np.r_[(q.T @ np.exp(t) + a) * 30, R @ t * 10], z.x, bounds=(np.log(.01), np.log(6.)), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        v = float(np.abs(z.fun).max())
        if v > 1e-6:
            continue
        Y = dict(zip(on, np.exp(z.x).tolist(), strict=True))
        S = spectrum(M, o, Y, partner(M, int(d["h"])), top=int(top), x=20., deep=0)
        f = {m: min((round(forces(S, r["kY"], float(m), x), 2), float(x)) for x in np.arange(14., 26., .5)) for m in ("1e7", "1e8", "1e9", "1e10")}
        print(n, "violation", v, {m: f[m] for m in f}, flush=True)
        if best is None or f[ms][0] < best[0]:
            best = f[ms][0], Y, f, proton(M, o, Y, partner(M, int(d["h"])), x=20., top=8, S=S)
    print("best", best)
    if best:
        json.dump(best, open(TMP / "balance.json", "w"), default=float)


def neutral_even(M, odd):
    d4 = next(s for n, s in M.al if n == "D4")
    return [int(i) for i in M.at["N"] if not odd[i] and np.abs(d4 @ M.P[i]).max() < 1e-6]


def lattice(M, C):
    """(coordinates of the fields C, of W, of the relations): charges and right momenta; relations = one more root of plane a on the right (rule FINE), roots of our forces and of the SO(8)"""
    from asym_planes_scan import basis
    from sixth_shifts_right import PLANE, R
    n = M.P.shape[1]
    d4 = next(s for a, s in M.al if a == "D4")
    lam = np.vstack([[np.r_[np.zeros(n), -x, np.eye(3)[a]] for a in range(3) for x in R[PLANE[a]]], [np.r_[a, np.zeros(11)] for a in (*M.c, *M.w, *d4)]])
    V, W = np.c_[M.P, M.k, M.h][C], np.r_[np.zeros(n + 8), 1, 1, 1]
    B = basis(np.vstack([V, lam, W]))
    inv = np.linalg.pinv(B)
    out = [np.round(x @ inv).astype(int) for x in (V, W, lam)]
    assert np.abs(out[0] @ B - V).max() < 1e-6 and np.abs(out[2] @ B - lam).max() < 1e-6
    return out


def kernel(L, p):
    A, piv, k, r = L.copy() % p, [], 0, L.shape[1]
    for c in range(r):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        A[k] = A[k] * pow(int(A[k, c]), -1, p) % p
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] = (A[j] - A[j, c] * A[k]) % p
        piv.append(c)
        k += 1
        if k == len(A):
            break
    out = []
    for c in (c for c in range(r) if c not in piv):
        z = np.zeros(r, int)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -A[i, c] % p
        out.append(z)
    return np.array(out)


def rsym(content="51", four="0"):
    """every symmetry of order 2 or 3 of the couplings under which W is charged: the even fields it leaves neutral, and whether they allow D = 0 and leave no force on ordinary matter"""
    from sixth_susy_parity import parities
    M, _ = string(int(content))
    z = good(M, True, int(content))[0][0]
    from guarded_build_sets import kinds
    odd, ks = (parities(M)[1] @ np.array(z) % 2).astype(bool), None
    ks = [tuple(k) for k in kinds(M, odd)]
    if four == "1":
        odd, ks = quarter(M, odd, ks)
    C = neutral_even(M, odd)
    X, w, L = lattice(M, C)
    P, A = M.P[C], M.P.sum(0)
    s = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
    Bq = s[2][s[1] > 1e-6]
    q0, a0, nc = P @ Bq.T, Bq @ A, len(C)
    print("fields", nc, "rank of the charges", len(Bq), "free rank of the couplings", X.shape[1] - np.linalg.matrix_rank(L.astype(float)), flush=True)
    for p in (2, 3):
        K = kernel(L, p)
        wK = K @ w % p
        print("order", p, ":", p, "^", len(K), "characters; charge of W on the generators", wK.tolist(), flush=True)
        if not wK.any():
            continue
        XK, cuts, zero, t0 = K @ X.T % p, [], {}, time.time()
        pw = p**np.arange(len(K))
        for a in range(0, p**len(K), 1 << 16):
            c = (np.arange(a, min(a + (1 << 16), p**len(K)))[:, None] // pw) % p
            c = c[c @ wK % p == 1]
            q = np.rint(c.astype(np.float32) @ XK.astype(np.float32)).astype(np.int64) % p
            b = q == 0
            for n in cuts:
                if not len(b):
                    break
                b = b[(b & n).any(1)]
            for y in np.unique(np.packbits(b, axis=1), axis=0):
                zero[y.tobytes()] = 1
        S = np.array([np.unpackbits(np.frombuffer(k, np.uint8))[:nc] for k in zero]).astype(bool)
        S = S[np.argsort(-S.sum(1), kind="stable")]
        print("    different sets", len(S), "largest", S.sum(1).max(), round(time.time() - t0), "s", flush=True)
        ok, why = [], Counter()
        while len(S):
            y, S = S[0], S[1:]
            on = np.flatnonzero(y)
            lp = linprog(np.zeros(len(on)), A_eq=q0[on].T, b_eq=-a0 / 12, bounds=(0, None)) if len(on) else None
            if lp is None or lp.status:
                # direction v with charge >= 0 on the set and the anomaly on the same side: some field with the other sign is needed; as few of them as possible
                m = len(Bq)
                l = linprog(np.r_[np.zeros(m), np.ones(nc)], A_eq=np.r_[a0, np.zeros(nc)][None], b_eq=[1], A_ub=np.r_[np.c_[-q0[on], np.zeros((len(on), nc))], np.c_[-q0, -np.eye(nc)]], b_ub=np.zeros(len(on) + nc), bounds=[(None, None)] * m + [(0, None)] * nc)
                need = l.x[m:] > 1e-7
                why["D = 0"] += 1
            else:
                k = charges(M, np.array(C)[on])
                if not len(k):
                    ok.append(y)
                    continue
                need = np.abs(P @ (np.random.default_rng(0).normal(size=len(k)) @ k)) > 1e-6
                why["a force left on matter"] += 1
            assert not (need & y).any()
            S = S[(S & need).any(1)]
        print("    conditions used", dict(why), "; sets with D = 0 and only our forces on ordinary matter:", len(ok), "sizes", dict(Counter(int(y.sum()) for y in ok)), round(time.time() - t0), "s", flush=True)
        pickle.dump([[C[i] for i in np.flatnonzero(y)] for y in ok], open(TMP / f"rsym_{content}_{p}_{four}.pkl", "wb"))
        lost(M, C, ks, ok)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
