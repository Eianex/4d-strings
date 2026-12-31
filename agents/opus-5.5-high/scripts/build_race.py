# ruff: noqa: E501, E741
r"""BUILD-RACE: two hidden forces, their matter and one dilaton  (report build-race.md, R17417 to R17436)

Conventions of hidden_condense_min / dilaton_target: x = 1/alpha of a level-one group at the string scale = 4 pi Re S, C = dual Coxeter number, b = 3 C - T, P = D^(1/C), D = product of (mass / M_s)^T.
map     : fast group C1, slow group C2, factor r = P2/P1: x, gravitino, and what a factor 3 in r does; pairs inside 1/alpha 20-30 (one copy) or 10-15 (two copies: visible 1/alpha = 2 x) with m_3/2 1e6 to 1e9 GeV
charge  : in the stored strings with two hidden groups whole: the charge of D_1 and D_2 under every U(1) (exact spectrum); D_2 / D_1 = N must be neutral
masses  : the same strings, all allowed neutral values on at the most even D = 0 point: least-order determinants D_1 and D_2, then x and m_3/2 that the race itself gives (nothing left to choose but order-one coefficients)
tally   : stored lists only: does the larger hidden group carry more matter?
slide   : slide STRING [least X] [gravitino asked, GeV] [largest X]: moves along the sizes that D = 0 leaves free until the forces balance;  check STRING: tests of the point kept in ../data/build_race.json
Run from this folder: mkdir -p /tmp/build-race; PYTHONPATH=../../../src:. python build_race.py COMMAND [string]
"""
import json
import sys
from math import exp, log, pi

import numpy as np
from dilaton_target import GROUPS, RANK, needed, race
from scipy.optimize import brentq

COX = {"A1": 2, "A2": 3, "A3": 4, "D3": 4, "A4": 5, "A5": 6, "D4": 6, "D5": 8}
STRINGS = {"M38": ("D3:4", "D4:5"), "M38b": ("D3:4", "D4:5"), "M35": ("A2:5", "A4:6"), "M39": ("D3:4", "A4:3"), "L60": ("A2:4", "D3:6")}      # L60 = V (17,1,60,114,56,1) of sixth_lattices, k_Y 8/3


def data(f):
    return json.load(open(f"../data/{f}"))


def solve_x(C1, C2, r):
    """x of the supersymmetric extremum for P2/P1 = r; None if it is not there for x > 0.3"""
    f = lambda x: log(needed(x, (C1, 1), (C2, 1)) / r)                                      # noqa: E731
    return brentq(f, .3, 300) if f(.3) > 0 > f(300) else None


def table():
    for tag, lo, hi, room in (("one copy: x = 1/alpha from 20 to 30, hidden rank up to 18", 20, 30, 18), ("two copies: x from 10 to 15, hidden rank up to 14", 10, 15, 14)):
        print(tag, "\n  fast x slow | rank | x range | m_3/2 there (GeV) | P2/P1 asked | relative step (C2-C1)/C2 | m_3/2 moves by, if P2/P1 moves by 3 | least heavy T2 at mass 0.1, 0.01 M_s")
        n = natural = 0
        for a, g1 in GROUPS.items():
            for b, g2 in GROUPS.items():
                C1, C2 = g1[0], g2[0]
                if C1 >= C2 or RANK[a] + RANK[b] > room:
                    continue
                w = [x for x in np.arange(lo, hi + .01, .25) if 1e6 <= race(x, g1, g2) <= 1e9]
                if not w:
                    continue
                n += 1
                r = [needed(x, g1, g2) for x in (w[0], w[-1])]
                natural += r[0] >= .1
                xm = (w[0] + w[-1]) / 2
                q = needed(xm, g1, g2)
                y = [solve_x(C1, C2, q * z) for z in (3, 1 / 3)]
                mv = race(y[0], g1, g2) / race(y[1], g1, g2) if all(y) else float("nan")
                print(f"  {a} x {b} | {RANK[a] + RANK[b]} | {w[0]:g}-{w[-1]:g} | {race(w[0], g1, g2):.0e} to {race(w[-1], g1, g2):.0e} | {r[0]:.1e} to {r[1]:.1e} | {(C2 - C1) / C2:.2f} | {mv**.5:.0e} | {C2 * log(1 / q) / log(10):.1f}, {C2 * log(1 / q) / log(100):.1f}")
        print("  pairs", n, "; with P2/P1 of at least 1/10 somewhere:", natural)


def string(name):
    from sixth_lattices_tests import model
    if name in ("M38", "M38b"):
        V = {"M38": [18, 0, 37, 63, 110, 3], "M38b": [18, 0, 37, 78, 56, 3]}[name]
        r = next(q for q in data("forces_filter.json")["pass both"] if q["V"] == V)
        z = next(m["z"] for m in r["models"] for h in m["hidden pairs"] if h.get("never massive") == 0 and not h["U(1) left"])
        return model("d4", r | {"y": np.array(r["y"]), "V": tuple(V)}), z
    if name == "L60":
        r = next(q for q in data("sixth_lattices.json")["survivors"] if q["V"] == [17, 1, 60, 114, 56, 1])
        q = r["by rank at three fields"][0]
        return model("d4", {"V": tuple(r["V"]), "c": r["colour"], "w": r["weak"], "y": np.array(r["y"]), "kY": r["k_Y"]}), q["z"]
    r = data("low_ky_m39.json") if name == "M39" else next(q for q in data("sixth_lattices.json")["finalists"] if q["V"] == [41, 2, 262, 179, 1])
    z = r["result"]["z"] if name == "M39" else r["z"]
    return model("a5", {"V": tuple(r["V"]), "c": r["c"], "w": r["w"], "y": np.array(r["y"]), "kY": 1.4 if name == "M39" else r["kY"]}), z


def tally():
    """Stored lists only: pairs of different hidden groups with C1 >= 3 in one string.  To hold the dilaton the larger must be weighed down more: T2/C2 > T1/C1 (all masses alike)"""
    C = COX | {"A6": 7, "A7": 8, "A8": 9, "A9": 10, "A11": 12, "D6": 10, "D7": 12, "E6": 12, "E7": 18}
    d, L = data("sixth_shifts.json")["short"], data("sixth_lattices.json")["survivors"]
    lists = {"daughters of M30 and M31 (sixth_shifts, short list)": [([(n, C[n], b + 3 * C[n], None) for n, _, b in r["hidden"]], (r.get("parent"), r.get("n"))) for r in d],
             "survivors of three lattices (sixth_lattices)": [([(n.split(":")[0], *v) for n, v in r["two hidden groups"]["groups"].items()], (r["V"], r["k_Y"], r["log10 largest m_S"])) for r in L]}
    for tag, rows in lists.items():
        n, more, right = 0, 0, []
        for h, lab in rows:
            for a in h:
                for b in h:
                    if 3 <= a[1] < b[1]:
                        n += 1
                        more += b[2] > a[2]
                        if b[2] / b[1] > a[2] / a[1]:
                            right.append((a, b, lab))
        print(tag, ": strings", len(rows), "pairs", n, "; larger group with more matter", more, "; with more matter per unit of C", len(right))
        for r in right[:12]:
            print("    ", r)


def weight(M, s):
    """T carried by every component"""
    return ((M.P @ np.linalg.pinv(s) @ s)**2).sum(1) / len(s) / 2


def charge(*names):
    for n in names or STRINGS:
        M, _ = string(n)
        A, q = M.P.sum(0), []
        print(n, "chiral components", len(M.P), "A.A", round(float(A @ A), 3))
        for g in STRINGS[n]:
            s = M.al[int(g.split(":")[1])][1]
            t = weight(M, s)
            # a mass of a pair takes minus the charge of the pair; D = product of masses^(T of the pair) with T(N + Nbar) = 1
            q.append(-2 * (t[:, None] * (M.P @ (np.eye(len(A)) - np.linalg.pinv(s) @ s))).sum(0))
            print("  ", g, "C", COX[g[:2]], "level", round(2 / float(s[0] @ s[0]), 2), "T", round(float(t.sum()), 2), "b", round(3 * COX[g[:2]] - float(t.sum()), 2), "charge of D along A:", round(float(q[-1] @ A / (A @ A)), 5) if A @ A > 1e-6 else "no anomalous U(1)")
        print("   largest charge of D_2 / D_1 under any U(1):", f"{np.abs(q[1] - q[0]).max():.1e}", "; size of the charge of D_1:", round(float(np.abs(q[0]).max()), 4))


def multiplets(M, F, S):
    """(highest component, lowest = opposite weight component of the dual pairing, weight labels, real) of the multiplets of the group with simple roots S (stacked) that meet F"""
    q = np.round(M.P @ S.T).astype(int)
    pr = np.linalg.pinv(S) @ S
    G = S @ S.T
    height = 2 * np.linalg.solve(G / 2 * 1., np.ones(len(S)))                                 # 2 rho-check . weight = q . height / 2 (simply laced, norm 2)
    out = []
    for f in F:
        if (q[f] < 0).any():
            continue
        rest = M.P[f] - pr @ M.P[f]
        twin = [j for j in F if np.abs(M.P[j] - M.P[f]).max() < 1e-5 and np.abs(M.k[j] - M.k[f]).max() < 1e-5 and np.abs(M.h[j] - M.h[f]).max() < 1e-5 and M.K[j] == M.K[f]]
        same = [j for j in F if np.abs(M.P[j] - pr @ M.P[j] - rest).max() < 1e-5 and np.abs(M.k[j] - M.k[f]).max() < 1e-5 and np.abs(M.h[j] - M.h[f]).max() < 1e-5 and M.K[j] == M.K[f]]
        low = [j for j in same if (q[j] <= 0).all()]
        assert len(low) == len(twin), f
        j = low[twin.index(f)]
        out.append((int(f), int(j), tuple(q[f]), tuple(-q[j]), round(float(q[f] @ height) / 2) % 2 == 0))
    return out


def determinant(M, odd, on, X, S, s, g, top=14):
    """largest monomial of D = prod m^T of the hidden group s: least-cost perfect matching (self pairs allowed for real multiplets); masses in M_s"""
    from core_hidden56 import in_cone, largest
    from guarded_build_sets import Fields
    from scipy.optimize import Bounds, LinearConstraint, milp
    F8 = [int(i) for i in np.flatnonzero(np.abs(M.P @ s.T).max(1) > .5)]
    mu, W = multiplets(M, F8, S), Fields(M, odd)
    t = weight(M, s)
    q = np.round(M.P @ S.T).astype(int)
    pr = np.linalg.pinv(S) @ S
    size = {f: .317 * g * x**.5 for f, x in X.items()}
    E, memo = [], {}
    for a, (f, _, wf, _, real) in enumerate(mu):
        dim = [j for j in F8 if (np.abs(M.P[j] - pr @ M.P[j] - M.P[f] + pr @ M.P[f]).max() < 1e-5) and np.abs(M.k[j] - M.k[f]).max() < 1e-5 and np.abs(M.h[j] - M.h[f]).max() < 1e-5 and M.K[j] == M.K[f]]
        T = float(t[dim].sum()) / sum(1 for m in mu if m[0] in dim)                         # dim holds every copy with the same labels
        for b in range(a, len(mu)):
            j = mu[b][1]
            if mu[b][3] != wf or (a == b and not real) or odd[f] != odd[j]:                # parity of the product, component by component: the parity may act inside a whole hidden group
                continue
            if not in_cone(M.P[on], M.P[f] + M.P[j]):
                continue
            k = (*np.round(72 * (M.P[f] + M.P[j])).astype(int), *np.round(72 * (M.k[f] + M.k[j])).astype(int), *np.round(72 * (M.h[f] + M.h[j])).astype(int))
            if k not in memo:
                memo[k] = largest(W, (f, j), on, size, top=top, limit=30)
            v = memo[k]
            if v in (None, "time"):
                continue
            E.append((a, b, -log(g * v[0] * 1.94 / 5.27), T if a == b else 2 * T, v[1]))
    n = len(mu)
    assert q.shape[0]
    if not E:
        return None
    A = np.zeros((n, len(E)))
    for e, (a, b, *_) in enumerate(E):
        A[a, e] = A[b, e] = 1
    z = milp([c * T for _, _, c, T, _ in E], constraints=[LinearConstraint(A, 1, 1)], integrality=np.ones(len(E)), bounds=Bounds(0, 1))
    if z.x is None:
        return {"multiplets": n, "edges": len(E), "why": "no perfect pairing up to the order used"}
    pick = [E[e] for e in np.flatnonzero(z.x > .5)]
    word = {}
    for *_, T, m in pick:
        for f, k in m.items():
            word[f] = word.get(f, 0) + T * k
    return {"multiplets": n, "edges": len(E), "ln D": -float(z.fun), "T": sum(e[3] for e in pick), "T of the spectrum": float(t.sum()), "values per mass": sorted(sum(e[4].values()) for e in pick), "masses": sorted(float(f"{exp(-e[2]):.1e}") for e in pick), "word": word}


def masses(*names):
    from guarded_build_sets import recentre
    from sixth_susy_parity import Even, parities
    out = {}
    for n in names or STRINGS:
        M, z = string(n)
        odd = (parities(M)[1] @ np.array(z) % 2).astype(bool)
        v = Even(M, odd, list(STRINGS[n])).prepare()
        on = sorted({int(i) for k in v.i for i in v.kinds[k]})
        X = recentre(M, on)
        S = np.vstack([M.al[int(k.split(":")[1])][1] for k in STRINGS[n]] + [M.c, M.w])
        P = M.P[on]
        free = len(on) - np.linalg.matrix_rank(P, tol=1e-6)
        print(n, "values on", len(on), "free sizes left by D = 0", free, "least and largest X", X and (round(min(X.values()), 3), round(max(X.values()), 3)), flush=True)
        C, x, D = [COX[k[:2]] for k in STRINGS[n]], 15., []
        for _ in range(3):                                                                     # sizes depend on g, g on x: iterate
            g = (4 * pi / x)**.5
            D = [determinant(M, odd, on, X, S, M.al[int(k.split(":")[1])][1], g) for k in STRINGS[n]]
            if any(d is None or "ln D" not in d for d in D):
                break
            r = exp(D[1]["ln D"] / C[1] - D[0]["ln D"] / C[0])
            new = solve_x(*C, r)
            print("   g at x =", round(x, 2), "; ln D", [round(d["ln D"], 2) for d in D], "P2/P1", f"{r:.2e}", "-> x of the race", new and round(new, 2), "m_3/2", new and f"{race(new, (C[0], 1), (C[1], 1), exp(D[0]['ln D'] / C[0])):.1e}", flush=True)
            if new is None or abs(new - x) < .1:
                break
            x = max(new, 1.)
        for k, d in zip(STRINGS[n], D, strict=True):
            print("    ", k, d and {a: b for a, b in d.items() if a != "word"})
        if all(d and "word" in d for d in D):
            N = {f: D[1]["word"].get(f, 0) - D[0]["word"].get(f, 0) for f in on}
            N = {f: k for f, k in N.items() if abs(k) > 1e-6}
            print("     N = D2/D1: exponents", {f: round(k, 2) for f, k in N.items()}, "; sum of exponents", round(sum(N.values()), 2), "; charge of N", f"{np.abs(sum(k * M.P[f] for f, k in N.items())).max() if N else 0:.1e}", "; size of N", f"{exp(D[1]['ln D'] - D[0]['ln D']):.1e}", flush=True)
        out[n] = {"on": on, "X": X, "D": [d and {a: ({str(f): k for f, k in b.items()} if a == "word" else b) for a, b in d.items()} for d in D]}
    json.dump(out, open(f"/tmp/build-race/masses_{'_'.join(out)}.json", "w"), indent=0, default=float)


class Pairing:
    """D = prod m^T of one hidden group as a function of the sizes X: library of monomials for every pair of multiplets (all up to 4 values, longer ones added by `largest`)"""

    def __init__(self, M, odd, on, S, s, T4):
        from core_hidden56 import in_cone
        F = [int(i) for i in np.flatnonzero(np.abs(M.P @ s.T).max(1) > .5)]
        self.mu, self.on, self.E, self.lib, t = multiplets(M, F, S), on, [], {}, weight(M, s)
        pr = np.linalg.pinv(S) @ S
        lab = lambda i: tuple(np.round(72 * np.r_[M.P[i] - pr @ M.P[i], M.k[i], M.h[i], M.K[i]]).astype(int))   # noqa: E731
        key = {i: lab(i) for i in F}
        for a, (f, _, wf, _, real) in enumerate(self.mu):
            T = sum(float(t[i]) for i in F if key[i] == key[f]) / sum(key[m[0]] == key[f] for m in self.mu)
            for b in range(a, len(self.mu)):
                j = self.mu[b][1]
                if self.mu[b][3] != wf or (a == b and not real) or odd[f] != odd[j] or not in_cone(M.P[on], M.P[f] + M.P[j]):
                    continue
                k = tuple(np.add(key[f], key[j]))
                self.E.append((a, b, (f, j), T if a == b else 2 * T, k))
                if k not in self.lib:
                    self.lib[k] = {m for ms in T4.coupled((f, j)).values() for m in ms}
        self.T = float(t.sum())

    def add(self, W, X, g):
        from core_hidden56 import largest
        size = {f: .317 * g * x**.5 for f, x in X.items()}
        for k, F in {e[4]: e[2] for e in self.E}.items():
            v = largest(W, F, self.on, size, top=14, limit=20)
            if v not in (None, "time"):
                self.lib[k].add(tuple(sorted(f for f, n in v[1].items() for _ in range(n))))

    def __call__(self, X, g):
        """ln D, exponents of the values in it, masses in M_s"""
        from scipy.optimize import Bounds, LinearConstraint, milp
        ls = {f: log(.317 * g * x**.5) for f, x in X.items()}
        best = {k: max(((sum(ls[f] for f in m), m) for m in ms), default=None) for k, ms in self.lib.items()}
        E = [e for e in self.E if best[e[4]]]
        c = [log(g * 1.94 / 5.27) + best[e[4]][0] for e in E]
        A = np.zeros((len(self.mu), len(E)))
        for i, e in enumerate(E):
            A[e[0], i] = A[e[1], i] = 1
        z = milp([-u * e[3] for u, e in zip(c, E, strict=True)], constraints=[LinearConstraint(A, 1, 1)], integrality=np.ones(len(E)), bounds=Bounds(0, 1))
        assert z.x is not None
        n, w = np.flatnonzero(z.x > .5), {}
        for i in n:
            for f in best[E[i][4]][1]:
                w[f] = w.get(f, 0) + E[i][3]
        return -float(z.fun), w, sorted(exp(c[i]) for i in n)


def descend(slow, w1, C, on, X, g, A, floor, cap=6., step=.25):
    """One linear programme: the largest pairing of the slow group exactly (dual potentials u, masses c above every monomial), ln D_1 linear; relative changes of X with D = 0 kept"""
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    at, K = {f: i for i, f in enumerate(on)}, {k: i for i, k in enumerate(slow.lib)}
    n, k = len(on), len(K)
    N, rows, cols, vals, rhs = n + k + len(slow.mu), [], [], [], []
    ls = {f: log(.317 * g * x**.5) for f, x in X.items()}

    def add(c, b):
        for j, z in c.items():
            rows.append(len(rhs))
            cols.append(j)
            vals.append(z)
        rhs.append(b)
    for q, ms in slow.lib.items():
        for m in ms:
            c = {n + K[q]: -1.}
            for f in m:
                c[at[f]] = c.get(at[f], 0) + .5
            add(c, -log(g * 1.94 / 5.27) - sum(ls[f] for f in m))
    for a, b, _, T, q in slow.E:
        if slow.lib[q]:
            add({n + K[q]: T, n + k + a: -1.} | ({n + k + b: -1.} if b != a else {}), 0.)
    x = np.array([X[f] for f in on])
    cost = np.r_[[-w1.get(f, 0) / 2 / C[0] for f in on], np.zeros(k), np.ones(len(slow.mu)) / C[1]]
    lo, hi = np.maximum(-step, floor / x - 1), np.maximum(np.minimum(step, cap / x - 1), -step)
    r = linprog(cost, A_ub=coo_matrix((vals, (rows, cols)), shape=(len(rhs), N)), b_ub=rhs, A_eq=np.c_[A * x, np.zeros((len(A), N - n))], b_eq=np.zeros(len(A)), bounds=[*zip(np.minimum(lo, hi), hi, strict=True), *[(None, None)] * (N - n)])
    return r.x[:n] if r.status == 0 else None


def slide(name, floor=.01, target=1e7, cap=6., steps=150):
    """Move along the sizes that D = 0 leaves free until the two hidden forces balance with m_3/2 = target GeV: sequential linear programmes"""
    from guarded_build_sets import Fields, recentre
    from m33_orders import Terms
    from sixth_susy_parity import Even, parities
    floor, target, cap = float(floor), float(target), float(cap)
    M, z = string(name)
    odd = (parities(M)[1] @ np.array(z) % 2).astype(bool)
    v = Even(M, odd, list(STRINGS[name])).prepare()
    on = sorted({int(i) for k in v.i for i in v.kinds[k]})
    X, W = recentre(M, on), Fields(M, odd)
    s = [M.al[int(k.split(":")[1])][1] for k in STRINGS[name]]
    S, T4 = np.vstack([*s, M.c, M.w]), Terms(W, on, 4)
    pair = [Pairing(M, odd, on, S, q, T4) for q in s]
    C = [COX[k[:2]] for k in STRINGS[name]]
    G = [(q, 1) for q in C]
    U = np.linalg.svd(np.vstack([M.P[on], M.P.sum(0)]), full_matrices=False)
    U = U[2][U[1] > 1e-6]
    A, b = (M.P[on] @ U.T).T, -U @ M.P.sum(0) / 12
    x = brentq(lambda y: log(race(y, *G) / target), 1, 60)
    for q in pair:
        q.add(W, X, (4 * pi / x)**.5)
    old, fixes = [], 0
    for n in range(int(steps)):
        g = (4 * pi / x)**.5
        if n % 10 == 9:                                                                        # longer terms become the largest ones as some values shrink
            for q in pair:
                q.add(W, X, g)
        D = [q(X, g) for q in pair]
        P = [exp(d[0] / c) for d, c in zip(D, C, strict=True)]
        y = solve_x(*C, P[1] / P[0])
        m = race(y, *G, P[0]) if y else None
        strong = exp(-2 * pi * x / C[0] / 3) * P[0]**(1 / 3)
        old.append(log(P[1] / P[0]))
        fixes += bool(m and m <= target)
        stuck = n > 25 and min(X.values()) < 1.01 * floor and max(old[-12:]) - min(old[-12:]) < .02
        if n == 0 or stuck or (m and m <= target):
            print(name, "step", n, "P1, P2", [f"{p:.1e}" for p in P], "x of the race", y and round(y, 2), "m_3/2", m and f"{m:.1e}", "; least X", f"{min(X.values()):.3f}", "; lightest hidden mass, both groups", [f"{d[2][0]:.1e}" for d in D], "strong scale", f"{strong:.1e}", "; largest pair value of the slow group", y and f"{P[1] * exp(-2 * pi * y / C[1]) / D[1][2][0]:.1e}", flush=True)
        if stuck or fixes > 8:
            break
        if m and m <= target:
            if True:
                before = [d[0] for d in D]
                for q in pair:
                    q.add(W, X, g)
                D = [q(X, g) for q in pair]
                if max(abs(d[0] - e) for d, e in zip(D, before, strict=True)) < .05:
                    break
                continue
        if y:
            x = max(8., min(40., y))                                                      # below 8 the values pass the string scale
        d = descend(pair[1], D[0][1], C, on, X, g, A, floor, max(cap, 6 * .95**n))
        if d is None:
            print("no step")
            break
        X = {f: X[f] * (1 + u) for f, u in zip(on, d, strict=True)}
    N = {f: D[1][1].get(f, 0) - D[0][1].get(f, 0) for f in on}
    N = {f: round(k, 3) for f, k in N.items() if abs(k) > 1e-6}
    print("   largest value in string units", round(.317 * (4 * pi / x * max(X.values()))**.5, 2), "at x", round(x, 2))
    print("   end: X at the floor", sum(u < 1.05 * floor for u in X.values()), "of", len(on), "; residue of D = 0", f"{np.abs(A @ np.array(list(X.values())) - b).max():.0e}", "; charge of N", f"{np.abs(sum(k * M.P[f] for f, k in N.items())).max():.0e}", "; exponents of N", N)
    print("   masses in M_s", [[float(f"{u:.0e}") for u in d[2]] for d in D])
    json.dump({"string": name, "target": target, "floor": floor, "x": x, "X": X, "ln D": [d[0] for d in D], "masses": [d[2] for d in D], "N": N}, open(f"/tmp/build-race/slide_{name}_{cap:g}.json", "w"), indent=0)


def verify(*names):
    """The stored end points again from nothing: monomials to 4 values plus the largest one up to 14 for every pair, at the point itself; every step of g followed"""
    from guarded_build_sets import Fields
    from m33_orders import Terms
    from sixth_susy_parity import parities
    for name in names or STRINGS:
        o = json.load(open("../data/build_race.json"))[name]
        M, z = string(name)
        odd = (parities(M)[1] @ np.array(z) % 2).astype(bool)
        X = {int(f): v for f, v in o["X"].items()}
        on, s = sorted(X), [M.al[int(k.split(":")[1])][1] for k in STRINGS[name]]
        W, C, x = Fields(M, odd), [COX[k[:2]] for k in STRINGS[name]], o["x"]
        T4, S = Terms(W, on, 4), np.vstack([*s, M.c, M.w])
        pair = [Pairing(M, odd, on, S, q, T4) for q in s]
        for q in pair:
            q.add(W, X, (4 * pi / x)**.5)
        for _ in range(30):
            D = [q(X, (4 * pi / x)**.5) for q in pair]
            P = [exp(d[0] / c) for d, c in zip(D, C, strict=True)]
            y = solve_x(*C, P[1] / P[0])
            if y is None or abs(y - x) < 1e-3:
                break
            x = (x + y) / 2
        print(name, "P1, P2", [f"{p:.2e}" for p in P], "P2/P1", f"{P[1] / P[0]:.2g}", "x of the race", y and round(y, 2), "m_3/2", y and f"{race(y, (C[0], 1), (C[1], 1), P[0]):.1e}", "; hidden masses", [[float(f"{u:.0e}") for u in d[2]] for d in D], "; largest value", round(.317 * (4 * pi / x * max(X.values()))**.5, 2), "; residue of D = 0", f"{np.abs(np.array([X[f] for f in on]) @ M.P[on] + M.P.sum(0) / 12).max():.0e}", "; at the floor", sum(v < 1.05 * o["floor"] for v in X.values()), "of", len(X), flush=True)


def check(name="L60"):
    """The balanced point stored by `slide`: minimum in S, order-one factors, energy, visible forces with every extra pair free, lonely cubic F terms, exact coefficients of the sizes (free directions)"""
    import forces_filter_rule as Q
    from hidden_condense_min import MP, Dilaton, lifted, term
    from sixth_susy_engine import cubics
    from sixth_susy_parity import species
    o = json.load(open("../data/build_race.json"))[name]
    M, _ = string(name)
    C = [COX[k[:2]] for k in STRINGS[name]]
    P = [exp(d / c) for d, c in zip(o["ln D"], C, strict=True)]
    x = solve_x(*C, P[1] / P[0])
    (A1, a1), (A2, a2) = (term(p, 1, c) for p, c in zip(P, C, strict=True))
    d = Dilaton([(A1, a1), (-A2, a2)], x0=x)
    s = complex(x / 4 / pi)
    m = d.m32(s)
    print(name, "x", round(x, 2), "m_3/2", f"{m:.1e}", "GeV; masses of S / m_3/2", [round(u / m) for u in d.masses(s, 1e-3)], "; V / (m_3/2 M_P)^2", round(d.v(s) / (m / MP)**2, 3), "; |V|^(1/4)", f"{(3 * m**2 * MP**2)**.25:.1e} GeV")
    u = lifted(d, s.real)
    if u:
        y = complex(u["x"] / 4 / pi)
        print("   lifted by hand to V = 0: x", round(u["x"], 3), "gaugino mass from F_S / m_3/2", round(abs(2 * y.real * d.w(y, 1) - d.w(y)) / abs(d.w(y)), 4))
    for f in (1 / 10, 1 / 3, 3, 10):
        y = solve_x(*C, P[1] / P[0] * f)
        print("   P2/P1 times", round(f, 2), ": x", y and round(y, 2), "m_3/2", y and f"{race(y, (C[0], 1), (C[1], 1), P[0]):.1e}")
    c = {(a, y): min(len(I), len(J)) - ((a, y) == ("(1,2)", 3.)) for a, y, I, J in species(M)}
    F = M.P[(np.abs(M.P @ M.c.T) < .1).all(1) & (np.abs(M.P @ M.Y) < 1e-3)]
    c["(1,2)", 0.] = int((np.round(F @ M.w[0]) == 1).sum()) / 2
    c = {k: v for k, v in c.items() if v}
    V, n, kY = [Q.index(*q) for q in c], list(c.values()), 2 * M.Y @ M.Y
    for ms in (3e3, 1e5, m, 1e8):
        r = {e: [float(z) for z in np.arange(1, 30, .5) if Q.feasible(V, n, kY, ms, e, np.array([z]))[0, 0]] for e in (.5, 1, 2, 3, 4, 5, 6)}
        print("   superpartners at", f"{ms:.0e}", "GeV, k_Y", round(kY, 3), ": x where the visible forces meet within e:", {e: (min(v), max(v)) if v else None for e, v in r.items()})
    on = {int(f) for f in o["X"]}
    terms = {tuple(sorted(int(i) for i in q)) for q in cubics(M.ch)}
    F = {}
    for q in terms:
        for i in range(3):
            z = [*q[:i], *q[i + 1:]]
            if set(z) <= on:
                F.setdefault(q[i], []).append(tuple(z))
    big = lambda z: .317**2 * (4 * pi / x) * (o["X"][str(z[0])] * o["X"][str(z[1])])**.5    # noqa: E731
    print("   cubic F terms that the values switch on:", len(F), "; with one product alone", sum(len(v) == 1 for v in F.values()), "; largest product", f"{max((big(z) for v in F.values() for z in v), default=0):.1e}")


if __name__ == "__main__":
    {"map": table, "tally": tally, "charge": charge, "masses": masses, "slide": slide, "check": check, "verify": verify}[sys.argv[1]](*sys.argv[2:])
