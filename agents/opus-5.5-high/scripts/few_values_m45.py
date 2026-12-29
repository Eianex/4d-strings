# ruff: noqa: E501, E741
r"""M45: least number of values more than independent charges, for every set of class-0 fields of few_values_m45_data.py  (task m42-few-values, step 4)

Unknowns: one value for every neutral orbit of class 0 (a pair exchanged by the half turn has equal values).  W has class 2, so only fields of class 2 have F equations; cubic W with its exact list of couplings.
D = 0: Cartan part; two fields of one sector that differ by a root of a hidden group are not on together.  No U(1) left (cuts).  GROUP: nothing asked, one SU(3) of the SU(4) whole (four choices), or the SU(4) whole.
Run: python FILE DATA.pkl OUT.json [seconds per programme]
"""
import itertools
import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from few_values_ilp import Few
from scipy.optimize import linprog


def closure(R):
    """All roots of a simply laced group from its simple roots."""
    A = {tuple(np.round(s * r, 6) + 0.) for r in R for s in (1, -1)}
    while True:
        X = np.array(sorted(A))
        G = X @ X.T
        i, j = np.nonzero(np.abs(G + G[0, 0] / 2) < 1e-4)
        new = {tuple(np.round(X[a] + X[b], 6) + 0.) for a, b in zip(i, j, strict=True)}
        new = {t for t in new if np.abs(X - np.array(t)).max(1).min() > 1e-4}
        if not new:
            return X
        A |= new


class Orbits(Few):
    def __init__(self, D, e, R=None, floor=.01, clash=True):
        q = D["q"]
        self.D, self.nR = D, D["roots"]
        ok = lambda o: R is None or np.abs(q[list(o)] @ R.T).max() < 1e-6   # noqa: E731
        self.C = [o for o in e["n0"] if ok(o)]
        self.at, self.n = {o: i for i, o in enumerate(self.C)}, len(self.C)
        self.nv, self.rows, self.lo, self.hi, self.y = 2 * self.n, [], [], [], {}
        n = self.n
        P = np.array([q[list(o)].sum(0) for o in self.C]).reshape(n, -1)
        A = -q.sum(0) / 12
        s = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
        B = s[2][s[1] > 1e-6]
        self.P, self.q, self.b = P, P @ B.T, B @ A
        self.kq = np.array([q[list(o)].mean(0) for o in self.C]).reshape(n, -1)
        for j in range(len(self.b)):
            self.add({n + i: self.q[i, j] for i in range(n)}, self.b[j], self.b[j])
        for i in range(n):
            self.add({n + i: 1, i: -6.}, -np.inf, 0)
            self.add({n + i: 1, i: -floor}, 0, np.inf)
        self.bad = []
        if clash:
            for a, b in itertools.combinations(range(n), 2):
                if any(D["sector"][i] == D["sector"][j] and (np.abs(self.nR - (q[i] - q[j])).max(1) < 1e-5).any() for i in self.C[a] for j in self.C[b]):
                    self.bad.append((a, b))
                    self.add({a: 1, b: 1}, -np.inf, 1)
        of = {i: o for o in self.C for i in o}
        self.F = {}
        for k in e["n2"]:                                                # equation of the class-2 combination of the orbit k
            ms = set()
            for t in D["c3"]:
                if k[0] in t:
                    r = list(t)
                    r.remove(k[0])
                    if all(i in of for i in r):
                        ms.add(tuple(sorted(self.at[of[i]] for i in r)))
            if ms:
                self.F[k] = ms
        for ms in self.F.values():
            for m in ms:
                d = {self.mono(x): 1 for x in ms if x != m}
                d[self.mono(m)] = d.get(self.mono(m), 0) - 1
                self.add(d, 0, np.inf)

    def mono(self, m):
        m = tuple(sorted(set(m)))
        if len(m) == 1:
            return m[0]
        if m not in self.y:
            self.y[m] = v = self.var()
            for f in m:
                self.add({v: 1, f: -1}, -np.inf, 0)
            self.add({v: -1, **dict.fromkeys(m, 1)}, -np.inf, len(m) - 1)
        return self.y[m]

    def directions(self, on):
        D = self.D
        S = D["q"][sorted({i for o in on for i in o})]
        free = [r for r in self.nR if np.abs(S @ r).max() < 1e-6]
        B = D["B"]
        s = np.linalg.svd(np.vstack([D["sm"], S, *([np.array(free)] if free else [])]) @ B.T)
        return s[2][int((s[1] > 1e-6).sum()):] @ B

    def least(self, limit=20, steps=100, left=0):
        ok = True
        for i in range(steps):
            st, bd, X = self.solve(None, limit)
            if X is None:
                return {"X": None, "status": int(st), "cuts": i}
            ok &= st == 0
            on = list(X)
            k = self.directions(on)
            if len(k) <= left:
                R = int(np.linalg.matrix_rank(self.kq[[self.at[o] for o in on]], tol=1e-6))
                s = {self.at[o] for o in on}
                eq = {str(k): sum(set(m) <= s for m in ms) for k, ms in self.F.items() if any(set(m) <= s for m in ms)}
                return {"X": {str(o): round(x, 3) for o, x in X.items()}, "values": len(X), "rank": R, "free": len(X) - R, "F equations with terms": eq, "proved": bool(ok), "cuts": i}
            r = np.random.default_rng(i).normal(size=len(k)) @ k
            self.add({a: 1 for a, o in enumerate(self.C) if np.abs(self.D["q"][list(o)] @ r).max() > 1e-6}, len(k) - left, np.inf)
        return {"X": None, "status": "steps"}


def possible(D, C, cap=6.):
    """U(1)s left when every field that D = 0 allows is on (X <= cap); None: no D = 0."""
    if not C:
        return None
    P, A, n = np.array([D["q"][list(o)].sum(0) for o in C]) @ D["B"].T, -D["q"].sum(0) @ D["B"].T / 12, len(C)
    r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.c_[P.T, np.zeros_like(P.T)], b_eq=A, A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, cap)] * n + [(0, 1e-3)] * n)
    if r.status:
        return None
    F = object.__new__(Orbits)
    F.D, F.nR = D, D["roots"]
    return len(F.directions([o for o, x in zip(C, r.x, strict=False) if x > 1e-7]))


if __name__ == "__main__":
    D, t0, res = pickle.load(open(sys.argv[1], "rb")), time.time(), []
    q, lab = D["q"], np.array([x[:4] for x in D["lab"]], float)
    hid = [k for k in range(len(D["alg"])) if k not in (D["c"], D["w"])]
    D["roots"] = np.vstack([closure(D["alg"][k][2]) for k in hid])
    D["sm"] = np.linalg.lstsq(q, lab, rcond=1e-9)[0].T                       # vectors whose products with the charges are the labels
    assert np.abs(q @ D["sm"].T - lab).max() < 2e-3
    k4 = next(k for k in hid if D["alg"][k][0] == "A3")
    R4 = closure(D["alg"][k4][2])
    G, seen = {"nothing asked": None, "SU(4) whole": R4}, set()
    for a, b in itertools.combinations(range(len(R4)), 2):
        if abs(R4[a] @ R4[b] + R4[0] @ R4[0] / 2) < 1e-5:
            t = tuple(i for i in range(len(R4)) if np.linalg.matrix_rank(np.vstack([R4[a], R4[b], R4[i]]), 1e-5) == 2)
            if t not in seen:
                seen.add(t)
                G[f"SU(3) number {len(seen)} whole"] = R4[list(t)]
    lim = float(sys.argv[3]) if len(sys.argv) > 3 else 20.
    done, dead, count = {}, set(), Counter()
    for n, e in enumerate(D["sets"]):
        for g, R in G.items():
            C = tuple(o for o in e["n0"] if R is None or np.abs(q[list(o)] @ R.T).max() < 1e-6)
            if (C, e["n2"]) in dead:
                continue
            dead.add((C, e["n2"]))
            u = possible(D, C)
            count[g[:5], u] += 1
            if u != 0:                                                   # no D = 0 with X <= 6, or a U(1) left with everything on
                continue
            F = Orbits(D, e, R)
            K = np.round(F.kq @ F.kq.T, 3) + 0.
            key = (g[:5], json.dumps(sorted(sorted(map(float, r)) for r in K)), tuple(sorted(map(len, F.F.values()))), len(F.bad))
            if key in done:                                              # same products of charges, terms and forbidden pairs: taken as the same case
                done[key]["times"] += 1
                continue
            z = F.least(lim)
            done[key] = r = {"set": n, "group": g, "orbits of class 0, F equations": [F.n, len(F.F)], "times": 1} | z
            res.append(r)
            print(n, g, r["orbits of class 0, F equations"], {k: z.get(k) for k in ("values", "rank", "free", "proved", "status", "F equations with terms", "cuts")}, round(time.time() - t0), flush=True)
            json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))
    c = Counter((r["group"][:5], r.get("free"), r.get("proved")) for r in res)
    print(c, "\n(group, U(1)s left with every field on; None: no D = 0):", dict(count))
