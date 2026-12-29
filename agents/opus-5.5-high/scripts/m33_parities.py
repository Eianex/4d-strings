# ruff: noqa: E501, E741
"""For every matter parity of M33 with a cubic top: can D = 0 keep the top doublets light, with no extra U(1), Majorana masses and every extra pair massive?  (task m33-base)

The only cubic up masses are Q190 u173 H185 and Q191 u173 H184.  The two doublets get equal masses from two values: with 237 / 236 (f59 f94 +- f60 f93) and with 283 / 282 (f59 f72 +- f60 f71).
Then no light H_u contains them.  For every parity and with the four confining SU(2) whole or not: fields that D = 0 lets on when one factor of each of those products is off; what they leave, by charges.
Run: python m33_parities.py OUT.json      (ten minutes)
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from m33_orders import Setting
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

TOP = [(237, (59, 94)), (237, (60, 93)), (282, (59, 72)), (282, (60, 71))]


class Cone:
    """Fields that D = 0 lets on among a list, and charges they can compensate."""

    def __init__(self, S, E):
        self.S, self.memo = S, {}
        s, A = S.s, S.s.P.sum(0)
        P = s.P[E]
        w = np.linalg.svd(np.vstack([s.P[S.fields("N")], A]), full_matrices=False)
        self.B = w[2][w[1] > 1e-6]
        n = len(E)
        q, b = (P @ self.B.T).T, -self.B @ A / 12
        # largest support: x >= t, 0 <= t <= 1, x scaled free
        r = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[q, -b, np.zeros((len(b), n))], b_eq=np.zeros(len(b)), A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n) if n else None
        self.on = [E[i] for i in range(n) if r.x[n + 1 + i] > 1e-7] if n and r.status == 0 else []

    def ok(self, q):
        """-q is a non-negative combination of the fields that are on."""
        k = tuple(np.round(72 * q).astype(int).tolist())
        if k not in self.memo:
            self.memo[k] = linprog(np.zeros(len(self.on)), A_eq=self.S.s.P[self.on].T, b_eq=-q, bounds=(0, None)).status == 0
        return self.memo[k]

    def match(self, A, B, extra=0.):
        P = self.S.s.P @ self.S.out
        T = np.array([[self.ok(P[i] + P[j] + extra) for j in B] for i in A], bool).reshape(len(A), len(B))
        return int((maximum_bipartite_matching(csr_matrix(T)) >= 0).sum()) if T.size else 0


def leftover(S, on):
    """U(1)s left besides Y; a hidden factor that no field touches keeps its own rank."""
    s = S.s
    P = s.P[on]
    H = [x for x in S.hid.values() if np.abs(P @ x.T).max() < 1e-6]
    return 22 - int(np.linalg.matrix_rank(np.vstack([P, s.colour, s.weak, s.Y[None], *H]), tol=1e-6)), len(H)


def pairs(S, o, C):
    """Extra pairs without a mass at any order, by charge: 3 mod families."""
    s, miss = S.s, {}
    kinds = {k for k in s.kind if k[2] > 0 or (k[2] == 0 and k[1] == 2)}
    P = s.P
    for k in sorted(kinds, key=str):
        cb = {"1": "1", "3": "3b", "3b": "3"}[k[0]]
        a = [i for i in range(len(P)) if s.kind[i] == k and tuple(s.cw[i]) in ((0, 0), (1, 0), (-1, 0)) and s.t3[i] in (0, 1)]
        b = [i for i in range(len(P)) if s.kind[i] == (cb, k[1], -k[2] if k[2] else 0) and tuple(s.cw[i]) in ((0, 0), (1, 0), (-1, 0)) and s.t3[i] in (0, -1)]
        m = sum(C.match([i for i in a if o[i] == q], [i for i in b if o[i] == q]) for q in (0, 1))
        n = min(len(a), len(b)) - (k == ("1", 2, 3))
        if m < n:
            miss[str(k)] = n - m
    return miss


def study(S, o, whole, off):
    s = S.s
    E = [i for i in S.fields("N") if not o[i] and i not in off]
    if whole:
        K = np.vstack(list(S.conf.values()))
        E = [i for i in E if np.abs(K @ s.P[i]).max() < 1e-6]
    C = Cone(S, E)
    if not C.on:
        return None
    u, h = leftover(S, C.on)
    P = s.P @ S.out
    L = [i for i in S.fields("L") if o[i]]
    nu = max(C.match(L, L, 2 * P[i]) for i in (184, 187))
    return {"on": len(C.on), "U(1) left": u, "hidden factors whole": h, "Majorana": nu, "C": C}


if __name__ == "__main__":
    S = Setting("M33")
    s, seen = S.s, {}
    N, SM = S.fields("N"), [i for k in ("Q", "u", "d", "L", "e", "Hu", "~d") for i in S.fields(k)]
    for z in S.Z:
        o = np.zeros(S.n, bool)
        o[S.perm] = (S.Xp @ z % 2).astype(bool)
        if o[173] and o[190] and o[191] and not o[184] and not o[185]:
            seen.setdefault((tuple(o[N]), tuple(o[SM])), (o, z))
    out, table = [], Counter()
    for o, z in seen.values():
        for whole in (True, False):
            best = {}
            free = study(S, o, whole, ())
            pr = [m for j, m in TOP if not o[j] and not o[m[0]] and not o[m[1]]]
            light = [r for f in set(itertools.product(*pr)) if (r := study(S, o, whole, f))] if free else []
            light = min(light, key=lambda r: (r["U(1) left"], -r["Majorana"], -r["on"]), default=None)
            for nm, r in (("any", free), ("top light", light)):
                if r:
                    best[nm] = {k: v for k, v in r.items() if k != "C"}
                    if r["U(1) left"] == 0 and r["Majorana"] > 1:
                        best[nm]["pairs without mass"] = pairs(S, o, r["C"])
            f = lambda b: None if b is None else (b["U(1) left"], b["Majorana"], None if "pairs without mass" not in b else sum(b["pairs without mass"].values()))      # noqa: E731
            table[whole, f(best.get("any")), f(best.get("top light"))] += 1
            out.append({"z": z.tolist(), "SU(2)^4 whole": whole, **best})
    print(len(seen), "parities with a cubic top; (SU(2)^4 whole, all fields on: (U(1) left, Majorana, pairs without mass), the same with the top doublets light): number")
    for k, v in sorted(table.items(), key=str):
        print(k, v)
    if len(sys.argv) > 1:
        json.dump({"table": {str(k): v for k, v in table.items()}, "rows": out}, open(sys.argv[1], "w"))
