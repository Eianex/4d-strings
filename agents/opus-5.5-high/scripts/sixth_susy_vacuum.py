# ruff: noqa: E501, E741
r"""D = 0, masses allowed to all orders of the neutral values, forces at one loop, and dangerous couplings  (task sixth-susy, step 3)

D = 0 on the whole Cartan torus:  sum_i X_i p_i = - A / 12,  X_i = 4 pi^2 alpha' |v_i|^2,  A = sum of all charges (necessary for the full D = 0).  Fields: all neutral components, or only those that keep the confining element of the centre.
Allowed: minus the charge is in the cone of the neutral fields that can be on.  Zero in the cone is exact to all orders.  Forces: every extra pair has one free mass between M_Z and M_s, never-massive pairs stay at M_Z.
Run: python FILE E8_OR_E6 YUKAWA.json OUT.json [ALL]
"""
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from relations16_forced import Torus, solve
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sixth_susy_yukawa import KIND, Model, pick

MS = 5.27e17
REP = {"Q": "(3,2)", "~Q": "(3b,2)", "3b": "(3b,1)", "3": "(3,1)", "2": "(1,2)", "1": "(1,1)"}


def key(v):
    return tuple(np.round(360 * v).astype(int).tolist())             # 360: also exact for the fifths of A4


def centre(M):
    """Products h of centre elements of hidden factors with charge + h.p whole for every massless p: [(names, h)], fewest factors first; [([], 0)] when all charges are whole."""
    q = M.P @ M.w[0] / 2 + M.P @ M.Y - 2 * M.P @ (M.c[0] + 2 * M.c[1]) / 3
    if np.abs(q - np.round(q)).max() < 1e-3:
        return [([], np.zeros(M.P.shape[1]))]
    f = []
    for i, (n, s) in enumerate(M.al):
        if np.abs(s @ np.vstack([M.c, M.w]).T).max() > 1e-6:
            continue
        W = np.linalg.pinv(s).T
        own = M.g[np.linalg.norm(M.g - M.g @ np.linalg.pinv(s) @ s, axis=1) < 1e-6]
        f.append([(None, None), *[(f"{n}:{i}", v) for v in W if np.abs(own @ v).max() < 1.001]])
    out = []
    X = [[M.P @ v if v is not None else 0 for _, v in g] for g in f]
    for ch in itertools.product(*[range(len(g)) for g in f]):
        z = q + sum(X[i][j] for i, j in enumerate(ch))
        if np.abs(z - np.round(z)).max() < 1e-3:
            out.append(([f[i][j][0] for i, j in enumerate(ch) if j], sum((f[i][j][1] for i, j in enumerate(ch) if j), np.zeros(M.P.shape[1]))))
    return sorted(out, key=lambda x: len(x[0]))


class Vac:
    def __init__(self, M, confined=()):
        """confined: names 'A3:i' of hidden factors kept whole: only their singlets can be on."""
        self.M, self.A = M, M.P.sum(0)
        N = M.at["N"]
        for z in confined:
            s = M.al[int(z.split(":")[1])][1]
            N = N[np.abs(M.P[N] @ s.T).max(1, initial=0) < 1e-6] if len(N) else N
        self.N, seen = [], {}
        for i in N:
            seen.setdefault(key(M.P[i]), []).append(int(i))
        self.kinds = list(seen.values())
        self.p = np.array([M.P[k[0]] for k in self.kinds]).reshape(-1, M.P.shape[1])
        self.t, self.b = Torus(self.p, self.A), -self.A / 12
        self.memo = {}

    def solvable(self):
        return self.t.least(np.zeros(len(self.p)), self.b) is not None

    def on(self):
        n = len(self.p)
        q, b = self.t.q, self.t.side(self.b)
        free = np.abs(self.b).max() < 1e-6
        r = solve(-np.r_[np.zeros(n + 1), np.ones(n)], A_eq=np.c_[q.T, -b, np.zeros((q.shape[1], n))], b_eq=np.zeros(q.shape[1]), A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0 if free else 1e-2, None)] + [(0, 1)] * n)
        assert r.status == 0
        return [i for i in range(n) if r.x[i] > 1e-7]

    def prepare(self):
        self.i = self.on()
        self.T = Torus(self.p[self.i], self.A)
        return self

    def ok(self, q):
        k = key(q)
        if k not in self.memo:
            self.memo[k] = self.T.least(np.zeros(len(self.i)), -q) is not None
        return self.memo[k]

    def match(self, A):
        return int((maximum_bipartite_matching(csr_matrix(np.array(A, bool))) >= 0).sum()) if np.size(A) else 0

    def table(self, X, Y, q=0.):
        P = self.M.P
        return np.array([[self.ok(P[i] + P[j] + q) for j in Y] for i in X], bool).reshape(len(X), len(Y))

    def pairs(self):
        """[(name, 6Y, n pairs, never massive)] beyond the families; mirror by mirror."""
        M, out = self.M, []
        P, y6 = M.P, np.round(6 * M.P @ M.Y, 2) + 0.
        a, b = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
        for nm, x, zs in (("(3,2)", (1, 0), (1, -1)), ("(3,1)", (1, 0), (0, 0)), ("(1,2)", (0, 0), (1, -1)), ("(1,1)", (0, 0), (0, 0))):
            mx = (-x[0], 0)
            I, J = (a == x).all(1) & (b == zs[0]), (a == mx).all(1) & (b == zs[1])
            for y in sorted({*y6[I], *(-y6[J])}):
                if nm.startswith("(1") and (y < 0 or nm == "(1,1)" and y == 0):
                    continue
                X, Z = np.flatnonzero(I & (np.abs(y6 - y) < .02)), np.flatnonzero(J & (np.abs(y6 + y) < .02))
                if nm == "(1,2)" and y == 0:
                    n, m = len(X) / 2, self.match(self.table(X, Z)) / 2
                else:
                    n, m = min(len(X), len(Z)), self.match(self.table(X, Z))
                if nm == "(1,2)" and y == 3:
                    n, m = n - 1, min(m, n - 1)                          # one light Higgs pair
                if n:
                    out.append((nm, float(y), n, n - m))
        return out

    def quarks(self):
        """For every kind of light Higgs: all up (down) quarks and mirrors massive?  leptons too."""
        a, P = self.M.at, self.M.P

        def full(rows, cols, F, h):
            A = np.block([[self.table(a[rows[0]], a[cols[0]], h), self.table(a[rows[0]], a[cols[1]])], [self.table(a[rows[1]], a[cols[0]]), np.zeros((len(a[rows[1]]), len(a[cols[1]])), bool)]])
            return self.match(A) == min(A.shape)
        up = sum(full(("Q+", "~u"), ("u", "~Q-"), 0, P[h]) for h in {key(P[i]): i for i in a["Hu-"]}.values())
        dn = sum(full(("Q-", "~d"), ("d", "~Q+"), 0, P[h]) for h in {key(P[i]): i for i in a["L+"]}.values())
        return up, dn


def forces(kY, pairs, whole=True, susy=91.19, err=.3, cost=None, grid=None):
    """Range of 1/alpha where one mass for every extra pair joins the forces, least error, and the largest mass of the lightest d pair."""
    ok, best, dmax = [], (9e9, 0), (0, 0)
    S = [(n, y, k, m, shifts(f"{n} {y}") * 2) for n, y, k, m in pairs]
    S = [s for s in S if np.abs(s[4]).max() > 0]
    M = np.array([s[4] for s in S]).reshape(-1, 3)
    nd = sum(s[2] for s in S if s[:2] == ("(3,1)", -2.))
    for x in np.arange(1, 40.05, .25) if grid is None else grid:
        t = np.log(MS * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi
        s0 = np.log(susy / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - (t - s0) * np.array(B) - s0 * np.array([41 / 6, -19 / 6, -7.]) - x * np.array([kY, 1, 1])
        lo = [m * (t - s0) if abs(round(s[1])) in (1, 2, 3, 4, 6) and whole else 0. for s, m in ((s, s[3]) for s in S)]
        hi = [s[2] * (t - s0) for s in S]
        lo = [min(a, b) for a, b in zip(lo, hi, strict=True)]
        r = linprog(np.r_[np.zeros(len(S)), 1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[rhs, -rhs], bounds=[*zip(lo, hi, strict=True), (0, None)])
        if r.fun < best[0]:
            best = (float(r.fun), float(x))
        if r.fun <= err:
            ok.append(float(x))
            if nd:
                r = linprog([float(s[:2] == ("(3,1)", -2.)) for s in S], A_ub=np.vstack([M.T, -M.T]), b_ub=np.r_[rhs + err, -rhs + err], bounds=list(zip(lo, hi, strict=True)))
                if r.status == 0:
                    dmax = max(dmax, (float(MS * (4 * np.pi / x)**.5 * np.exp(-2 * np.pi * r.fun / nd)), float(x)))
    return {"range": [min(ok), max(ok)] if ok else None, "least error": best, "d pair at most": dmax if nd else None}


OPS = {"u e ~d": ("u", "e", "~d"), "Q Q ~d": None, "Q L d": ("Q+", "L-", "d"), "u d d": ("u", "d", "d")}


def study(tag, o):
    M = Model(tag, o["V"], o["c"], o["w"], o["Y"])
    C = centre(M)
    out = {k: o[k] for k in ("V", "c", "w", "kY", "Y", "algebra", "mirror Q", "Higgs")} | {"charges": "whole" if C and not C[0][0] else "confinable" if C else "loose"}
    out["cubic"] = {k: o["masses"][k][:2] for k in ("up", "down", "lepton")}
    if not C:
        return out
    # confinable: the element with fewest factors for which D = 0 can be solved with singlets of them
    for names, _ in C[:12]:
        v = Vac(M, names)
        if v.solvable():
            break
    else:
        out["D = 0"] = False
        return out
    out |= {"D = 0": True, "confining": names, "anomalous": bool(np.abs(v.A).max() > 1e-6), "neutral kinds": len(v.p)}
    v.prepare()
    out["on"] = len(v.i)
    out["pairs"] = v.pairs()
    out["up, down massive"] = v.quarks()
    out["forces"] = forces(o["kY"], out["pairs"])
    return out


if __name__ == "__main__":
    t0, res = time.time(), []
    D = [o for o in json.load(open(sys.argv[2])) if "free" not in o and o["Higgs"] and o["mirror Q"] and o["kY"] < 3.7]
    for n, o in enumerate(D):
        res.append(study(sys.argv[1], o))
        if n % 20 == 0:
            print(n, len(D), round(time.time() - t0), "s", flush=True)
            json.dump(res, open(sys.argv[3], "w"))
    json.dump(res, open(sys.argv[3], "w"))
    print(Counter((r["charges"], r.get("D = 0")) for r in res), "forces", sum(bool(r.get("forces", {}).get("range")) for r in res), KIND["Q+"], pick.__name__)
