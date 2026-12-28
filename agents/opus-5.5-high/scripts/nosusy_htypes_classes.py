# ruff: noqa: E501, E741
r"""Exact slopes of the one-line flat directions of a string in its FOUR classes, from counting vectors only  (task nosusy-htypes).

M = {p in L : p.v integer} (left states with nothing on the right) has M*/M = Z3^3 with four isotropic lines: four even lattices L_0 = L, L_1, L_2, L_3 with the same M (L_i = M + Z c_i).
The class i of the massless scalars are the roots of L_i outside M, and the string is a Z3 quotient of the parent (L_i, delta).  For a simple factor H of the parent group (roots of L_i even under h):
    slope = C0 + CN N + CW w + CU u + CT t + CM m         (nosusy_htypes_slope, fitted on 55 cases, exact to 5e-12)
    N  = 8 (24 + even roots - odd roots - F),  F = vectors of norm 2 in L_i + delta (h fermions),       w = the same without 24, each vector weighted with |z|^2 = 2 |p_H|^2 / rank H
    s, s_z: vectors of norm 4/3 in one class of L_i*, sign (-1)^(2 p.delta);   k, k_z: vectors of norm 4/3 in that class + delta;   u = s_z - k_z;   t: norm 1 in L_i + delta;   m: norm 1/3 in L_i* + delta, one class
Two relations that every parent must satisfy are used as a control: N = -240 - 48 s + 48 k + 192 t + 1152 m,   F_z = 6 + 2 s + 4 k - 3 s_z - 6 k_z - (even - odd)_z / 2.
A flat direction needs roots of H outside M (one orientation) whose sum with positive weights is zero.
Run: python FILE LATTICE LIST.json KEY OUT.json   (KEY = all or sm)
"""
import json
import sys
import time

import numpy as np
from nosusy_e6_engine import Left, combine, states, vec
from nosusy_z3_class import algebra
from scipy.optimize import linprog

C0, CN, CW, CU, CT, CM = -3.946862498288, -0.03567213452794, 2.197224577336, -5.698236972636, -0.7035343806916, 13.13687317808


def whole(x):
    return np.abs(x - np.round(x)) < 1e-5


class Vectors:
    """All vectors of M* and M* + delta with norm 2, 4/3, 1, 1/3 of one string: rows p, sector (k, a), right class j."""

    def __init__(self, L, V):
        self.L, self.V, x = L, V, vec(L, V)
        self.v, self.d = 4 * x, 3 * x
        self.cap = {}

    def get(self, k, a, n):
        if (k, a, n) not in self.cap:
            P, J = [], []
            for w, j in self.L.star:
                p = combine(self.L, self.V, w, 4 * k + 3 * a, n)[0]
                P.append(p)
                J.append(np.full(len(p), j))
            self.cap[k, a, n] = np.vstack(P), np.concatenate(J)
        return self.cap[k, a, n]


def glue(X, j):
    """A vector of (L* class j) + v with even norm."""
    for n in (2., 4.):
        p, q = X.get(1, 0, n) if n == 2. else big(X, j)
        if (q == j).any():
            return p[q == j][0]
    raise ValueError


def big(X, j):
    """Even norm reached with sums of a vector of the class and roots of L."""
    from nosusy_e6_engine import lattice
    L = X.L
    w = next(w for w, i in L.star if i == j)
    g = np.concatenate([min(lattice(t, c), key=lambda y: y @ y) for t, c in zip(L.types, w, strict=True)]) + X.v
    R = X.get(0, 0, 2.)
    R = R[0][R[1] == 0]
    G = np.array([np.concatenate([min(lattice(t, c), key=lambda y: y @ y) for t, c in zip(L.types, w, strict=True)]) for w in L.words])
    for y in (np.zeros((1, len(g))), R, G, *(G + r for r in R[:50])):
        n = ((y + g)**2).sum(1) / 2
        k = whole(n)
        if k.any():
            return (y + g)[k][:1], np.array([j])
    raise ValueError


def parents(L, V, X=None):
    """For i = 0 .. 3: dict with roots (M, outside), F, class vectors."""
    X = X or Vectors(L, V)
    v, d = X.v, X.d
    R, j = X.get(0, 0, 2.)
    R = R[j == 0]
    inM = whole(R @ v)
    F0, j0 = X.get(0, 1, 2.)
    F0 = F0[j0 == 0]
    T0, jt = X.get(0, 1, 1.)
    T0 = T0[jt == 0]
    out = []
    for i in range(4):
        if i == 0:
            A = R[~inM]
            A = A[whole(A @ v - 1 / 3)]
            F, T, G = F0, T0, None
        else:
            c = glue(X, i - 1)
            p, q = X.get(1, 0, 2.)
            A = p[q == i - 1]
            p, q = X.get(1, 1, 2.)
            f = p[q == i - 1]
            F = np.vstack([F0[whole(F0 @ v)], f, -f])
            p, q = X.get(1, 1, 1.)
            f = p[q == i - 1]
            T = np.vstack([T0[whole(T0 @ v)], f, -f])
            G = c

        def cls(a, n, i=i, G=G):
            """Vectors x of both nontrivial classes of L_i* (shifted by a delta), norm n."""
            P = []
            for k in range(3):
                if i == 0 and k:
                    continue
                p, q = X.get(k, a, n)
                if i == 0:
                    P.append(p[q != 0])
                else:
                    P.append(p[whole((p - a * d) @ G)])
            return np.vstack(P)
        S, K, m = cls(0, 4 / 3), cls(1, 4 / 3), cls(1, 1 / 3)
        out.append({"inner": R[inM], "outer": A, "F": F, "T": T, "S": S, "sign": 1 - 2 * (np.round(2 * S @ d).astype(int) % 2), "K": K, "m": m})
    return out, d


def flat(A):
    """Is zero a positive combination of the rows of A?"""
    if len(A) < 3:
        return False
    if np.abs(A.sum(0)).max() < 1e-6:
        return True
    key = {tuple(x) for x in np.round(3 * A, 3) + 0.}
    for i in range(len(A)):
        for y in np.round(-3 * (A[i] + A[i:]), 3) + 0.:
            if tuple(y) in key:
                return True
    return linprog(np.zeros(len(A)), A_eq=np.vstack([A.T, np.ones(len(A))]), b_eq=np.r_[np.zeros(A.shape[1]), 1.], method="highs").status == 0


def invariants(p, d, H=None):
    """(N, E - O, s, s_z, k, k_z, t, m, w01, F_z) of a parent; H = simple roots of a factor."""
    even = whole(p["inner"] @ d), whole(p["outer"] @ d)
    if H is None:
        def z(x):
            return np.ones(len(x))
    else:
        q = np.linalg.qr(H.T)[0]

        def z(x):
            return 2 * ((x @ q)**2).sum(1) / len(H)
    sg = 1 - 2 * ~even[0], 1 - 2 * ~even[1]
    return {"root": float(sg[0] @ z(p["inner"]) + 2 * sg[1] @ z(p["outer"])), "F": float(z(p["F"]).sum()), "s": float(p["sign"] @ z(p["S"])) / 2, "k": float(z(p["K"]).sum()) / 2, "t": float(z(p["T"]).sum()), "m": float(z(p["m"]).sum()) / 2}


def slopes(L, V, check=True, X=None):
    """[(class, factor name, active, slope, w01, F_z, N, t, t_z)], [(roots of L_i, even roots, N, t, F)]."""
    ps, d = parents(L, V, X)
    rows, types = [], []
    for i, p in enumerate(ps):
        a = invariants(p, d)
        N = 8 * (24 + a["root"] - a["F"])
        if check:
            assert abs(N - (-240 - 48 * a["s"] + 48 * a["k"] + 192 * a["t"] + 1152 * a["m"])) < 1e-3, (V, i, a, N)
        ev = whole(p["outer"] @ d)
        out = p["outer"][ev]
        roots = np.vstack([p["inner"][whole(p["inner"] @ d)], out, -out])
        al = algebra(roots)
        full = ".".join(x[0] for x in algebra(np.vstack([p["inner"], p["outer"], -p["outer"]])))
        types.append((full, ".".join(x[0] for x in al), round(N), round(a["t"]), round(a["F"])))
        for name, H in al:
            if len(H) < 2:
                continue
            pr = np.linalg.pinv(H) @ H
            A = out[np.abs(out @ pr - out).max(1) < 1e-5] if len(out) else out
            if not len(A):
                continue
            b = invariants(p, d, H)
            if check:
                assert abs(b["F"] - (6 + 2 * a["s"] + 4 * a["k"] - 3 * b["s"] - 6 * b["k"] - b["root"] / 2)) < 1e-3, (V, i, name, a, b)
                assert abs(b["t"]) + abs(b["m"]) < 1e-6 or a["t"]
            sl = C0 + CN * N + CW * (b["root"] - b["F"]) + CU * (b["s"] - b["k"]) + CT * a["t"] + CM * a["m"]
            rows.append((i, name, flat(A), round(sl, 3), round(b["root"], 3), round(b["F"], 3), round(N), round(a["t"]), round(b["t"], 3)))
    return rows, types


if __name__ == "__main__":
    L = Left(sys.argv[1])
    todo = json.loads(open(sys.argv[2]).read())[sys.argv[3]]
    out, t0, good = [], time.time(), 0
    for n, V in enumerate(todo):
        if states(L, V, ("tachyon",))["tachyon"]:
            out.append({"V": V, "rows": None})
            continue
        X = Vectors(L, V)
        z, j = X.get(0, 1, 0.)
        if (j == 0).any():                                              # delta in L: h is (-1)^F alone and supersymmetry comes back
            out.append({"V": V, "rows": "susy"})
            continue
        try:
            r, ty = slopes(L, V, X=X)
        except ValueError:                                              # v in L*: no left action, M = L
            print("no class", V, flush=True)
            r, ty = [(9, "", True, -99.)], []
        out.append({"V": V, "rows": r, "types": ty})
        good += not any(x[2] and x[3] < 0 for x in r)
        if n % 500 == 0 or n == len(todo) - 1:
            print(n, round(time.time() - t0), "s; without tachyon", sum(o["rows"] is not None and o["rows"] != "susy" for o in out), "no negative one-line slope", good, flush=True)
            with open(sys.argv[4], "w") as f:
                json.dump(out, f)
    with open(sys.argv[4], "w") as f:
        json.dump(out, f)
