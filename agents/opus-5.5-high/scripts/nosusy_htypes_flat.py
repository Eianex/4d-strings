# ruff: noqa: E501, E741
r"""Lowest one-loop slope over ALL directions with D = 0 (any number of classes), for the strings without a negative one-line slope  (task nosusy-htypes).

Masses from nosusy_htypes_mass (coefficients in COEF.json); linear programme over the weights of all massless scalars: minimum of sum x m^2 with sum x q = 0, sum x = 1.
Charge conservation only: a direction with D = 0 may still be stopped by |dW|^2 (then it is not flat).  `two`: minimum over one or two classes, which are flat to all orders at tree level (R9463).
Run: python FILE LATTICE CLASSES.json LIST.json COEF.json OUT.json
"""
import itertools
import json
import sys
import time

import numpy as np
from nosusy_e6_engine import Left
from nosusy_htypes_classes import Vectors, parents, whole
from nosusy_htypes_mass import matrix, table
from scipy.optimize import linprog


class Mass:
    def __init__(self, path):
        d = json.loads(open(path).read())
        self.k = {None if k == "one" else int(k): i for i, k in enumerate(d["keys"])}
        self.c, self.span = np.array(d["coef"]), np.array(d["span"])     # span: orthonormal basis of the feature vectors that are fixed

    def __call__(self, T, i, Q):
        k, M = matrix(T, i, Q)
        A = np.zeros((len(Q), len(self.c)))
        A[:, self.k[None]] = 1
        new = [x for x in k if x not in self.k]
        for x, m in zip(k, M.T, strict=True):
            if x in self.k:
                A[:, self.k[x]] = m
        known = np.abs(A - A @ self.span.T @ self.span).max(1) < 1e-5
        if new:
            known &= np.abs(M[:, [k.index(x) for x in new]]).max(1) < 1e-9
        return A @ self.c, known


def scalars(L, V):
    """(weights, class, X, parents)."""
    X = Vectors(L, V)
    ps, d = parents(L, V, X)
    W, C = [], []
    for i, p in enumerate(ps):
        if len(p["outer"]):
            w = p["outer"][whole(p["outer"] @ d)]
            W.append(w)
            C.append(np.full(len(w), i))
    if not W:
        return np.zeros((0, len(d))), np.zeros(0, int), X, ps
    return np.vstack(W), np.concatenate(C), X, ps


def low(m, W):
    r = linprog(m, A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1.], method="highs")
    return None if r.status else (round(float(r.fun), 2), np.flatnonzero(r.x > 1e-8))


def study(L, V, mass):
    W, C, X, _ = scalars(L, V)
    if not len(W):
        return {"V": V, "scalars": 0, "known": True, "min smooth": None, "all": None, "classes": [], "two": None}
    T, m, known = table(X), np.zeros(len(W)), np.zeros(len(W), bool)
    for i in range(4):
        k = C == i
        if k.any():
            m[k], known[k] = mass(T, i, W[k])
    out = {"V": V, "scalars": len(W), "known": bool(known.all()), "min smooth": round(float(m.min()), 2)}
    a = low(m, W)
    out["all"] = None if a is None else a[0]
    out["classes"] = [] if a is None else sorted({int(x) for x in C[a[1]]})
    b = []
    for c in itertools.combinations(range(4), 2):
        k = np.isin(C, c)
        r = low(m[k], W[k]) if k.any() else None
        if r is not None:
            b.append((r[0], c))
    out["two"] = min(b) if b else None
    return out


if __name__ == "__main__":
    L, mass = Left(sys.argv[1]), Mass(sys.argv[4])
    sm = {tuple(x) for x in json.loads(open(sys.argv[3]).read())["sm"]}
    todo = [o["V"] for o in json.loads(open(sys.argv[2]).read()) if o["rows"] is not None and o["rows"] != "susy" and not any(r[2] and r[3] < 0 for r in o["rows"])]
    todo.sort(key=lambda v: tuple(v) not in sm)
    out, t0 = [], time.time()
    print(len(todo), "strings,", sum(tuple(v) in sm for v in todo), "with SU(3) x SU(2) x U(1)", flush=True)
    for n, V in enumerate(todo):
        out.append(study(L, V, mass) | {"sm": tuple(V) in sm})
        if n % 250 == 0 or n == len(todo) - 1:
            z = [o for o in out if o["known"]]
            print(n, round(time.time() - t0), "s; masses known", len(z), "two classes >= 0", sum(o["two"] is None or o["two"][0] >= 0 for o in z), "all >= 0", sum(o["all"] is None or o["all"] >= 0 for o in z), flush=True)
            with open(sys.argv[5], "w") as f:
                json.dump(out, f)
