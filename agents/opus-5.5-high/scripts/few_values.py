# ruff: noqa: E501, E741
r"""Sets of values with NO free scale: values with independent charges, D = 0 with every hidden generator, F = 0 to all orders by charges  (task m42-few-values, step 1)

A set with independent charges that solves D = 0 is a corner of the polytope {X >= 0, sum X_i p_i = -A / 12}.  All corners are listed by pivots from one to the next (a polytope is connected), so the list is complete, not a search.
Non-abelian D terms: two components of one multiplet that differ by a root give D != 0 and nothing can cancel it when the charges are independent: such pairs are not allowed on together.
    With n quartets and n antiquartets (n < 4) the D-flat values of a hidden SU(4) leave SU(4 - n) whole; up to Weyl reflections the components on are those of the first n weights.
F = 0: with independent charges no term of W contains only fields that are on, and a field that is off has at most ONE term in front of it, with exponents fixed by its charge.  So F = 0 to every order is a finite test (left momenta, H and right momenta of m33_orders.FINE).
Run: python few_values.py M42|M41 OUT.pkl
"""
import itertools
import json
import pickle
import sys
from collections import Counter

import numpy as np
from low_ky_orders import Light
from sixth_lattices_tests import model
from sixth_shifts_right import FINE
from sixth_susy_parity import parities

DATA = "../data/"


def string(name):
    i = {"M41": 0, "M42": 1}[name]
    D = json.load(open(DATA + "low_ky2_hits.json"))[i]
    M = model("a4", D | {"y": np.array(D["y"]), "V": tuple(D["V"])})
    X, Z = parities(M)[1], []
    for m in json.load(open(DATA + "low_ky2_best.json"))[i]["models"]:
        if m["z"] not in Z:
            Z.append(m["z"])
    return M, D, [(X @ np.array(z) % 2).astype(bool) for z in Z]


def multiplets(M, F):
    """Fields of F grouped by hidden multiplet: same right movers, charges that differ by a sum of roots of the hidden groups and equal length."""
    R = [s for i, (_, s) in enumerate(M.al) if i not in (M.ic, M.iw)]
    out = []
    for s in R:
        Q = np.linalg.pinv(s) @ s
        for f in F:
            w = M.P[f] @ Q
            if np.abs(w).max() > 1e-6:
                k = (tuple(np.round(M.P[f] - w, 4) + 0.), tuple(np.round(np.r_[M.k[f], M.h[f]], 4) + 0.), len(s), tuple(np.round(s[0], 3)))
                out.append((k, f))
    g = {}
    for k, f in out:
        g.setdefault(k, []).append(f)
    return list(g.values())


def roots_between(M, a, b):
    d = M.P[a] - M.P[b]
    return bool((np.abs(M.g - d).max(1) < 1e-6).any())


def conflicts(M, F):
    """Pairs of one multiplet that differ by a root."""
    return {frozenset(p) for m in multiplets(M, F) for p in itertools.combinations(m, 2) if roots_between(M, *p)}


def corners(q, b, most=10**7):
    """Every corner of {X >= 0, X q = b} (rows of q: distinct charges, columns independent): {support: X}, and number of bases visited."""
    from scipy.optimize import linprog
    n, r = q.shape
    A = q.T
    z = linprog(np.random.default_rng(0).uniform(.5, 1, n), A_eq=A, b_eq=b, bounds=[(0, None)] * n, method="highs-ds")
    if z.status:
        return {}, set()
    sup = [i for i in range(n) if z.x[i] > 1e-9]
    B = list(sup)                                                       # complete to a basis
    for i in range(n):
        if len(B) == r:
            break
        if np.linalg.matrix_rank(A[:, [*B, i]], tol=1e-7) == len(B) + 1:
            B.append(i)
    todo, seen, out = [frozenset(B)], {frozenset(B)}, {}
    while todo and len(seen) < most:
        B = sorted(todo.pop())
        T = np.linalg.solve(A[:, B], np.c_[A, b])
        x, T = T[:, -1], T[:, :-1]
        s = frozenset(B[i] for i in range(r) if x[i] > 1e-8)
        out[s] = {B[i]: float(x[i]) for i in range(r) if x[i] > 1e-8}
        for j in range(n):
            if j in B:
                continue
            c = T[:, j]
            k = np.flatnonzero(c > 1e-8)
            if not len(k):
                continue                                                # a ray: the polytope is not bounded there
            t = np.maximum(x[k], 0) / c[k]
            for i in k[t < t.min() + 1e-9]:                              # every tie: degenerate corners are left by all their bases
                N = frozenset({*B, j} - {B[i]})
                if N not in seen:
                    seen.add(N)
                    todo.append(N)
    return out, seen


def edges(q, bases, b):
    """Supports of all faces of dimension one (edges and rays) of the same polytope, from its feasible bases."""
    A, out = q.T, set()
    n, r = q.shape
    for B in bases:
        B = sorted(B)
        T = np.linalg.solve(A[:, B], np.c_[A, b])
        x, T = T[:, -1], T[:, :-1]
        pos = x > 1e-8
        for j in set(range(n)) - set(B):
            c = T[:, j]
            if (c[~pos] > 1e-8).any():
                continue                                                # leaves the polytope at once
            out.add(frozenset([j, *(B[i] for i in range(r) if pos[i] or c[i] < -1e-8)]))
    return out


class Set:
    """A set of fields with independent charges: the only monomial in front of any product of fields."""

    def __init__(self, M, E, on, X=None):
        self.M, self.E, self.on = M, E, list(on)
        self.inv = np.linalg.pinv(M.P[self.on])
        self.X = X

    def term(self, F, singlet=False, need=None):
        """exponents (one for every value that is on) of the term with the fields F, or None."""
        v = (self.E.Xs if singlet else self.E.X)[list(F)].sum(0)
        w = self.E.w
        n = -(v[:w] / 360) @ self.inv
        k = np.round(n).astype(int)
        if np.abs(n - k).max() > 1e-4 or k.min() < 0 or k.sum() + len(F) < 3:
            return None
        u = v + k @ self.E.X[self.on]
        if u[:w].any() or not FINE.ok(u[w:w + 8], u[w + 8:]):
            return None
        return tuple(int(i) for i in k)

    def lonely(self, off):
        """[(field, exponents)] of the F terms that do not vanish."""
        return [(k, t) for k in off if k not in self.on and (t := self.term((k,))) is not None]


def unbroken(M, on):
    """(rank of the U(1)s left besides Y, colour, weak and whole hidden groups; roots left whole by group)."""
    P = M.P[on]
    s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    free = [r for r in M.g if np.abs(P @ r).max() < 1e-6]
    k = np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], P, *([np.array(free)] if free else [])]) @ B.T, tol=1e-6)
    hid = [r for r in free if np.abs(np.vstack([M.c, M.w]) @ r).max() < 1e-6]
    return len(B) - int(k), len(hid)


def candidates(M, odd, n4=2):
    """Even neutral fields that may be on: SU(5) singlets, quartets of a hidden SU(4) with the first n4 weights only."""
    N = [int(i) for i in M.at["N"] if not odd[i]]
    D3 = [s for i, (n, s) in enumerate(M.al) if n in ("D3", "A3") and i not in (M.ic, M.iw)]
    A4 = [s for i, (n, s) in enumerate(M.al) if n == "A4" and i not in (M.ic, M.iw)]
    N = [i for i in N if all(np.abs(s @ M.P[i]).max() < 1e-6 for s in A4)]
    out = []
    for s in D3[:1]:
        Q = np.linalg.pinv(s) @ s
        W = np.unique(np.round(M.P[N] @ Q, 5) + 0., axis=0)
        W = [w for w in W if np.abs(w).max() > 1e-6]
        if W:
            four = [W[0]] + [w for w in W if np.abs(w @ W[0] + .25) < 1e-3]   # weights of one quartet: products 3/4, -1/4
            keep = [t * w for w in four[:n4] for t in (1, -1)]
            for i in N:
                w = M.P[i] @ Q
                if np.abs(w).max() < 1e-6 or any(np.abs(w - k).max() < 1e-3 for k in keep):
                    out.append(i)
            return N, out
    return N, N


def study(M, odd, n4):
    A = -M.P.sum(0) / 12
    N, C = candidates(M, odd, n4)
    kinds = {}
    for i in C:
        kinds.setdefault(tuple(np.round(360 * M.P[i]).astype(int).tolist()), []).append(i)
    K = list(kinds.values())
    P = M.P[[k[0] for k in K]]
    s = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    q, b = P @ B.T, B @ A
    if np.linalg.matrix_rank(q, tol=1e-6) < q.shape[1]:
        return {"solvable": False}
    out, nb = corners(q, b)
    r = {"even neutral": len(N), "may be on": len(C), "different charges": len(K), "rank": q.shape[1], "bases": len(nb), "corners": len(out), "K": K}
    bad, E, good, count = conflicts(M, C), Light(M), [], Counter()
    kbad = [frozenset(p) for p in bad]
    for sp, X in out.items():
        reps = [K[i][0] for i in sorted(sp)]
        u = unbroken(M, reps)
        count[f"values {len(sp)}, U(1) left {u[0]}, hidden roots {u[1]}"] += 1
        if u[0]:
            continue
        for f in itertools.product(*[K[i] for i in sorted(sp)]):
            count["sets without extra U(1)"] += 1
            if any(p <= set(f) for p in kbad):
                count["non-abelian D not zero"] += 1
                continue
            S = Set(M, E, f)
            l = S.lonely(N)
            count["with a lonely F term" if l else "F = 0 to all orders"] += 1
            if l:
                count[f"least degree of a lonely term {1 + min(sum(t) for _, t in l)}"] += 1
            good.append({"on": list(f), "X": [X[i] for i in sorted(sp)], "U(1), roots": u, "lonely": l})
    r["count"] = dict(count)
    r["sets"] = good
    return r


if __name__ == "__main__":
    M, D, Z = string(sys.argv[1])
    res = []
    for iz, odd in enumerate(Z):
        for n4 in (2, 1, 0):
            r = study(M, odd, n4)
            print(sys.argv[1], "parity", iz, "SU(4) weights on", n4, {k: v for k, v in r.items() if k not in ("K", "sets")}, flush=True)
            res.append(r | {"parity": iz, "n4": n4})
            pickle.dump(res, open(sys.argv[2], "wb"))
