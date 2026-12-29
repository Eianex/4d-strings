# ruff: noqa: E501, E741
"""Which terms of W are allowed in M33 / M34, term by term, fine selection rule (task m33-base).

Fields are numbered as in m33_engine.  Rule: left momenta add to zero, H to 1 + (n1, n2, n3), right momenta to minus n_a roots of plane a (sixth_shifts_right.FINE).
For three fields the coefficient is g times a sign; for four fields it is computed (class FineQ of m30_fine); from five fields on only the rule is known.
Run: python m33_orders.py [M33|M34]      (even neutral fields, and every mass and dangerous term with at most two values)
"""
import itertools
import sys
from collections import Counter, defaultdict
from functools import lru_cache

import numpy as np
from m33_engine import coordinates, load
from sixth_shifts_right import FINE, PLANE, R

T3, B3 = (1, 0), (-1, 0)
SPECIES = {
    "Q": (("3", 2, 1), T3, 1), "Qd": (("3", 2, 1), T3, -1), "u": (("3b", 1, -4), B3, 0), "d": (("3b", 1, 2), B3, 0), "e": (("1", 1, 6), (0, 0), 0),
    "L": (("1", 2, -3), (0, 0), -1), "Hd": (("1", 2, -3), (0, 0), 1), "Hu": (("1", 2, 3), (0, 0), -1), "Hu+": (("1", 2, 3), (0, 0), 1),
    "~Q": (("3b", 2, -1), B3, -1), "~u": (("3", 1, 4), T3, 0), "~d": (("3", 1, -2), T3, 0), "~e": (("1", 1, -6), (0, 0), 0), "N": (("1", 1, 0), (0, 0), 0)}


def ints(v):
    return np.round(72 * np.asarray(v)).astype(int)


class Setting:
    """String, parity, integer momenta in the numbering of m33_engine."""

    def __init__(self, name="M33", z=None):
        self.name = name
        self.s, self.odd, self.perm = load(name)
        self.M, self.Xp, self.Z, _ = coordinates(self.s)
        self.n = len(self.perm)
        if z is not None:
            self.odd = np.zeros(self.n, bool)
            self.odd[self.perm] = (self.Xp @ np.array(z) % 2).astype(bool)
        self.X = np.zeros((self.n, self.M.X.shape[1]), int)
        self.X[self.perm] = ints(self.M.X)
        self.w = self.s.P.shape[1]
        S = np.vstack([self.s.colour, self.s.weak])
        self.out = np.eye(self.w) - np.linalg.pinv(S) @ S
        self.Xs = np.zeros_like(self.X)                                # colour and weak part of the charge removed
        self.Xs[self.perm] = np.c_[ints(self.M.P @ self.out), ints(np.c_[self.M.k, self.M.h])]
        assert max(np.abs(72 * x - ints(x)).max() for x in (self.M.X, self.M.P @ self.out)) < 1e-4
        a = self.M.al
        self.conf = {z: a[int(z.split(":")[1])][1] for z in self.s.r["confining"]}
        self.hid = {f"{n}:{i}": x for i, (n, x) in enumerate(a) if i not in (self.M.ic, self.M.iw)}

    def fields(self, name, par=None):
        return [i for i in self.s.comp(*SPECIES[name]) if par is None or self.odd[i] == par]

    def neutral(self, par=0, keep=None):
        K = np.vstack(list((self.conf if keep is None else keep).values()))
        return [i for i in self.fields("N", par) if np.abs(K @ self.s.P[i]).max() < 1e-6]


class Terms:
    """Monomials of the fields `on` up to degree top, found by left momentum: products of two halves, every one once."""

    def __init__(self, S, on, top):
        self.S, self.on, self.top, self.w = S, np.array(on, int), top, S.w
        self.r = np.random.default_rng(0).integers(1, 2**40, size=self.w)
        X = S.X[self.on].reshape(len(on), -1)
        self.half = []
        for n in range((top + 1) // 2 + 1):
            C = np.array(list(itertools.combinations_with_replacement(range(len(on)), n)), int).reshape(-1 if n else 1, n)
            V = X[C].sum(1) if n else np.zeros((1, X.shape[1]), int)
            h = V[:, :self.w] @ self.r
            o = np.argsort(h, kind="stable")
            self.half.append((C[o], V[o], h[o]))

    def coupled(self, F, lo=0, singlet=False, top=None):
        """{degree: [monomials of on (field numbers)]} allowed together with the fields F."""
        v = (self.S.Xs if singlet else self.S.X)[list(F)].sum(0) if len(F) else np.zeros(self.S.X.shape[1], int)
        return self._get(tuple(v.tolist()), max(lo, 3 - len(F)), self.top if top is None else top)

    def least(self, F, singlet=False, lo=0):
        for n in range(max(lo, 3 - len(F)), self.top + 1):
            z = self.coupled(F, n, singlet, n)
            if z:
                return n
        return None

    @lru_cache(None)                                                   # noqa: B019
    def _get(self, v, lo, top):
        v, out = np.array(v), {}
        for n in range(lo, top + 1):
            (CA, VA, ha), (CB, VB, hb) = self.half[n // 2], self.half[n - n // 2]
            k = -(v[:self.w] @ self.r) - ha
            a, b = np.searchsorted(hb, k, "left"), np.searchsorted(hb, k, "right")
            t = []
            for i in np.flatnonzero(b > a):
                last = CA[i][-1] if n // 2 else -1
                for j in range(a[i], b[i]):
                    if n and last > CB[j][0]:
                        continue
                    u = v + VA[i] + VB[j]
                    if not u[:self.w].any() and FINE.ok(u[self.w:self.w + 8], u[self.w + 8:]):
                        t.append(tuple(int(self.on[x]) for x in (*CA[i], *CB[j])))
            if t:
                out[n] = sorted(t)
        return out


def least(S, F, on, top=16, singlet=False, limit=60):
    """Least number of the fields `on` (any number of times) in front of the product F, by an integer programme with the fine rule; None if there is none up to top."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    w, on = S.w, list(on)
    v = ((S.Xs if singlet else S.X)[list(F)].sum(0) if len(F) else np.zeros(S.X.shape[1], int)) / 72
    B, X = S.X[on] / 72, S.X / 72
    U = np.linalg.svd(X[:, :w], full_matrices=False)
    U = U[2][U[1] > 1e-6]
    r = np.concatenate([R[p] for p in PLANE])
    pl = np.zeros((3, len(r)))
    o = 0
    for a, p in enumerate(PLANE):
        pl[a, o:o + len(p)] = -1
        o += len(p)
    A = np.vstack([np.c_[U @ B[:, :w].T, np.zeros((len(U), len(r)))], np.c_[B[:, w:w + 8].T, r.T], np.c_[B[:, w + 8:].T, pl]])
    b = np.r_[-U @ v[:w], -v[w:w + 8], 1 - v[w + 8:]]
    c = np.r_[np.ones(len(on)), np.zeros(len(r))]
    z = milp(c, constraints=[LinearConstraint(A, b - 1e-5, b + 1e-5), LinearConstraint(c[None], max(0, 3 - len(F)), top)], integrality=np.ones(len(c)), bounds=Bounds(0, top), options={"time_limit": limit})
    if z.x is None:
        return None if z.status == 2 else -1                           # -1: time limit
    return int(round(z.fun))


def show(S, T, A, B, H=(None,), singlet=False):
    for a, b, h in itertools.product(A, B, H):
        F = (a, b) if h is None else (a, b, h)
        c = T.coupled(F, singlet=singlet)
        if c:
            n = min(c)
            print("    ", F, {k: (v if len(v) < 9 else len(v)) for k, v in c.items() if k <= n + 1})


if __name__ == "__main__":
    S = Setting(sys.argv[1] if len(sys.argv) > 1 else "M33")
    s = S.s
    N, A = S.neutral(), S.neutral(keep={"none": np.zeros((1, S.w))})
    print("even neutral fields", len(A), "singlets of the confining groups", len(N), "odd", len(S.neutral(1)))
    grp = defaultdict(list)
    for i in N:
        grp[tuple(np.round([np.abs(x @ s.P[i]).max() for x in S.hid.values()]).astype(int)), int(s.k[i]), tuple(np.round(s.H[i], 2))].append(i)
    print("hidden factors", {k: len(v) for k, v in S.hid.items()})
    for k, v in sorted(grp.items()):
        print("  ", k, v)
    print("copies (same left charge)", [v for v in (lambda d: d.values())({tuple(S.X[i][:S.w]): [j for j in N if (S.X[j][:S.w] == S.X[i][:S.w]).all()] for i in N}) if len(v) > 1])
    T = Terms(S, N, 3)
    F = {k: (S.fields(k, 1), S.fields(k, 0)) for k in SPECIES}
    print({k: v for k, v in F.items() if k != "N"})
    print("cubic W of neutral", T.coupled((), lo=3))
    for nm, a in (("Q u Hu", ("Q", "u", "Hu")), ("Q d Hd", ("Qd", "d", "Hd")), ("e L Hd", ("L", "e", "Hd"))):
        print(nm)
        show(S, T, F[a[0]][0], F[a[1]][0], F[a[2]][1])
    print("mu, even")
    show(S, T, F["Hu"][1], F["Hd"][1])
    print("odd doublets")
    show(S, T, F["Hu"][0], F["Hd"][0])
    print("d pairs even")
    show(S, T, F["d"][1], F["~d"][1])
    print("Q Q ~d")
    for f in itertools.combinations_with_replacement(F["Q"][0], 2):
        show(S, T, f[:1], f[1:], F["~d"][1], True)
    for nm, a in (("Q L d", ("Q", "L", "d")), ("u e ~d", ("u", "e", "~d")), ("u d d", ("u", "d", "d"))):
        print(nm)
        show(S, T, F[a[0]][0], F[a[1]][0], F[a[2]][1], True)
    print("sectors", {k: [(i, int(s.k[i]), np.round(s.H[i], 2).tolist()) for i in v[0] + v[1]] for k, v in F.items() if k != "N"})
    print(Counter(s.k[N].tolist()))
