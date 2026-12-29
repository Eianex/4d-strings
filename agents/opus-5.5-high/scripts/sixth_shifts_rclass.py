# ruff: noqa: E501, E741
r"""Exact symmetries t of order 3 with charged W for a string of the right turn (1/6, 1/6, 1/3)  (task sixth-shifts, step 3)

The centraliser of the right turn in W(E6) has 72 elements (Z3 x SL(2,3)); modulo the turn it is A4.  Its elements of order 3, phi = (0, 1/3, 0) on the three planes, commute with the turn, act on the right only and turn W by exp(2 pi i / 3).
In the basis where the turn is the shift x = rho / 6, phi is the shift beta / 3, beta a root with beta.rho = -1 (eight choices, one class) (sixth_shifts_right.py).  Charge of a chiral field, in thirds:
    r = p.z + k.beta + h_2   mod 3,    W has charge 1,    z = any element of order 3 of the gauge torus that commutes with colour and weak.
Every neutral field with r = 0 is on (ceiling).  Pairs x, y can weigh in W when r_x + r_y = 1.
Complete staged search over z: Q, u, (L, H_u), d, e, exotics.   Then D = 0, U(1)s left, neutrinos, dangerous operators, all by classes.
"""
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from scipy.optimize import linprog
from sixth_susy_engine import ST
from sixth_susy_parity import coordinates, species

W = 1


def beta():
    R, x = ST.Lx.R, ST.x
    h, out = np.round(6 * R @ x).astype(int) % 6, []
    for b in R:
        c = np.round(R @ b).astype(int) % 3
        if Counter(c[h == 1].tolist()) == {0: 6, 1: 5, 2: 3} and Counter(c[h == 4].tolist()) == {0: 6, 1: 4, 2: 3} and round(6 * b @ x) == -1:
            out.append(b)
    return out[0]


BETA = beta()


def rref(A, p=3):
    """Row-reduced basis of the row space over F_p and its pivots."""
    A, piv, k = A.copy() % p, [], 0
    for c in range(A.shape[1]):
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
    return A[:k], piv


def kernel(A, r, p=3):
    if not len(A):
        return np.eye(r, dtype=int)
    B, piv = rref(A, p)
    out = []
    for c in (c for c in range(r) if c not in piv):
        z = np.zeros(r, int)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -B[i, c] % p
        out.append(z)
    return np.array(out, int).reshape(len(out), r)


def hist(C):
    """(n, fields) residues -> (n, 3) counts."""
    return np.stack([(C == r).sum(1) for r in range(3)], 1)


def flip(n):
    """Counts of the partners: class r is paired with W - r."""
    return n[:, [(W - r) % 3 for r in range(3)]]


def rank3(F, G, h):
    """Largest rank of a mass matrix of three x three light fields with classes F, G and a Higgs of class h (arrays)."""
    return sum(np.minimum(F[:, r], G[np.arange(len(G)), (W - r - h) % 3]) for r in range(3))


class Classes:
    def __init__(self, M):
        self.M, a = M, M.at
        self.E, f = coordinates(M.P, np.vstack([M.c, M.w]))
        self.A = f(M.P) % 3
        rho = M.k @ BETA + M.h[:, 1]
        assert np.abs(rho - np.round(rho)).max() < 1e-4
        self.rho = np.round(rho).astype(int) % 3
        self.r = self.A.shape[1]
        self.f = f
        self.K0 = kernel(f(np.vstack([M.c, M.w])), self.r)
        self.sp = {"Q": (a["Q+"], a["~Q+"]), "u": (a["u"], a["~u"]), "L": (a["L+"], a["Hu+"]), "d": (a["d"], a["~d"]), "e": (a["e"], a["~e"])}
        self.exo = [(nm, y, I, J) for nm, y, I, J in species(M) if (nm, y) not in {("(3,2)", 1.), ("(3,1)", 4.), ("(3,1)", -2.), ("(1,2)", 3.), ("(1,1)", 6.), ("(1,1)", 0.)}]

    def res(self, Z, I):
        return (Z @ self.A[I].T + self.rho[I]) % 3

    def light(self, Z, nm):
        I, J = self.sp[nm]
        return hist(self.res(Z, I)) - flip(hist(self.res(Z, J)))

    def test(self, Z, nm, need, mu):
        """Mask of the z that pass the stage nm."""
        F = self.light(Z, nm)
        if nm != "L":
            ok = (F >= 0).all(1)
        else:
            neg = np.minimum(F, 0).sum(1)
            ok = neg == -1 if not mu else neg >= -1
        if nm == "u":
            Q = self.light(Z, "Q")
            ok &= np.max([rank3(Q, F, np.full(len(F), h)) for h in range(3)], axis=0) >= need[0]
        if nm in "Lde":
            Lw = F if nm == "L" else self.light(Z, "L")
            hu = np.where(Lw.min(1) < 0, (W - Lw.argmin(1)) % 3, -1)
            Q, u = self.light(Z, "Q"), self.light(Z, "u")
            up = np.where(hu >= 0, rank3(Q, u, np.maximum(hu, 0)), np.max([rank3(Q, u, np.full(len(F), h)) for h in range(3)], axis=0))
            ok &= up >= need[0]
            if nm == "d":
                ok &= np.max([np.where(Lw[:, h] > 0, rank3(Q, F, np.full(len(F), h)), -1) for h in range(3)], axis=0) >= need[1]
            if nm == "e":
                d = self.light(Z, "d")
                best = np.full(len(F), -1)
                for h in range(3):
                    G = Lw.copy()
                    G[:, h] -= 1
                    y = rank3(Q, d, np.full(len(F), h))
                    v = np.where((Lw[:, h] > 0) & (y >= need[1]), rank3(np.maximum(G, 0), F, np.full(len(F), h)), -1)
                    best = np.maximum(best, v)
                ok &= best >= need[2]
        return ok

    def search(self, need=(3, 3, 3), mu=False, cap=30_000_000):
        """All images of z on the charged fields that pass: (z, free directions, counts by stage)."""
        assert not (mu and any(need)), "with mu in W the ranks are read afterwards (sixth_shifts_tests.table)"
        Z, K, count = np.zeros((1, self.r), int), self.K0, {}
        for nm in ("Q", "u", "L", "d", "e"):
            B = self.A[np.concatenate(self.sp[nm])] @ K.T % 3            # fields x free directions, the same for all z so far
            ker = kernel(B, len(K))
            _, piv = rref(B)
            D = K[piv]
            K = ker @ K % 3
            Y = np.stack(np.meshgrid(*[np.arange(3)] * len(D), indexing="ij"), -1).reshape(-1, len(D)) @ D % 3 if len(D) else np.zeros((1, self.r), int)
            if len(Z) * len(Y) > cap:
                raise RuntimeError(f"too many: {nm} {len(Z)} x {len(Y)} {count}")
            new = []
            step = max(1, 40000 // len(Y))
            for t in range(0, len(Z), step):
                X = ((Z[t:t + step, None] + Y[None]) % 3).reshape(-1, self.r)
                new.append(X[self.test(X, nm, need, mu)])
            Z = np.vstack(new) if new else Z[:0]
            count[nm] = len(Z)
            if not len(Z):
                break
        return Z, K, count

    # ----- after the search
    def on(self, z):
        N = self.M.at["N"]
        return N[self.res(z[None], N)[0] == 0]

    def vacuum(self, z):
        """D = 0 on the Cartan torus with the largest support; (fields on, extra U(1)s, hidden roots left)."""
        P, N = self.M.P, self.on(z)
        if not len(N):
            return None
        A = P.sum(0)
        key, inv = np.unique(np.round(72 * P[N]).astype(int), axis=0, return_inverse=True)
        p = key / 72.
        U = np.linalg.svd(np.vstack([p, A]), full_matrices=False)
        U = U[2][U[1] > 1e-6]
        n = len(p)
        free = np.abs(A).max() < 1e-6
        # maximise sum min(x, 1)
        r = linprog(-np.r_[np.zeros(n + 1), np.ones(n)], A_eq=np.c_[U @ p.T, U @ A / 12, np.zeros((len(U), n))], b_eq=np.zeros(len(U)), A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0 if free else 1e-2, None)] + [(0, 1)] * n)
        if r.status:
            return None
        s = np.flatnonzero(r.x[:n] > 1e-7)
        if not len(s):
            return None
        on = N[np.isin(inv.ravel(), s)]
        q = p[s]
        rk = np.linalg.matrix_rank(q, tol=1e-6)
        g = self.M.g
        left = g[np.abs(g @ q.T).max(1) < 1e-6]
        return on, 22 - rk - np.linalg.matrix_rank(left, tol=1e-6) - 1, left

    def report(self, z):
        M, out = self.M, {}
        F = {k: self.light(z[None], k)[0] for k in self.sp}
        v = self.vacuum(z)
        out["light classes"] = {k: x.tolist() for k, x in F.items()}
        out["exotics left"] = sum(int(np.abs(hist(self.res(z[None], I)) - flip(hist(self.res(z[None], J)))).sum()) for _, _, I, J in self.exo)
        L = F["L"]
        hu = int((W - L.argmin()) % 3) if L.min() < 0 else None
        out["mu in W"] = hu is None
        ch = []
        for u0 in range(3) if hu is None else [hu]:
            for hd in range(3):
                if L[hd] <= 0 and not (hu is None and hd == (W - u0) % 3):
                    continue
                l = np.maximum(L, 0)
                if hu is not None:
                    l[hd] -= 1
                elif hd != (W - u0) % 3:
                    continue
                y = lambda A, B, h: int(sum(min(A[r], B[(W - r - h) % 3]) for r in range(3)))    # noqa: E731
                rk = y(F["Q"], F["u"], u0), y(F["Q"], F["d"], hd), y(l, F["e"], hd)
                a = (W - 2 * u0) % 3                                    # l + l' = a
                nu = int(sum(min(l[r], l[(a - r) % 3]) for r in range(3)))
                ch.append({"hu": u0, "hd": hd, "ranks": rk, "neutrinos": nu, "K gives mu": (u0 + hd) % 3 == 0, "ops": self.ops(F, l, u0)})
        out["choices"] = sorted(ch, key=lambda c: -sum(c["ranks"]) - c["neutrinos"])
        out["mixing"] = int(F["Q"].max())
        if v is None:
            return out | {"D = 0": False}
        on, u1, left = v
        # neutral fields minus eaten ones, by class
        n = hist(self.res(z[None], M.at["N"]))[0]
        g = M.g[(np.abs(M.g @ np.vstack([M.c, M.w]).T) < 1e-6).all(1)]
        keep = {tuple(np.round(6 * x).astype(int)) for x in left}
        br = np.array([x for x in g if tuple(np.round(6 * x).astype(int)) not in keep]).reshape(-1, M.P.shape[1])
        e = np.array([(self.f(br) @ z % 3 == r).sum() for r in range(3)]) if len(br) else np.zeros(3, int)
        e[0] += np.linalg.matrix_rank(M.P[on], tol=1e-6)
        return out | {"D = 0": True, "on": len(on), "extra U(1)": int(u1), "hidden roots left": len(left), "N by class, not eaten": (n - e).tolist()}

    def ops(self, F, l, hu):
        """Dangerous operators allowed between light classes."""
        S = {k: [r for r in range(3) for _ in range(F[k][r])] for k in ("Q", "u", "d", "e")} | {"L": [r for r in range(3) for _ in range(l[r])]}
        has = lambda *t: any(sum(c) % 3 == W for c in itertools.product(*t))                       # noqa: E731
        two = lambda x: [a + b for a, b in itertools.combinations(x, 2)]                           # noqa: E731
        qqq = [a + b + c for i, a in enumerate(S["Q"]) for j, b in enumerate(S["Q"]) for k, c in enumerate(S["Q"]) if not i == j == k]
        return {"udd": has(S["u"], two(S["d"])), "QLd": has(S["Q"], S["L"], S["d"]), "LLe": has(two(S["L"]), S["e"]), "LHu": has(S["L"], [hu]), "QQQL": has(qqq, S["L"]), "uude": has(two(S["u"]), S["d"], S["e"])}


if __name__ == "__main__":
    from sixth_shifts_engine import Shifted
    from sixth_shifts_scan import BASE, L, SModel
    for lab in sys.argv[2:]:
        d = BASE[lab]
        M = SModel(Shifted(L, d["V"]), d["c"], d["w"], d["Y"])
        C, res, t0 = Classes(M), {}, time.time()
        print(lab, "free directions", len(C.K0), "kinds", {k: [len(np.unique(C.A[x], axis=0)) for x in v] for k, v in C.sp.items()}, "exotics", [(e[0], e[1], len(e[2])) for e in C.exo], flush=True)
        for need in ((3, 3, 3), (3, 3, 2), (3, 2, 2), (2, 2, 2)):
            Z, K, c = C.search(need)
            print(lab, "mu forbidden in W", need, "solutions", len(Z), "free left", len(K), c, round(time.time() - t0), "s", flush=True)
            res[str(need)] = {"n": len(Z), "z": Z[:20000].tolist(), "K": K.tolist()}
            if len(Z):
                break
        json.dump(res, open(f"{sys.argv[1]}_{lab}.json", "w"))
