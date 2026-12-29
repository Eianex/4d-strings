# ruff: noqa: E501, E741
r"""A symmetry t of order 3 that turns W, together with a gauge element g of order p = 2 or 3  (task sixth-shifts, step 3)

Classes (r, s): r mod 3 from t (W has 1), s mod p from g (W has 0).  Neutral fields of class (0, 0) are on.  Asked: every extra pair heavy in W inside the classes, ranks (3, 3, 3).
Counts for the vacuum: unknowns N(0, 0) minus eaten, equations N(1, 0).  Counts for neutrinos: N(1, s) that find no partner in N(0, -s) and can meet L H_u.
"""
import itertools
from collections import Counter

import numpy as np
from sixth_shifts_rclass import W, kernel, rref


class Pair:
    def __init__(self, C, z, p):
        self.C, self.p, self.M = C, p, C.M
        self.t = {k: (C.res(z[None], I)[0], C.res(z[None], J)[0]) for k, (I, J) in C.sp.items()}
        self.z = z
        f = C.f(C.M.P)
        self.A = f % p
        self.K0 = kernel(C.f(np.vstack([C.M.c, C.M.w])) % p, C.r, p)

    def light(self, Y, k):
        """(n, 3, p): fields minus partners."""
        I, J = self.C.sp[k]
        a, b = self.t[k]
        s, u = Y @ self.A[I].T % self.p, Y @ self.A[J].T % self.p
        out = np.zeros((len(Y), 3, self.p), int)
        for r in range(3):
            for x in range(self.p):
                out[:, r, x] = ((s == x) & (a == r)).sum(1) - ((u == -x % self.p) & (b == (W - r) % 3)).sum(1)
        return out

    def rank(self, F, G, h):
        """Largest rank of F x G x Higgs of class h = (r, s)."""
        return sum(np.minimum(F[:, r, x], G[:, (W - r - h[0]) % 3, (-x - h[1]) % self.p]) for r in range(3) for x in range(self.p))

    def search(self, cap=60_000_000):
        Y, K, count = np.zeros((1, self.C.r), int), self.K0, {}
        have = {}
        for k in ("Q", "u", "L", "d", "e"):
            B = self.A[np.concatenate(self.C.sp[k])] @ K.T % self.p
            ker = kernel(B, len(K), self.p)
            _, piv = rref(B, self.p)
            D = K[piv]
            K = ker @ K % self.p
            X = np.stack(np.meshgrid(*[np.arange(self.p)] * len(D), indexing="ij"), -1).reshape(-1, len(D)) @ D % self.p if len(D) else np.zeros((1, self.C.r), int)
            if len(Y) * len(X) > cap:
                raise RuntimeError(f"too many: {k} {len(Y)} x {len(X)}")
            new = []
            for t in range(0, len(Y), max(1, 20000 // len(X))):
                V = ((Y[t:t + max(1, 20000 // len(X)), None] + X[None]) % self.p).reshape(-1, self.C.r)
                F = self.light(V, k)
                if k == "L":
                    ok = (np.minimum(F, 0).sum((1, 2)) == -1)
                else:
                    ok = (F >= 0).all((1, 2))
                new.append(V[ok])
            Y = np.vstack(new) if new else Y[:0]
            count[k] = len(Y)
            if not len(Y):
                return [], count
        have = {k: self.light(Y, k) for k in ("Q", "u", "L", "d", "e")}
        out = []
        for i in range(len(Y)):
            F = {k: v[i][None] for k, v in have.items()}
            r, s = np.argwhere(F["L"][0] < 0)[0]
            hu = (int((W - r) % 3), int(-s % self.p))
            if self.rank(F["Q"], F["u"], hu)[0] < 3:
                continue
            for hd in np.argwhere(F["L"][0] > 0):
                hd = tuple(int(x) for x in hd)
                l = np.maximum(F["L"], 0).copy()
                l[0][hd] -= 1
                if self.rank(F["Q"], F["d"], hd)[0] == 3 and self.rank(l, F["e"], hd)[0] == 3:
                    out.append((Y[i], hu, hd, F, l))
        self.K = K
        return out, count

    def neutral(self, y, hu, l):
        """Counts of neutral fields minus eaten ones by class, the vacuum balance and the neutrino balance."""
        C, M, p = self.C, self.M, self.p
        N = M.at["N"]
        a, s = C.res(self.z[None], N)[0], self.A[N] @ y % p
        n = np.array([[((a == r) & (s == x)).sum() for x in range(p)] for r in range(3)])
        on = N[(a == 0) & (s == 0)]
        q = M.P[on]
        g = M.g[(np.abs(M.g @ np.vstack([M.c, M.w]).T) < 1e-6).all(1)]
        left = np.abs(g @ q.T).max(1) < 1e-6 if len(on) else np.ones(len(g), bool)
        b = g[~left]
        fb = C.f(b) if len(b) else np.zeros((0, C.r), int)
        e = np.array([[((fb @ self.z % 3 == r) & (fb @ y % p == x)).sum() for x in range(p)] for r in range(3)])
        rk = int(np.linalg.matrix_rank(q, tol=1e-6)) if len(on) else 0
        e[0, 0] += rk
        u1 = 22 - rk - (int(np.linalg.matrix_rank(g[left], tol=1e-6)) if left.any() else 0) - 4          # colour 2, weak 1, hypercharge 1
        m = n - e
        kinds = {(int((r + hu[0]) % 3), int((x + hu[1]) % p)) for r, x in np.argwhere(l[0] > 0)}
        # L H_u of class c meets N of class W - c; that N pairs with N of class c
        nu = {c: (int(m[(W - c[0]) % 3, -c[1] % p]), int(m[c])) for c in kinds}
        return {"on": len(on), "extra U(1)": u1, "hidden roots left": int(left.sum()), "unknowns - equations": int(m[0, 0] - m[1, 0]), "N minus eaten": m.tolist(), "L H_u class: (N that meet it, their partners)": {str(c): v for c, v in nu.items()}}


def operators(F, l, hu, p):
    """Dangerous operators allowed between light classes (r, s)."""
    S = {k: [(r, x) for r in range(3) for x in range(p) for _ in range(int(F[k][0, r, x]))] for k in ("Q", "u", "d", "e")}
    S["L"] = [(r, x) for r in range(3) for x in range(p) for _ in range(int(l[0, r, x]))]
    add = lambda *c: (sum(x[0] for x in c) % 3, sum(x[1] for x in c) % p)                         # noqa: E731
    two = lambda x: [add(a, b) for a, b in itertools.combinations(x, 2)]                          # noqa: E731
    has = lambda *t: any(add(*c) == (W % 3, 0) for c in itertools.product(*[set(x) for x in t]))  # noqa: E731
    qqq = [add(S["Q"][i], S["Q"][j], S["Q"][k]) for i, j, k in itertools.product(range(3), repeat=3) if not i == j == k]
    return {"udd": has(S["u"], two(S["d"])), "QLd": has(S["Q"], S["L"], S["d"]), "LLe": has(two(S["L"]), S["e"]), "LHu": has(S["L"], [hu]), "QQQL": has(qqq, S["L"]), "uude": has(two(S["u"]), S["d"], S["e"]), "mixing": max(Counter(S["Q"]).values()) > 1}


def price(F, l, hu, hd, p):
    """Powers of m_S / M when supersymmetry breaking carries the charge of W: a term of class r costs k = 1 - r mod 3 (after light_masses_classes.py), 9 when g forbids it.
    Masses from the largest to the smallest; least k of the operators; exchange = least k(u d d) + k(Q L d) with the same d class for the exchanged field."""
    S = {k: [(r, x) for r in range(3) for x in range(p) for _ in range(int(F[k][0, r, x]))] for k in ("Q", "u", "d", "e")}
    S["L"] = [(r, x) for r in range(3) for x in range(p) for _ in range(int(l[0, r, x]))]

    def k(*c):
        return 9 if sum(a[1] for a in c) % p else (1 - sum(a[0] for a in c)) % 3

    def powers(t):
        tot = [0]
        for n in (1, 2, 3):
            tot.append(min(sum(t[a][c] for a, c in zip(i, j, strict=True)) for i in itertools.combinations(range(3), n) for j in itertools.permutations(range(3), n)))
        return [b - a for a, b in itertools.pairwise(tot)]
    d3 = range(3)
    udd = {(a, b): min(k(u, S["d"][a], S["d"][b]) for u in S["u"]) for a in d3 for b in d3 if a != b}
    qld = {b: min(k(q, S["d"][b], x) for q in S["Q"] for x in S["L"]) for b in d3}
    return {"up": powers([[k(a, b, hu) for b in S["u"]] for a in S["Q"]]), "down": powers([[k(a, b, hd) for b in S["d"]] for a in S["Q"]]), "lepton": powers([[k(a, b, hd) for b in S["e"]] for a in S["L"]]),
            "neutrino": powers([[k(a, b, hu, hu) for b in S["L"]] for a in S["L"]]), "mu": k(hu, hd), "L H_u": sorted(k(a, hu) for a in S["L"]), "udd": min(udd.values()), "QdL": min(qld.values()), "exchange": min(v + qld[b] for (_, b), v in udd.items()),
            "QQQL": min(k(S["Q"][a], S["Q"][b], S["Q"][c], x) for a, b, c in itertools.product(d3, repeat=3) if not a == b == c for x in S["L"]), "uude": min(k(S["u"][a], S["u"][b], x, y) for a, b in ((0, 1), (0, 2), (1, 2)) for x in S["d"] for y in S["e"])}
