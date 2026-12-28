# ruff: noqa: E501, E741
r"""D = 4 strings with a right turn of a root lattice X of rank 6 and no left turn, left lattice E8 + E8 + X glued to the right X: complete lists by Kac labels  (task turn-theorem).

Narain lattice {(p8, p8', p; k)}: p - k in X, p, k in X*.   One generator g = e(v.p) x (right turn), the right turn written as the shift x of X (inner, elliptic) and s on the four right fermion pairs.
V = (v; x, s), N V in the lattice, N V^2 / 2 whole.  Sector a: P = lambda + a V, kept when P.V - a V^2/2 is whole.  E_L = p^2/2 + n - 1, E_R = (k^2 + r^2)/2 + n' - 1/2.
Cases:  z6i  = (1/6, 1/6, 1/3), X = E6, x = rho/6;   z6ii = (1/6, 1/3, 1/2), X = A5 + A1, x = (rho/6, rho/2);   z9 = (1/9, 2/9, 4/9), X = E6, x = rho/9.
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from origin22_half import anomaly, factors, net
from origin22_points import families

TOL = 1e-6


def e8_simple():
    e = np.eye(8)
    return np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(6)])       # Bourbaki


def simple(name):
    if name == "E8":
        return e8_simple()
    if name == "E6":
        return e8_simple()[:6]
    e = np.eye(8)
    return np.array([e[i] - e[i + 1] for i in range(5)] + [e[6] - e[7]])                                          # A5 + A1


class Lattice:
    def __init__(self, name, top=6.2):
        self.S = S = simple(name)
        C = S @ S.T
        self.W = np.linalg.solve(C, S)                                                                           # fundamental weights
        self.classes = [np.zeros(8)]
        for c in itertools.product((-1, 0, 1), repeat=len(S)):
            if name == "E8":
                break
            w = np.array(c) @ self.W
            if all(np.abs((w - y) @ self.W.T - np.round((w - y) @ self.W.T)).max() > 1e-4 for y in self.classes):
                self.classes.append(w)
        roots = [r for r in S]
        seen = {tuple(np.round(r, 3)) for r in roots}
        for r in roots:
            for t in S:
                y = r - (r @ t) * t
                k = tuple(np.round(y, 3) + 0.)
                if k not in seen:
                    seen.add(k)
                    roots.append(y)
        self.R = np.array(roots)
        X = {tuple(np.zeros(8))}
        new = X
        while new:                                                                                              # all vectors with norm <= top, by adding roots
            Y = np.unique(np.round((np.array(sorted(new))[:, None] + self.R).reshape(-1, 8), 3) + 0., axis=0)
            Y = Y[(Y * Y).sum(1) <= top + .01]
            new = {tuple(y) for y in Y} - X
            X = X | new
        self.X = np.array(sorted(X)) if name in ("E8", "A5A1") else np.round(np.array(sorted(X)) @ np.linalg.pinv(S @ self.W.T).T @ np.eye(8), 9) if False else np.array(sorted(X))
        c = np.round(self.X @ self.W.T)                                                                         # exact again
        self.X = c @ S
        self.rho = self.W.sum(0)

    def reduce(self, y):
        while True:
            m = self.R @ y
            i = int(m.argmax())
            if m[i] <= 1 + 1e-9:
                return y
            y = y - self.R[i]

    def near(self, y, top):
        """All vectors of the lattice + y with norm <= top (top <= 2)."""
        z = self.X + self.reduce(y)
        return z[(z * z).sum(1) <= top + TOL]


L8 = Lattice("E8")
CASES = {"z6i": ("E6", 6, [1, 1 / 6, 1 / 6, -1 / 3], lambda L: L.rho / 6), "z9": ("E6", 9, [1, 1 / 9, 2 / 9, 4 / 9], lambda L: L.rho / 9),
         "z6ii": ("A5A1", 6, [0, 1 / 6, 1 / 3, -1 / 2], lambda L: L.S[:5].T @ np.linalg.solve(L.S[:5] @ L.S[:5].T, np.ones(5)) / 6 + L.S[5] / 4)}
D4 = {}


def right_fermions(s, boson, top=1.):
    """r in V + s (bosons) or S + s."""
    c = np.r_[1., 0, 0, 0] if boson else np.full(4, .5)
    r = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)
    r = r[r.sum(1) % 2 == 0] + c + s - np.round(s[None])[0] * 0
    return r[(r * r).sum(1) <= top + TOL]


def reduce4(s):
    """s modulo the root lattice of SO(8), small."""
    t = s - np.round(s)
    n = np.round(s).sum() % 2
    if n:
        i = int(np.abs(t).argmax())
        t[i] -= np.sign(t[i]) if t[i] else 1
    return t


class String:
    def __init__(self, case, v):
        name, self.N, s, x = CASES[case]
        self.Lx = LX[name]
        self.x, self.s, self.v = x(self.Lx), np.array(s), np.asarray(v, float).reshape(3, 8)
        self.V2 = (self.v**2).sum() - self.x @ self.x - self.s @ self.s
        self.key = case

    def level(self):
        z = self.N * self.V2 / 2
        return abs(z - round(z)) < TOL

    def right(self, a):
        """[(class, k, r, boson, E_R)] with E_R <= 0; k and r carry the reduced representatives, phases use the true shift (they differ by lattice vectors with whole products only if V-shift is kept: we keep it)."""
        key = self.key, a
        if key in D4:
            return D4[key]
        out = []
        for b in (True, False):
            t = a * self.s
            q = reduce4(t)
            for r in right_fermions(q, b):
                for c, w in enumerate(self.Lx.classes):
                    for k in self.Lx.near(w + a * self.x, 1.):
                        e = (k @ k + r @ r) / 2 - .5
                        if e < TOL:
                            out.append((c, k, r, b, e))
        D4[key] = out
        return out

    def sector(self, a, lowest_only=False):
        """Massless and tachyonic states: (p (24), k, r, boson, E_R)."""
        out = []
        cache = {}
        for c, k, r, b, e in self.right(a):
            top = 2 + 2 * e
            z = (c, round(top, 5))
            if z not in cache:
                A, B, C = L8.near(a * self.v[0], top), L8.near(a * self.v[1], top), self.Lx.near(self.Lx.classes[c] + a * self.v[2], top)
                na, nb, nc = ((t * t).sum(1) for t in (A, B, C))
                i, j = np.nonzero(na[:, None] + nb <= top + TOL)
                P = []
                if len(i) and len(C):
                    m, n = np.nonzero(np.abs((na[i] + nb[j])[:, None] + nc - top) < TOL)
                    P = np.c_[A[i[m]], B[j[m]], C[n]]
                neutral = a == 0 and c == 0 and abs(e) < TOL
                cache[z] = P, neutral
            P, neutral = cache[z]
            ph0 = -(k @ self.x) - r @ self.s - a * self.V2 / 2
            if len(P):
                ph = P @ self.v.ravel() + ph0
                ok = np.abs(ph - np.round(ph)) < 1e-5
                out += [(p, k, r, b, e) for p in P[ok]]
            if neutral and abs(ph0 - round(ph0)) < 1e-5:
                out.append((np.zeros(24), k, r, b, e))
        return out

    def spectrum(self):
        """None if there is a tachyon."""
        sca, fer, vec, neu = Counter(), [], [], Counter()
        keep = []
        for a in range(self.N):
            for p, k, r, b, e in self.sector(a):
                if e < -TOL:
                    return None
                h = abs(r[0])
                if not p.any():
                    neu["scalar" if b and h < .4 else "vector" if b else "gravitino"] += 1
                elif b and h > .6:
                    vec.append(p)
                elif b:
                    sca[a] += 1
                    keep.append((a, p, k, r))
                elif r[0] > 0:
                    fer.append((a, p))
        return {"scalars": dict(sca), "fermions": fer, "vec": vec, "neutral": dict(neu), "scalar_states": keep}


LX = {n: Lattice(n) for n in ("E6", "A5A1")}


def kac(L, N, marks_of=None):
    """All shifts y with N y in the lattice, up to its Weyl group, by Kac labels (one simple component at a time)."""
    comps = [range(len(L.S))] if len(L.S) in (6, 8) and np.linalg.matrix_rank(L.S) and abs(L.S[5] @ L.S[4]) > .5 else [range(5), range(5, 6)]
    parts = []
    for c in comps:
        c = list(c)
        S = L.S[c]
        W = np.linalg.solve(S @ S.T, S)
        R = L.R[np.abs(L.R @ S.T).max(1) > .5]
        co = np.round(R @ W.T).astype(int)
        m = co[co.sum(1).argmax()]
        out = []

        def rec(i, left, y, m=m, W=W, S=S, out=out):
            if i == len(m):
                q = y / N
                z = N * q @ W.T
                if np.abs(z - np.round(z)).max() < 1e-6:                                                        # N q in the root lattice
                    out.append(q)
                return
            for t in range(left // m[i] + 1):
                rec(i + 1, left - t * m[i], y + t * W[i])
        rec(0, N, np.zeros(8))
        parts.append(out)
    return parts[0] if len(parts) == 1 else [a + b for a in parts[0] for b in parts[1]]


def lift_check(case):
    """Lowest E_R by sector, for bosons and fermions."""
    st = String(case, np.zeros((3, 8)))
    return st.N * (st.x @ st.x + st.s @ st.s), {a: (min((round(e, 4) for *_, b, e in st.right(a) if b), default=None), min((round(e, 4) for *_, b, e in st.right(a) if not b), default=None)) for a in range(st.N)}


def scan(case, path):
    name, N, *_ = CASES[case]
    A, B = kac(L8, N), kac(LX[name], N)
    print(case, "shifts of E8", len(A), "of", name, len(B), flush=True)
    c, rows = Counter(), {}
    for i, j in itertools.combinations_with_replacement(range(len(A)), 2):
        for m, z in enumerate(B):
            st = String(case, np.array([A[i], A[j], z]))
            if not st.level():
                continue
            c["level matched"] += 1
            if any(e < -TOL for a in range(1, N // 2 + 1) for *_, e in tachyons(st, a)):
                c["tachyon"] += 1
                continue
            s = st.spectrum()
            assert s is not None
            c["tachyon free"] += 1
            F = s["fermions"]
            n = net(F)
            if s["neutral"].get("gravitino"):
                c["supersymmetric"] += 1
                continue
            if not n:
                c["not chiral"] += 1
                continue
            c["chiral"] += 1
            odd = sum(k for a, k in s["scalars"].items() if a % 2)
            R = np.unique(np.round(np.array(s["vec"]), 6), axis=0) if s["vec"] else np.zeros((0, 24))
            fac = factors(R)
            fam = families([(a, p) for a, p in F], fac)
            r = {"i": [i, j, m], "v": np.array([A[i], A[j], z]).tolist(), "group": "+".join(x for x, _ in fac), "weyl": len(F), "scalars": s["scalars"], "neutral": s["neutral"], "copies": sorted(Counter(n.values()).items()), "families": fam, "anomaly": anomaly(F)[0]}
            if s["neutral"].get("scalar"):
                c["neutral scalars"] += 1
            if N % 2 == 0 and not odd:
                c["chiral, no odd scalar"] += 1
            if any(3 in x for x in fam.values()):
                c["net three"] += 1
                if N % 2 == 0 and not odd:
                    c["net three, no odd scalar"] += 1
            rows[f"{i},{j},{m}"] = r
    print(dict(c), "| largest anomaly", max((r["anomaly"] for r in rows.values()), default=0))
    json.dump({"count": dict(c), "rows": list(rows.values())}, open(path, "w"), default=int)


def tachyons(st, a):
    keep = [x for x in st.right(a) if x[3] and x[4] < -TOL]
    if not keep:
        return []
    full = D4[st.key, a]
    D4[st.key, a] = keep
    out = st.sector(a)
    D4[st.key, a] = full
    return out


if __name__ == "__main__":
    if sys.argv[1] == "check":
        for case in CASES:
            print(case, *lift_check(case))
    else:
        scan(sys.argv[1], sys.argv[2])
