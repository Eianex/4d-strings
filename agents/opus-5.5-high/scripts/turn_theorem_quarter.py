# ruff: noqa: E501, E741
r"""Right turn (1/4, 1/4, 1/2) without left turn: complete lists on the left lattice E8 + E8 + X, X = right point = D4 + A1^2 or A3^2  (task turn-theorem, step 2).

Group: g = e(v.p) x (turn; s), order 4, and h = e(u.p) x (-1)^F, order 2 (without h one supersymmetry stays).  The turn is the shift x of X: rho/4 on D4 and on each A3, root/4 on each A1.
(v, u) up to the Weyl group: v by Kac labels, u in (1/2 lattice)/lattice up to the reflections that keep v.   Not covered: discrete torsion, u or v with extra left order, other left lattices.
Question: can a string without tachyon and without massless odd scalars (sectors of h) have net three quark doublets?
Run: python FILE POINT OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from origin22_half import anomaly, factors, net
from origin22_points import families
from turn_theorem_spectrum import L8, TOL, kac, reduce4, right_fermions


def cartan(*parts):
    n = sum(m + 1 if t == "A" else m for t, m in parts)
    out, j = [], 0
    for t, m in parts:
        e = np.eye(n)[j:]
        out += [[e[i] - e[i + 1] for i in range(m)] if t == "A" else [e[i] - e[i + 1] for i in range(m - 1)] + [e[m - 2] + e[m - 1]]]
        j += m + 1 if t == "A" else m
    return [np.array(c) for c in out]


class Point:
    """A root lattice of rank 6 by components."""

    def __init__(self, *parts):
        from origin20_energy import coset
        self.C = cartan(*parts)
        self.S = np.concatenate(self.C)
        self.W = np.concatenate([np.linalg.solve(c @ c.T, c) for c in self.C])
        G = np.round(self.S @ self.S.T).astype(int)
        self.X = np.round(coset(G, np.zeros(6), 8.2)) @ self.S
        n = (self.X**2).sum(1)
        self.R = self.X[np.abs(n - 2) < TOL]
        self.classes = []
        for c in sorted(itertools.product(range(3), repeat=6), key=sum):
            w = np.array(c) @ self.W
            if all(np.abs((w - y) @ self.W.T - np.round((w - y) @ self.W.T)).max() > 1e-4 for y in self.classes):
                self.classes.append(w)
            if len(self.classes) == round(np.linalg.det(self.S @ self.S.T)):
                break
        self.classes = [min(self.X + w, key=lambda y: round(y @ y, 6)) for w in self.classes]

    def near(self, y, top):
        while True:                                                                                              # one step is not enough far from the origin
            m = self.R @ y
            i = int(m.argmax())
            if m[i] <= 1 + 1e-9:
                break
            y = y - self.R[i]
        z = self.X + y
        return z[(z * z).sum(1) <= top + TOL]

    def kac(self, N, target):
        """Shifts y with N y in the lattice + target, up to the Weyl group."""
        parts = []
        for S in self.C:
            W = np.linalg.solve(S @ S.T, S)
            R = self.R[np.abs(self.R @ S.T).max(1) > .5]
            co = np.round(R @ W.T).astype(int)
            m = co[co.sum(1).argmax()]
            out = []
            for t in itertools.product(*(range(N // k + 1) for k in m)):
                if np.dot(t, m) <= N:
                    y = np.array(t) @ W
                    z = (y - target) @ W.T
                    if np.abs(z - np.round(z)).max() < 1e-6:
                        out.append(y / N)
            parts.append(out)
        return [sum(c) for c in itertools.product(*parts)]


POINTS = {"D4A1A1": Point(("D", 4), ("A", 1), ("A", 1)), "A3A3": Point(("A", 3), ("A", 3))}


def turn_shift(p):
    return sum(np.linalg.solve(c @ c.T, c).sum(0) / 4 if len(c) > 1 else c[0] / 4 for c in p.C)


def halves(L, v):
    """Representatives u of (1/2 L)/L up to the reflections that keep v mod L."""
    n = len(L.S)
    keep = [r for r in L.R if abs(r @ v - round(r @ v)) < 1e-6]
    W = np.linalg.solve(L.S @ L.S.T, L.S)
    A = [np.round((L.S - np.outer(L.S @ r, r)) @ W.T).astype(int) % 2 for r in keep]
    w2 = 1 << np.arange(n)
    X = (np.arange(1 << n)[:, None] >> np.arange(n)) & 1
    im = [(X @ a % 2) @ w2 for a in {a.tobytes(): a for a in A}.values()]
    lab = np.arange(1 << n)
    while True:
        new = lab.copy()
        for t in im:
            new = np.minimum(new, new[t])
            np.minimum.at(new, t, new)
        if (new == lab).all():
            break
        lab = new
    return [X[i] @ L.S / 2 for i in np.unique(lab)]


def small(L, y):
    z = L.near(y, 2.1)
    return z[(z * z).sum(1).argmin()]


class Quarter:
    S0, F = np.array([0, .25, .25, -.5]), np.array([1., 0, 0, 0])
    right_cache, order = {}, 4

    def __init__(self, name, v, u):
        self.name, self.p = name, POINTS[name]
        self.x, self.v, self.u = turn_shift(self.p), v, u
        self.V, self.U = np.concatenate(v), np.concatenate(u)
        self.VV = self.V @ self.V - self.x @ self.x - self.S0 @ self.S0
        self.UU, self.VU = self.U @ self.U - 1, self.V @ self.U

    def right(self, a, b):
        key = self.name, a, b
        if key not in self.right_cache:
            out = []
            for bos in (True, False):
                for r in right_fermions(reduce4(a * self.S0 + b * self.F), bos):
                    for c, w in enumerate(self.p.classes):
                        for k in self.p.near(w + a * self.x, 1.):
                            e = (k @ k + r @ r) / 2 - .5
                            if e < TOL:
                                out.append((c, k, r, bos, e, -(k @ self.x) - r @ self.S0, -(r @ self.F)))
            self.right_cache[key] = out
        return self.right_cache[key]

    def states(self, a, b, only=lambda bos, r, e: True):
        out, cache = [], {}
        for c, k, r, bos, e, pv, pu in self.right(a, b):
            if not only(bos, r, e):
                continue
            top = 2 + 2 * e
            z = c, round(top, 5)
            if z not in cache:
                A, B = (L8.near(a * self.v[i] + b * self.u[i], top) for i in (0, 1))
                C = self.p.near(self.p.classes[c] + a * self.v[2] + b * self.u[2], top)
                na, nb, nc = ((t * t).sum(1) for t in (A, B, C))
                i, j = np.nonzero(na[:, None] + nb <= top + TOL)
                P = np.zeros((0, len(self.V)))
                if len(i) and len(C):
                    m, n = np.nonzero(np.abs((na[i] + nb[j])[:, None] + nc - top) < TOL)
                    P = np.c_[A[i[m]], B[j[m]], C[n]]
                cache[z] = P, P @ self.V - (a * self.VV + b * self.VU) / 2, P @ self.U - (a * self.VU + b * self.UU) / 2
            P, qv, qu = cache[z]
            if len(P):
                y, t = qv + pv, qu + pu
                ok = (np.abs(y - np.round(y)) < 1e-5) & (np.abs(t - np.round(t)) < 1e-5)
                out += [(q, k, r, bos, e) for q in P[ok]]
            if (a, b, c) == (0, 0, 0) and abs(e) < TOL and abs(pv - round(pv)) < 1e-5 and abs(pu - round(pu)) < 1e-5:
                out.append((np.zeros(len(self.V)), k, r, bos, e))
        return out

    def odd(self, stop=False):
        """(tachyons, massless scalars) of the sectors of h;  stop: end at the first sector that has any."""
        t = s = 0
        for a in range(self.order // 2 + 1):
            for x in self.states(a, 1, lambda bos, r, e: bos and abs(r[0]) < .4):
                t += x[4] < -TOL
                s += abs(x[4]) < TOL
            if t or stop and s:
                break
        return t, s


def spectrum(M):
    fer, vec, sca, neu = [], [], Counter(), Counter()
    for a, b in itertools.product(range(4), range(2)):
        for p, _k, r, bos, e in M.states(a, b):
            assert e > -TOL, ("tachyon", a, b)
            hel = abs(r[0])
            if not p.any():
                neu["scalar" if bos and hel < .4 else "vector" if bos else "gravitino"] += 1
            elif bos and hel > .6:
                vec.append(p)
            elif bos:
                sca[f"{a}{b}"] += 1
            elif r[0] > 0:
                fer.append((a, p))
    return fer, vec, dict(sca), dict(neu)


def scan(name, path):
    p = POINTS[name]
    E = [(v, u) for v in kac(L8, 4) for u in halves(L8, v)]
    X = [(v, u) for v in p.kac(4, 4 * turn_shift(p)) for u in halves(p, v)]
    E = [(small(L8, v), small(L8, u)) for v, u in E]
    X = [(small(p, v), small(p, u)) for v, u in X]
    x = turn_shift(p)
    c0 = x @ x + .375
    q = [np.array([(v @ v, u @ u, v @ u) for v, u in Z]) for Z in (E, X)]
    print(name, "pairs on E8", len(E), "on", name, len(X), flush=True)
    c, rows = Counter(), []
    for i, j in itertools.combinations_with_replacement(range(len(E)), 2):
        z = q[0][i] + q[0][j] + q[1]
        ok = np.abs(2 * (z[:, 0] - c0) - np.round(2 * (z[:, 0] - c0))) < 1e-5
        for t in (1, 2):
            ok &= np.abs(z[:, t] - np.round(z[:, t])) < 1e-5
        for m in np.flatnonzero(ok):
            M = Quarter(name, [E[i][0], E[j][0], X[m][0]], [E[i][1], E[j][1], X[m][1]])
            if not np.concatenate(M.u).any():
                continue
            c["consistent"] += 1
            if any(M.odd(stop=True)):
                c["tachyon or odd scalar"] += 1
                continue
            fer, vec, sca, neu = spectrum(M)
            if neu.get("gravitino"):
                c["supersymmetric"] += 1
                continue
            c["no odd scalar"] += 1
            n = net(fer)
            if not n:
                continue
            c["no odd scalar, chiral"] += 1
            R = np.unique(np.round(np.array(vec), 6), axis=0) if vec else np.zeros((0, len(M.V)))
            fac = factors(R)
            fam = families(fer, fac)
            if any(k % 2 for y in fam.values() for k in y):
                c["no odd scalar, some odd net number"] += 1
            if any(k == 3 for y in fam.values() for k in y):
                c["no odd scalar, net three"] += 1
            rows.append({"i": [i, j, int(m)], "v": [y.tolist() for y in M.v], "u": [y.tolist() for y in M.u], "group": "+".join(y for y, _ in fac), "weyl": len(fer), "scalars": sca, "neutral": neu, "copies": sorted(Counter(n.values()).items()), "families": fam, "anomaly": anomaly(fer)[0]})
            assert rows[-1]["anomaly"] < 1e-6
        if j == len(E) - 1:
            print(i, dict(c), flush=True)
            json.dump({"count": dict(c), "rows": rows}, open(path, "w"), default=int)


if __name__ == "__main__":
    scan(sys.argv[1], sys.argv[2])
