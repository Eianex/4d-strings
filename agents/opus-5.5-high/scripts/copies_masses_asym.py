# ruff: noqa: E501, E731, E741
r"""Three plane copies of Q with an exact half turn of the three right planes (W -> -W): possible once left and right are different  (task copies-masses)

Lattice: N(E6^4) with glue code words (a, b, c, d); the right side is the E6 torus, L = orthogonal complement of an A2 inside the second E6 (22 dimensions).
Twist: right turn (1, 1, 1)/3 and the left shift V/3.  Second element: a left shift A/3 of order 3 (the asymmetric cousin of a Wilson line).
Symmetry g: -1 on the right E6 and (a, b, c, d) -> (a, -b, -d, -c) on the left.  It is an automorphism of the code; it fixes the first E6 vector by vector.
g commutes with the orbifold when V = (va, 0, vc, -vc) and A = (aa, 0, ac, -ac).

Part 1 (complete, exact): inside the first E6, colour and weak SU(2) are three nodes of the diagram; V and A act on the other three.  729 pairs of phases.  Counts the net number of plane triplets of Q when no (3,2) gauge boson is left (in the E8 of a symmetric torus it is even, R9301).
Part 2: one complete string of this kind, coloured states only: exactly three net Q, all from the planes, colour anomaly 0.
Run: python copies_masses_asym.py OUT.json
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np

# E6 Cartan matrix, nodes 1-2-3-4-5 in a line and 6 on 3
C6 = 2 * np.eye(6, dtype=int)
for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
    C6[i, j] = C6[j, i] = -1

def roots(C):
    """All roots in the basis of simple roots."""
    n = len(C)
    S = {tuple(r) for r in np.eye(n, dtype=int)}
    front = list(S)
    while front:
        x = np.array(front.pop())
        for i in range(n):
            y = x.copy()
            y[i] -= x @ C[i]
            t = tuple(int(q) for q in y)
            if t not in S:
                S.add(t)
                front.append(t)
    return np.array(sorted(S))


def local(C, col, weak):
    """Counter: (net plane triplets, are colour and weak SU(2) separate factors) over all phases of V and A that leave colour and weak alone and leave no (3,2) boson."""
    R = roots(C)
    free = [i for i in range(len(C)) if i not in (*col, weak)]
    dyn = R @ C                                                      # Dynkin labels
    hw = (dyn[:, col[0]] == 1) & (dyn[:, col[1]] == 0)               # highest weights of (3, 2) and of its conjugate (0 1)
    Q = R[hw & (dyn[:, weak] == 1)]
    tri = R[((dyn[:, col[0]] == 1) & (dyn[:, col[1]] == 0) | (dyn[:, col[0]] == 0) & (dyn[:, col[1]] == 1)) & (dyn[:, weak] == 0)]
    dou = R[(dyn[:, list(col)] == 0).all(1) & (dyn[:, weak] == 1)]
    dou = np.array([r for r in dou if any(r[i] for i in free)])
    P = np.array(list(itertools.product(range(3), repeat=2 * len(free))))
    v, a = P[:, :len(free)], P[:, len(free):]
    ph = lambda X, z: (z @ X[:, free].T) % 3
    vq, aq = ph(Q, v), ph(Q, a)
    ok = ((vq != 0) | (aq != 0)).all(1)
    net = ((aq == 0) & (vq == 1)).sum(1) - ((aq == 0) & (vq == 2)).sum(1)
    X = np.concatenate([tri, dou])
    sep = ((ph(X, v) != 0) | (ph(X, a) != 0)).all(1)
    return len(Q), Counter(zip(net[ok].tolist(), sep[ok].tolist(), strict=True)), (P[ok & sep], net[ok & sep], free)


def code():
    """The glue code of N(E6^4) and the check that g = (a, -b, -d, -c) is one of its automorphisms."""
    W = {tuple((x * p + y * q) % 3 for p, q in zip((0, 1, 1, 1), (1, 0, 1, 2), strict=True)) for x in range(3) for y in range(3)}
    return W, all((a, -b % 3, -d % 3, -c % 3) in W for a, b, c, d in W)


Q3 = np.rint(3 * np.linalg.inv(C6)).astype(int)                     # norm of a vector with Dynkin labels l: l Q3 l / 3
TRI = np.array([1, 2, 0, 1, 2, 0])                                  # triality of l
A2 = {0: {0: 1, 6: 6}, 1: {2: 3}, 2: {2: 3}}                        # 3 x norm -> vectors, for the classes of the dual of A2


def dual(top):
    """All vectors (Dynkin labels) of the dual of E6 with norm <= top."""
    out = []
    for d in itertools.product(*(range(int((3 * top / Q3[i, i]) ** 0.5) + 1) for i in range(6))):
        x = np.array(d)
        if x @ Q3 @ x <= 3 * top:
            orb, front = {d}, [d]
            while front:
                x = np.array(front.pop())
                for i in np.nonzero(x)[0]:
                    y = tuple((x - x[i] * C6[i]).tolist())
                    if y not in orb:
                        orb.add(y)
                        front.append(y)
            out += list(orb)
    return np.array(out)


class String:
    """Left shifts V = (va, 0, vc, -vc)/3 and A = (aa, 0, ac, -ac)/3 on the 22-dimensional lattice, brother m; the A element is a pure left shift."""

    def __init__(self, va, vc, aa, ac, m):
        self.va, self.vc, self.aa, self.ac, self.m = (*(np.array(x) for x in (va, vc, aa, ac)), m)
        dot = lambda x, y, z, t: int(x @ Q3 @ y + 2 * z @ Q3 @ t)
        self.VV, self.AA, self.VA = dot(self.va, self.va, self.vc, self.vc), dot(self.aa, self.aa, self.ac, self.ac), dot(self.va, self.aa, self.vc, self.ac)
        assert not self.VV % 18 and not self.AA % 18 and not self.VA % 9                  # level matching
        assert (self.va - self.vc) @ TRI % 3 == 0 == (self.aa - self.ac) @ TRI % 3         # V and A are glue vectors
        self.Y = dual(18)
        self.n = np.einsum("ij,jk,ik->i", self.Y, Q3, self.Y)                             # 27 x norm of y / 3
        k = (self.Y % 3) @ (3 ** np.arange(6))
        self.bucket = {q: np.nonzero(k == q)[0] for q in range(729)}
        self.words = sorted(code()[0])

    def part(self, s, c, xA, xV, sel=None):
        """Vectors p = P + s/3 of one E6, P of triality c: {(27 p^2, 27 p.A, 27 p.V mod 27): number}."""
        i = self.bucket[int((s % 3) @ (3 ** np.arange(6)))]
        i = i[((self.Y[i] - s) // 3 @ TRI) % 3 == c]
        if sel is not None:
            i = i[sel[i]]
        y = self.Y[i] @ Q3
        u, n = np.unique(np.c_[self.n[i], y @ xA % 27, y @ xV % 27], axis=0, return_counts=True)
        return dict(zip(map(tuple, u.tolist()), n.tolist(), strict=True))

    def second(self, c, star):
        out = Counter()
        for j in range(3) if star else [0]:
            for (n1, m1), (n2, m2) in itertools.product(A2[(c + j) % 3].items(), A2[(j - c) % 3].items()):
                out[9 * (n1 + n2)] += m1 * m2
        return out

    def count(self, lab, turned):
        """States with norm 2 whose first E6 part has the labels (colour 1, colour 2, weak): {phase of the twist: number}; `turned` counts the massless states at one fixed point."""
        sel = (self.Y[:, [0, 1, 3]] == 3 * np.array(lab)).all(1)
        out = Counter()
        for k, (ca, cb, cc, cd) in itertools.product(range(3), self.words):
            fa = self.part(k * self.aa + turned * self.va, ca, self.aa, self.va, sel)
            if not fa:
                continue
            s = k * self.ac + turned * self.vc
            rest = Counter()
            for (n1, p1, q1), m1 in self.part(s, cc, self.ac, self.vc).items():
                for (n2, p2, q2), m2 in self.part(-s, cd, -self.ac, -self.vc).items():
                    if n1 + n2 <= 54:
                        rest[n1 + n2, (p1 + p2) % 27, (q1 + q2) % 27] += m1 * m2
            for ((n0, p0, q0), m0), (nb, mb), ((n1, p1, q1), m1) in itertools.product(fa.items(), self.second(cb, turned).items(), rest.items()):
                if n0 + nb + n1 != 54 or (2 * (p0 + p1) - k * self.AA - turned * (2 * self.VA + 18 * self.m)) % 54:
                    continue
                f = 0 if turned else (q0 + q1 + 9 * k * self.m) % 27
                assert f % 9 == 0
                out[f // 9] += m0 * mb * m1
        return out

    def plane_vectors(self, lab):
        """The charge vectors of the plane states themselves: (k, 3 pa, 3 x norm of pb, 3 pc, 3 pd, phase, fixed by g?)."""
        sel = (self.Y[:, [0, 1, 3]] == 3 * np.array(lab)).all(1)
        out = []

        def vectors(s, c, chosen=None):
            i = self.bucket[int((s % 3) @ (3 ** np.arange(6)))]
            i = i[((self.Y[i] - s) // 3 @ TRI) % 3 == c]
            return i if chosen is None else i[chosen[i]]

        for k, (ca, cb, cc, cd) in itertools.product(range(3), self.words):
            C, D = vectors(k * self.ac, cc), vectors(-k * self.ac, cd)
            for i in vectors(k * self.aa, ca, sel):
                for nb, mb in self.second(cb, False).items():
                    for x in C:
                        for y in D[self.n[D] == 54 - self.n[i] - nb - self.n[x]]:
                            a, c, d = self.Y[i], self.Y[x], self.Y[y]
                            pA = int(a @ Q3 @ self.aa + (c - d) @ Q3 @ self.ac)
                            pV = int(a @ Q3 @ self.va + (c - d) @ Q3 @ self.vc)
                            if (2 * pA - k * self.AA) % 54 == 0 and (pV + 9 * k * self.m) % 27:
                                out += [(k, a.tolist(), nb // 9, c.tolist(), d.tolist(), (pV + 9 * k * self.m) % 27 // 9, nb == 0 and (c == -d).all().item())] * mb
        return out

    def fixed_by_g(self):
        """Among the plane Q (k = 0, inside the first E6 alone) all are fixed by g; their number, phase 1 minus phase 2."""
        R = roots(C6)
        h = R @ C6
        q = R[(h[:, 0] == 1) & (h[:, 1] == 0) & (h[:, 3] == 1)]
        v, a = q @ self.va % 3, q @ self.aa % 3
        return int(((a == 0) & (v == 1)).sum() - ((a == 0) & (v == 2)).sum())


EXAMPLE = [[0, 0, 0, 0, 2, 2], [1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 2], [0, 1, -1, 1, 0, 0], 0]
LAB = {"(3,2)": (1, 0, 1), "(3b,2)": (0, 1, 1), "(3,1)": (1, 0, 0), "(3b,1)": (0, 1, 0), "colour roots": (1, 1, 0), "weak roots": (0, 0, 2)}


def content(s):
    """Bosons, plane triplets (left minus right hand) and copies at the three fixed points."""
    u, t = ({k: s.count(l, z) for k, l in LAB.items()} for z in (0, 1))
    b = {k: v[0] for k, v in u.items()}
    net = {k: (3 * (u[f"(3,{x})"][1] - u[f"(3b,{x})"][1]), 3 * (t[f"(3,{x})"][0] - t[f"(3b,{x})"][0])) for k, x in (("(3,2)", 2), ("(3,1)", 1))}
    return {"gauge bosons": b, "net from the planes and from the fixed points": net, "colour anomaly": 2 * sum(net["(3,2)"]) + sum(net["(3,1)"]), "planes": {k: dict(v) for k, v in u.items()}, "points": {k: v[0] for k, v in t.items()}}


if __name__ == "__main__":
    out = {}
    for n, C, col, weak in (("E6", C6, (0, 1), 3),):
        q, c, _ = local(C, col, weak)
        out[n] = {"kinds of (3,2)": q, "net, separate": {str(k): v for k, v in sorted(c.items())}}
        print(n, out[n])
    print("g is an automorphism of the code", code()[1])
    x = String(*EXAMPLE)
    out["example"] = {"va, vc, aa, ac, m": EXAMPLE, **content(x), "charge vectors of the plane Q": x.plane_vectors(LAB["(3,2)"]), "of the plane anti-Q": x.plane_vectors(LAB["(3b,2)"])}
    for k, v in out["example"].items():
        print(k, v)
    with open(sys.argv[1], "w") as fh:
        json.dump(out, fh, indent=1)
