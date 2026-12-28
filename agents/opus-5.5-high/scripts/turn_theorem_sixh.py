# ruff: noqa: E501, E741
r"""Right turn (1/6, 1/6, 1/3) with its supersymmetric lift, order 6, and a separate h = e(u.p) x (-1)^F, no left turn, left lattice E8 + E8 + E6  (task turn-theorem, step 1).

Here every plane is at rest under an element that breaks supersymmetry (h), so no flat direction of the unturned scalars stays flat at one loop for that reason alone; the price is more sectors with S < 1.
Reuses turn_theorem_quarter.Quarter with another point, turn and order.
Run: python FILE count | python FILE scan OUT.json U8 U8' U6      U = 0, 1 (E7 A1), 2 (D8) for E8 and 0, 1 (D5), 2 (A5 A1) for E6: type of u on each factor
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
import turn_theorem_quarter as T
from origin22_half import anomaly, factors, net
from origin22_points import families
from turn_theorem_spectrum import L8, LX, TOL, kac


class E6Point:
    def __init__(self):
        L = LX["E6"]
        self.S, self.W, self.X, self.R, self.C = L.S, L.W, L.X, L.R, [L.S]
        self.classes = [min(self.X + w, key=lambda y: round(y @ y, 6)) for w in L.classes]

    near = T.Point.near


T.POINTS["E6"] = P6 = E6Point()
X6 = LX["E6"].rho / 6


class Six(T.Quarter):
    S0 = np.array([0, 1 / 6, 1 / 6, -1 / 3])
    right_cache = {}

    def __init__(self, v, u):
        self.name, self.p, self.x, self.v, self.u = "E6", P6, X6, v, u
        self.V, self.U = np.concatenate(v), np.concatenate(u)
        self.VV, self.UU, self.VU = self.V @ self.V - X6 @ X6 - self.S0 @ self.S0, self.U @ self.U - 1, self.V @ self.U

    def odd(self):
        t = s = 0
        for a in (0, 1, 3, 2):
            for x in self.states(a, 1, lambda bos, r, e: bos and abs(r[0]) < .4):
                t += x[4] < -TOL
                s += abs(x[4]) < TOL
            if t:
                break
        return t, s


def kind(L, u):
    """Type of the half shift u: number of roots it keeps."""
    k = int((np.abs(L.R @ u - np.round(L.R @ u)) < 1e-6).sum())
    return {240: 0, 128: 1, 112: 2, 72: 0, 40: 1, 32: 2}[k]


def pairs():
    E = [(v, u) for v in kac(L8, 6) for u in T.halves(L8, v)]
    X = [(v, u) for v in kac(LX["E6"], 6) for u in T.halves(P6, v)]
    return [(T.small(L8, v), T.small(L8, u), kind(L8, u)) for v, u in E], [(T.small(P6, v), T.small(P6, u), kind(P6, u)) for v, u in X]


def todo(E, X, k):
    A, B, C = [x for x in E if x[2] == k[0]], [x for x in E if x[2] == k[1]], [x for x in X if x[2] == k[2]]
    q = [np.array([(v @ v, u @ u, v @ u) for v, u, _ in Z]) for Z in (A, B, C)]
    for i, j in itertools.product(range(len(A)), range(len(B))):
        if k[0] == k[1] and j < i:
            continue
        z = q[0][i] + q[1][j] + q[2]
        ok = np.abs(3 * z[:, 0] - np.round(3 * z[:, 0])) < 1e-5
        for t in (1, 2):
            ok &= np.abs(z[:, t] - np.round(z[:, t])) < 1e-5
        for m in np.flatnonzero(ok):
            yield (i, j, int(m)), A[i], B[j], C[m]


def spectrum(M):
    fer, vec, sca, neu = [], [], Counter(), Counter()
    for a, b in itertools.product(range(6), range(2)):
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


if __name__ == "__main__":
    E, X = pairs()
    print("pairs", Counter(x[2] for x in E), Counter(x[2] for x in X), flush=True)
    if sys.argv[1] == "count":
        for k in itertools.product(range(3), range(3), range(3)):
            if k[0] <= k[1] and any(k):
                print(k, sum(1 for _ in todo(E, X, k)), flush=True)
    else:
        k, c, rows = tuple(int(x) for x in sys.argv[3:6]), Counter(), []
        for i, *z in todo(E, X, k):
            M = Six([x[0] for x in z], [x[1] for x in z])
            c["consistent"] += 1
            t, s = M.odd()
            if t:
                continue
            c["tachyon free"] += 1
            fer, vec, sca, neu = spectrum(M)
            n = net(fer)
            if neu.get("gravitino") or not n:
                continue
            c["chiral"] += 1
            fac = factors(np.unique(np.round(np.array(vec), 6), axis=0))
            fam = families(fer, fac)
            three = any(x == 3 for y in fam.values() for x in y)
            c["no odd scalar"] += not s
            c["net three"] += three
            c["net three, no odd scalar"] += three and not s
            rows.append({"i": i, "v": [x[0].tolist() for x in z], "u": [x[1].tolist() for x in z], "group": "+".join(x for x, _ in fac), "weyl": len(fer), "scalars": sca, "neutral": neu, "copies": sorted(Counter(n.values()).items()), "families": fam, "anomaly": anomaly(fer)[0]})
        print(k, dict(c), "largest anomaly", max([r["anomaly"] for r in rows], default=0))
        json.dump({"kind": k, "count": dict(c), "rows": rows}, open(sys.argv[2], "w"), default=int)
