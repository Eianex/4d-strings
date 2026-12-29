# ruff: noqa: E501, E741
r"""All strings M30 or M31 divided by one shift of order 2 or 3: gauge group, colour x weak with three net Q, hypercharges with three complete net families, content  (task sixth-shifts, step 1 and 2)

Complete loop for order 2.  For order 3 see sixth_shifts_three.py.
Run: python FILE S1_OR_S3 OUT.json
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_scan import basis, fractional, orient, solve, species
from nosusy_z3_class import algebra
from sixth_shifts_engine import Shifted, shifts
from sixth_susy_engine import left
from sixth_susy_scan import numbers
from sixth_susy_yukawa import Model
from turn_theorem_all import rotated

L = left("E6E6E6A2A2")
BASE = {d["label"]: d for d in json.load(open("../data/sixth_susy.json"))["strings"]}


class SModel(Model):
    """sixth_susy_yukawa.Model on the lattice of the shift."""

    def __init__(self, S, ic=0, iw=0, Y=None):
        self.L, self.S = S.L, S
        self.g = S.gauge()
        self.al = algebra(self.g)
        self.ch = S.chirals()
        self.P = np.array([x[1] for x in self.ch])
        self.K = np.array([x[0] for x in self.ch])
        self.k, self.h = np.array([x[2] for x in self.ch]), np.array([x[3] for x in self.ch])
        self.c, self.nQ = orient(self.P, self.al[ic][1], self.al[iw][1])
        self.w = self.al[iw][1]
        self.X = np.c_[self.P, self.k, self.h]
        if Y is not None:
            self.set(Y)


def anomaly(g, al, p):
    """Largest violation of: no non-abelian cubic anomaly, and one universal Green-Schwarz ratio for all mixed and cubic anomalies.
    tr(x) for a generic Cartan direction x: sum (p.x)^3 = x^2 (A.x) / 4 with A = sum p."""
    rng, A, worst = np.random.default_rng(3), p.sum(0), 0.
    J = np.zeros((p.shape[1] // 3, p.shape[1]))
    for m in range(len(J)):
        J[m, 3 * m:3 * m + 3] = 1
    for _ in range(4):
        x = rng.normal(size=p.shape[1])
        x -= J.T @ (J @ x) / 3
        worst = max(worst, abs(((p @ x)**3).sum() - (x @ x) * (A @ x) / 4))
    return float(worst)


def study(g, ch):
    al = algebra(g)
    if not {"A2", "A1"} <= {n for n, _ in al}:
        return None
    p, K = np.array([x[1] for x in ch]), np.array([x[0] for x in ch])
    B = basis(al, L)
    out = {"algebra": "+".join(n for n, _ in al), "u1": len(B), "chirals": len(p), "sectors": {str(a): n for a, n in Counter(K.tolist()).items()}, "anomaly": anomaly(g, al, p), "sm": []}
    for i, (n, c) in enumerate(al):
        for j, (m, w) in enumerate(al):
            if n != "A2" or m != "A1":
                continue
            c2, q = orient(p, c, w)
            r = {"c": i, "w": j, "nQ": q}
            if q == 3 and len(B):
                b = rotated(B)
                sol, r["cut"] = solve(species(p, c2, w, b), len(b), p.sum(0) @ b.T)
                r["sol"] = []
                for y, F in sol:
                    Y = y @ b
                    s = {"Y": Y.tolist(), "free": len(F), "kY": round(float(2 * y @ y), 4)}
                    N = numbers(p, c2, w, Y)
                    s |= {"mirror Q": int(N["~Q", -1.]), "Higgs": int(N["2", 3.]), "extra e": int(N["1", -6.]), "extra d": int(N["3", -2.]), "extra u": int(N["3", 4.]),
                          "fractional": int(fractional(p, c2, w, Y).sum()), "numbers": sorted((f"{k} {q:g}", v) for (k, q), v in N.items())}
                    r["sol"].append(s)
            out["sm"].append(r)
    return out


def one(V, l, n, k):
    S = Shifted(L, V, l / n, n, k)
    g = S.gauge()
    if not {"A2", "A1"} <= {x for x, _ in algebra(g)}:
        return None
    return study(g, S.chirals())


if __name__ == "__main__":
    V, t0, c, rows = BASE[sys.argv[1]]["V"], time.time(), Counter(), []
    X = shifts(L, V, 2)
    for m, (l, size) in enumerate(X):
        if not (np.abs(l).max() > 1e-6):
            continue
        for k in range(2):
            c["strings"] += 1
            o = one(V, l, 2, k)
            if o is None:
                continue
            c["SU(3) and SU(2)"] += 1
            assert o["anomaly"] < 1e-6, (l, k, o["anomaly"])
            c["net three Q"] += any(r["nQ"] == 3 for r in o["sm"])
            s = [s for r in o["sm"] for s in r.get("sol", [])]
            c["cut searches"] += any(r.get("cut", False) for r in o["sm"])
            c["three families"] += bool(s)
            if any(r["nQ"] == 3 for r in o["sm"]):
                rows.append({"l": np.round(l, 6).tolist(), "n": 2, "k": k, "size": size, **o})
        if m % 200 == 0 or m == len(X) - 1:
            print(m, len(X), dict(c), round(time.time() - t0), "s", flush=True)
            json.dump({"count": dict(c), "rows": rows}, open(sys.argv[2], "w"))
