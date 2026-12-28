# ruff: noqa: E501, E741
r"""Hypercharges with exactly three net families, three Q on the planes and light u at the points (task origin-16).

For every class of origin16_classes: Y is any vector orthogonal to colour and the weak force (13 unknowns, both E8), no symmetry asked.  Imposed first: 6Y = 1 on the plane Q, -4 on one plane antitriplet (the top needs it).
kind A: also 6Y(ubar) = 4 on a triplet of the planes (two u copies leave with one vev of the planes);  kind P: on a triplet of the points;  kind T: no plane antitriplet is a u (top at order 4).
Then the backtracking of wminus_hyper_all: every net charge must be a family member or cancel.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json OUT.json KIND [STOP [KMAX]]
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction

import numpy as np
import wminus_charges as C
import wminus_flags as W
import wminus_hyper as H
import wminus_hyper_all as HA

H.CAP = 10**9
KD = {(1, 0, 1): ("32", 1), (0, 1, 1): ("32", -1), (0, 1, 0): ("3b", 1), (1, 0, 0): ("3b", -1), (0, 0, 1): ("2", 1), (0, 0, 0): ("1", 1)}
SM = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])


def forms(e):
    """basis of the possible Y, net fields {(kind, 6 p.basis): number}, and the plane fields apart {(kind, sign): set of forms}, points too."""
    w = np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), W.ALL[list(e["second"])] @ C.SIMPLE]
    p, m, tw, _ = C.raw(w)
    n = np.where(tw > 0, m, 1)
    basis = H.null_int(SM)
    q = np.rint(p @ SM.T).astype(int)
    x = np.rint(6 * p @ basis.T).astype(int)
    net, where = Counter(), {}
    for a, b, k, t in zip(map(tuple, q.tolist()), x.tolist(), n.tolist(), tw.tolist(), strict=True):
        if a in KD:
            kd, s = KD[a]
            f = tuple(s * y for y in b)
            net[kd, f] += s * k
            where.setdefault((kd, s, t > 0), Counter())[f] += k
    return basis, net, where


def eq(f, v):
    return (*f, -v % H.PR)


class Bounded(HA.All):
    """Stops a branch as soon as the least k_Y = 2 Y.Y allowed by its equations is above kmax: the list is complete below it."""

    def __init__(self, f, basis, stop, kmax):
        super().__init__(f, len(basis), stop)
        self.kmax = kmax
        self.g = basis @ basis.T
        self.gi = np.linalg.inv(self.g)

    def least_k(self, eqs):
        k = self.key(eqs)
        a = np.array([[float(HA.rational(x)) for x in r] for r in k]).reshape(-1, self.dim + 1)
        m, b = a[:, :-1], -a[:, -1]
        return 2 * float(b @ np.linalg.solve(m @ self.gi @ m.T, b)) if len(k) else 0.0

    def run(self, tot=None, eqs=()):
        if self.least_k(eqs) > self.kmax + 1e-9:
            return None
        return super().run(tot, eqs)


def search(e, kind, stop=3000, kmax=np.inf):
    basis, net, where = forms(e)
    dim = len(basis)
    s = Bounded(net, basis, stop, kmax)
    q = list(where["32", 1, False])
    u = sorted(where.get(("3b", 1, False), {}))
    ub = sorted(where.get(("3b", -1, kind == "P"), {}))
    cap = False
    if kind == "T":
        starts = [[eq(q[0], 1)]]
    else:
        starts = [[eq(q[0], 1), eq(f, -4), eq(g, -4)] for f in u for g in ub]
    for st in starts:
        tot, eqs, good = s.reduce(s.start), (), True
        for z in st:
            z = [x % H.PR for x in z]
            r = s.key((*eqs, z))
            if any(not any(row[:-1]) for row in r):
                good = False                    # 0 = number
                break
            if len(r) == len(s.key(eqs)):       # already there
                continue
            # z reduced by the equations used so far
            for row in s.key(eqs):
                j = next(i for i in range(dim) if row[i])
                z = [(a - z[j] * b) % H.PR for a, b in zip(z, row, strict=True)]
            tot, eqs = s.sub(tot, z), (*eqs, tuple(z))
        if good and s.run(tot, eqs) == "cap":
            cap = True
            break
    return basis, s, cap, where


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    L = json.load(open(sys.argv[1]))
    kind, stop = sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 3000
    kmax = float(sys.argv[5]) if len(sys.argv) > 5 else np.inf
    want = {"A": lambda r: r[3] and r[4], "P": lambda r: r[3] and r[6] >= 2, "T": lambda r: r[5] > 0}[kind]
    out, res = [], Counter()
    for i, e in enumerate(L):
        if not want(e["row"]):
            continue
        t0 = time.time()
        basis, s, cap, _ = search(e, kind, stop, kmax)
        ks = Counter()
        for k in s.found:
            y, ky = HA.least(basis, k)
            ks[str(ky)] += 1
            out.append({"class": i, "row": e["row"], "Y": [str(v) for v in y], "k_Y": str(ky), "free": len(basis) - len(k)})
        res["cap" if cap else "complete", bool(s.found)] += 1
        print(i, e["row"], "steps", s.nodes, "stopped" if cap else "complete", "| solutions", len(s.found), dict(sorted(ks.items(), key=lambda x: float(Fraction(x[0])))[:6]), f"{time.time() - t0:.0f}s", flush=True)
    print(kind, dict(res))
    json.dump(out, open(sys.argv[2], "w"))
