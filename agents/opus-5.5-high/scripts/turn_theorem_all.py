# ruff: noqa: E501, E741
r"""The strings of turn_theorem_sixh.py with net three Q and no odd scalar: origin of the Q, mass couplings, hypercharge, and flat directions of the planes that only h leaves at rest  (task turn-theorem).

Flat unturned directions of planes 1, 2 (angle 1/6): an affine set of roots, all with p.v equal to the phase of the plane, products <= 0 and a positive relation.   Only 1 and h leave those planes at rest, so the one-loop slope is that of the
parent E8 + E8 + E6 with h, divided by 6:  its sign per factor is known (R9468, R9480-R9483).
Run: python FILE SIX.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_scan import solve, species
from origin22_half import factors
from scipy.optimize import linprog
from turn_theorem_sixh import Six, spectrum
from turn_theorem_spectrum import LX, TOL


def rotated(B):
    """The same U(1)s in a generic basis: with an aligned basis the solver of nosusy_e6_scan can miss solutions (string 105, 121, 228: 0 instead of 2)."""
    return np.linalg.qr(np.random.default_rng(7).normal(size=(len(B), len(B))))[0] @ B


def splits(M, fer, fac):
    p, K = np.array([x for _, x in fer]), np.array([a for a, _ in fer])
    out = []
    for (n, c), (m, w) in itertools.product(fac, fac):
        if n == "A2" and m == "A1":
            a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
            s = ((a == (1, 0)).all(1) & (b == 1)).astype(int) - ((a == (0, 1)).all(1) & (b == 1)).astype(int)
            s = s if s.sum() >= 0 else -s
            out.append((int(s.sum()), {int(k): int(s[K == k].sum()) for k in range(6) if s[K == k].any()}, c, w))
    return out


def hyper(fer, fac, c, w):
    """Hypercharges inside the U(1)s with three exact families: (number, k_Y)."""
    p = np.array([x for _, x in fer])
    J = np.zeros((2, 24))
    J[:, 16:] = np.linalg.svd(LX["E6"].S)[2][6:]
    s = np.vstack([J, *[t for _, t in fac]])
    B = rotated(np.linalg.svd(s)[2][len(s):])
    a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
    n = ((a == (1, 0)).all(1) & (b == 1)).sum() - ((a == (0, 1)).all(1) & (b == 1)).sum()
    sol, cut = solve(species(p, c if n >= 0 else c[::-1], w, B), len(B), p.sum(0) @ B.T)
    return len(B), len(sol), sorted({round(float(2 * y @ y), 4) for y, F in sol if not len(F)}), bool(cut)


def flat(M):
    """{plane: {factor (0, 1: E8, 2: E6): flat direction exists}} for the unturned scalars, by linear programming."""
    s = [(p, r) for p, _k, r, b, e in M.states(0, 0) if b and abs(r[0]) < .4 and p.any() and abs(e) < TOL]
    out = {}
    for i in range(3):
        for f in range(3):
            q = np.unique(np.round([p for p, r in s if r[1 + i] > .5 and np.abs(p[8 * f:8 * f + 8]).max() > .1], 6), axis=0)
            if not len(q):
                continue
            z = linprog(np.zeros(len(q)), A_eq=np.vstack([q.T, np.ones(len(q))]), b_eq=np.r_[np.zeros(24), 1], bounds=(0, None))
            aff = False
            if z.status == 0:                                           # look for one with products <= 0 (an affine diagram)
                rng = np.random.default_rng(0)
                for _ in range(300):
                    z = linprog(rng.random(len(q)), A_eq=np.vstack([q.T, np.ones(len(q))]), b_eq=np.r_[np.zeros(24), 1], bounds=(0, None), method="highs-ds")
                    x = q[z.x > 1e-9]
                    if ((x @ x.T - 2 * np.eye(len(x))) < TOL).all():
                        aff = True
                        break
            out[i + 1, f] = (len(q), z.status == 0, aff)
    return out


if __name__ == "__main__":
    R = json.load(open(sys.argv[1]))["rows"]
    R = [r for r in R if not any(a[1] == "1" for a in r["scalars"]) and any(x == 3 for y in r["families"].values() for x in y)]
    for r in R:
        M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
        fer, vec, sca, neu = spectrum(M)
        fac = factors(np.unique(np.round(np.array(vec), 6), axis=0))
        print(r["i"], r["group"], len(fer), sca, neu)
        for n, k, c, w in splits(M, fer, fac):
            print("   Q", n, "by power", k, "U(1)s, solutions, k_Y, cut", hyper(fer, fac, c, w) if n == 3 else "")
        print("   flat unturned directions (plane, factor): (charges, D = 0 possible, affine set)", flat(M))
        print("   copies", Counter(len(x) for x in r["copies"]), r["copies"])
