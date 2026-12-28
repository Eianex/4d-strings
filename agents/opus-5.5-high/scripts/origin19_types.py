# ruff: noqa: E501, E741
r"""D = 8, any order: the constraints of origin19_lp.py with the left side written as lattice momentum times oscillators  (task origin-19, point 3)

Parent: E8 x E8 / SO(32) string on a torus at any point (even unimodular lattice of signature (18, 2)).  Turn of Z_M: angle 2/M on the right plane, on the left a multiset of
planes with angles j/M, a number of -1 directions and rho directions that do not turn (there it is a shift).  Unknowns: N_c(p, y) >= 0, number of momenta of the unturned directions in
sector c with p^2/2 = E - (vacuum energy of the sector), y the turn phase relative to the right NS ground state.  Every momentum carries its whole tower of oscillators.
A type is excluded if the linear program without tachyons has no solution.  Run: python FILE M ...
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import gcd

import numpy as np
from origin19_lp import setup
from scipy.optimize import linprog


def phi(n):
    return sum(gcd(k, n) == 1 for k in range(1, n + 1))


def types(M):
    """Angles j (planes with angle j/M, 0 < j < M/2), number of -1 directions; from the cyclotomic factors of the isometry of the lattice."""
    m = M // gcd(2, M)
    others = [n for n in range(2, M + 1) if M % n == 0]
    # planes of a factor Phi_n (n > 2): j = M k / n for k < n/2 prime to n
    pl = {n: [M * k // n for k in range(1, (n + 1) // 2) if gcd(k, n) == 1] for n in others if n > 2}
    right = min(2 % M, M - 2)                                         # angle of the right plane as j <= M/2
    out = []

    def rec(k, left, acc, neg):
        if k == len(others):
            out.append((tuple(sorted(acc.elements())), neg))
            return
        n = others[k]
        if n == 2:
            lo = 0
            for a in range(lo, left + 1):
                rec(k + 1, left - a, acc, neg + a)
            return
        size = 2 * len(pl[n])
        a = 0
        while True:
            planes = Counter({j: a for j in pl[n]}) if a else Counter()
            if n == m:                                                # one of the planes of this factor is the right one
                if a == 0:
                    a += 1
                    continue
                planes[right] -= 1
                planes = +planes
            used = a * size - (2 if n == m else 0)
            if used > left:
                break
            rec(k + 1, left - used, acc + planes, neg)
            a += 1
    rec(0, 18, Counter(), 0)
    return sorted(set(out))


def tower(M, c, planes, neg, rho, top):
    """{(energy in units 1/M, phase): number} of the oscillators of sector c up to energy top (units 1/M), and the vacuum energy times M."""
    vac = Fr(-M)
    modes = []                                                       # (energy, phase, number)
    for j, a in Counter(planes).items():
        t = c * j % M
        vac += a * Fr(t * (M - t), 2 * M)
        modes += [(t or M, j, a), ((M - t), -j, a)]
    if neg:
        t = c * M // 2 % M if M % 2 == 0 else 0
        t = (c * (M // 2)) % M
        vac += neg * Fr(t * (M - t), 4 * M)
        modes += [(t or M, M // 2, neg)]
    modes += [(M, 0, 6 + rho)]
    out = Counter({(0, 0): 1})
    for en, ph, a in modes:
        for _ in range(a):
            new = Counter()
            for (x, y), k in out.items():
                for n in range((top - x) // en + 1):
                    new[x + n * en, (y + n * ph) % M] += k
            out = new
    return out, vac


SETUP = {}


def program(M, planes, neg, chiral=False):
    if M not in SETUP:
        SETUP[M] = setup(M)
    unk, tach, A, _ = SETUP[M]
    rho = 18 - 2 * len(planes) - neg
    idx = {u: k for k, u in enumerate(unk)}
    cols, names, bad = [], [], []
    for c in range(M // 2 + 1):
        tw, vac = tower(M, c, planes, neg, rho, M)
        for E in range(int(np.ceil(vac)), 1):
            for y in range(M):
                if (c * y - E - c) % M:
                    continue
                if c == 0 and not (E == -M and y == 0 or E == 0):
                    continue
                v, b = np.zeros(len(unk)), 0
                for (x, ph), k in tw.items():
                    if E + x > 0:
                        continue
                    key = (c, E + x, (y + ph) % M)
                    if key not in idx:
                        continue
                    v[idx[key]] += k
                    b += k * ((E + x, (y + ph) % M) in tach[c])
                cols.append(v)
                names.append((c, float(E - vac) / M, y))
                bad.append(b)
    C = np.array(cols).T
    B = A @ C
    bounds = [(1, 1) if x[0] == 0 and x[1] == 0 else (0, 0) if b else (0, None) for x, b in zip(names, bad, strict=True)]
    if rho == 0:
        bounds = [bb if abs(x[1]) < 1e-9 else (0, 0) for bb, x in zip(bounds, names, strict=True)]
    R = linprog(np.zeros(len(names)), A_eq=B, b_eq=np.zeros(len(B)), bounds=bounds, method="highs")
    return R, names, bad, B


if __name__ == "__main__":
    for M in [int(x) for x in sys.argv[1:]]:
        T, ok = types(M), []
        for planes, neg in T:
            R, names, bad, _ = program(M, planes, neg)
            if R.status == 0:
                ok.append((Counter(planes), neg))
                if len(ok) <= 6:
                    print("   allowed: planes {j: number}", dict(Counter(planes)), "-1 directions", neg, {(n[0], round(n[1], 3), n[2]): round(float(v), 2) for n, v in zip(names, R.x, strict=True) if v > 1e-7 and n[0]}, flush=True)
            elif R.status != 2:
                print("   status", R.status, planes, neg)
        print("M", M, "types", len(T), "not excluded", len(ok), flush=True)
        if len(ok) > 6:
            print("   all allowed:", [(dict(a), b) for a, b in ok])
