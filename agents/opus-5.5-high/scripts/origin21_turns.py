# ruff: noqa: E501, E741
r"""D = 8, half, quarter and sixth turns of the right plane without assuming a torus: modular equations with the k purely left unit vectors split off  (task origin-21).

Every such string (rank not reduced, every element that leaves the right plane alone a pure shift) is a string of an odd unimodular lattice L of signature (18, 2) divided by g of order n = 2, 4, 6
on L, turning the right plane by 1/n (report, section 3);  L = Z^k + K, and the k unit vectors lambda_i are tachyons that g must remove.  They are 2 k free fermions, so by an inner change
g keeps every lambda_i with a phase e(a_i/n), a_i = 1 .. n/2.  No other tachyon: K has no purely left vector of norm 1 (origin-20).
Linear program of origin19_types.py (M = 2 n, one left vacuum, whole multiplicities >= 0, no tachyon) with the momenta split in (class of D_k, lambda charges) times (momentum in the rest):
    sector 0 below or at zero: the vacuum, E = 0;   sector h: the lambda states with their phases, E = 0;   twisted sectors: unknown numbers.
The same for every power g^t that still turns the plane (t = 2, 3): momenta that g permutes in orbits of size s give s states with phases y + M j/s; they do not appear in the
trace of g, they do in that of g^t.  All traces of g, g^2, g^3 together are one linear program.
Types: planes {j: a} (left planes turned by j/M), number of -1 directions.   Run: python FILE M [k ...]
"""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
from math import gcd

import numpy as np
from origin19_lp import setup
from origin19_types import tower, types
from scipy.optimize import linprog

SETUP = {}


def charges(M, c, a):
    """{class: (least energy, {(energy above it in 1/M, phase in 1/M relative to that one): number}, reference phase)}; classes 0 even, 1 odd (whole numbers), 2, 3 (half-odd)."""
    n, out = M // 2, {}
    for half in (0, 1):
        cur = {(Fr(0), Fr(0), 0): 1}
        for x in a:
            v = Fr(x, n)
            new = defaultdict(int)
            for (e, f, p), z in cur.items():
                for m in range(-9, 10):
                    u = m + Fr(half, 2) + c * v
                    if u * u <= 5:
                        new[e + u * u / 2, (f + v * u) % 1, (p + m) % 2] += z
            lo = min(e for e, _, _ in new)
            cur = {q: z for q, z in new.items() if q[0] <= lo + 2}
        for par in (0, 1):
            s = {(e, f): z for (e, f, p), z in cur.items() if p == par}
            if not s:
                continue
            e0, f0 = min(s)
            t = Counter()
            for (e, f), z in s.items():
                if e <= e0 + 1:
                    t[(e - e0) * M, ((f - f0) * M) % M] += z
            assert all(x.denominator == 1 and y.denominator == 1 for x, y in t)
            out[2 * half + par] = (e0, {(int(x), int(y)): z for (x, y), z in t.items()}, f0 * M)
    return out


def setup_(M):
    if M not in SETUP:
        unk, tach, A, _ = setup(M)
        SETUP[M] = {u: i for i, u in enumerate(unk)}, tach, A
    return SETUP[M]


def program(M, planes, neg, a, powers=True):
    """None if excluded at once, else (solution or None, names)."""
    tach = setup_(M)[1]
    k, n = len(a), M // 2
    rho = 18 - 2 * len(planes) - neg - k
    if rho < 0:
        return None
    cols, names, bounds = [], [], []                                   # columns: {(c, E, y): number}
    for c in range(n + 1):
        osc, vac = tower(M, c, planes, neg, rho + k, M)
        for cl, (e0, ch, f0) in (charges(M, c, a) if k else {0: (Fr(0), {(0, 0): 1}, Fr(0))}).items():
            full = Counter()
            for (x, y), z in osc.items():
                for (x2, y2), z2 in ch.items():
                    if x + x2 <= M:
                        full[x + x2, (y + y2) % M] += z * z2
            low = vac + e0 * M
            for E in range(int(np.ceil(low)), 1):
                p2 = (E - low) / M                                    # half the norm of the momentum in the rest
                if rho == 0 and p2:
                    continue
                for y in range(M):
                    if (c * y - E - c) % M:
                        continue
                    fix = None
                    if c == 0:
                        if E == -M:
                            if y or cl or p2:
                                continue
                            fix = 1
                        elif E or cl == 1:
                            continue
                    if c == n and k and cl < 2:                        # charges whole: only the unit vectors, with their phase
                        if E != -n or p2 or (y - f0) % M:
                            continue
                        fix = 1
                    if c == n and not k and E < 0:
                        continue
                    v = {(c, E + x, (y + ph) % M): z for (x, ph), z in full.items() if E + x <= 0}
                    bad = any((x, ph) in tach[c] for _, x, ph in v)
                    if bad and fix:
                        return None
                    if not bad:
                        cols.append(v)
                        names.append((c, cl, E, y, float(p2)))
                        bounds.append((fix, fix) if fix else (0, None))
    ts = [t for t in range(1, n) if n % t == 0 and (t == 1 or powers)]
    if powers:                                                         # orbits of momenta
        for c in range(n + 1):
            g = gcd(c % n, n) or n
            for s in range(2, n + 1):
                if g % s or n % s:
                    continue
                for E in range(-M + 1, 1):
                    if c in (0, n) and E < 0:
                        continue
                    for y in range(M // s):
                        v = {(c, E, y + M // s * j): 1 for j in range(s)}
                        if any((c * z - E - c) % M for _, _, z in v) or any((E, z) in tach[c] for _, _, z in v):
                            continue
                        cols.append(v)
                        names.append((c, "orbit", E, y, s))
                        bounds.append((0, None))
    rows = []
    for t in ts:
        idx, _, A = setup_(M // t)
        C = np.zeros((len(idx), len(cols)))
        for i, v in enumerate(cols):
            for (c, E, y), z in v.items():
                if c % t == 0:
                    key = (c // t, E // t, y % (M // t))
                    if E % t == 0 and key in idx:
                        C[idx[key], i] += z
        rows.append(A @ C)
    B = np.concatenate(rows)
    B = B[np.abs(B).max(1) > 1e-12]
    R = linprog(np.zeros(len(cols)), A_eq=B, b_eq=np.zeros(len(B)), bounds=bounds, method="highs")
    return (R.x if R.status == 0 else None), names


if __name__ == "__main__":
    M = int(sys.argv[1])
    ks = [int(x) for x in sys.argv[2:]] or range(19)
    n = M // 2
    for k in ks:
        good, tot = [], 0
        for planes, neg in types(M):
            if any(j % 2 for j in planes):                             # g has order n on L
                continue
            for a in combinations_with_replacement(range(1, n // 2 + 1), k):
                r = program(M, planes, neg, a)
                if r is None:
                    continue
                tot += 1
                if r[0] is not None:
                    good.append((dict(Counter(planes)), neg, a))
        print("M", M, "k", k, "cases", tot, "left", len(good), good[:60], flush=True)
