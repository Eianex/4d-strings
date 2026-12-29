"""Every reading of the hypercharge in one SU(5)_3 x SU(2)_3 string: three families, nothing else
chiral.  Colour sits in SU(5); the weak force is the rest of SU(5) (case "in") or the other SU(2)
(case "out").  Y = any combination of the five neutral directions that commute with both.
Run: python su5su2_hypercharge.py SHIFT T1,T2
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import su5su2_string as ss

FAMILY = {(3, 2, 1): 3, (-3, 1, -4): 3, (-3, 1, 2): 3, (1, 2, -3): 3, (1, 1, 6): 3}


def pieces(five, two, case):
    """[(colour, weak, y5 in sixths, T3 of the broken SU(2) in halves)] of one multiplet."""
    sign = 1 if five in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 0)) else -1
    base = {
        1: [(1, 1, 0)],
        5: [(3, 1, -2), (1, 2, 3)],
        10: [(3, 2, 1), (-3, 1, -4), (1, 1, 6)],
        24: [],
    }[{0: 1, 1: 5 if five in ((1, 0, 0, 0), (0, 0, 0, 1)) else 10, 2: 24}[sum(five)]]
    out = []
    for c, w, y in base:
        cc = c if c == 1 else sign * c
        if case == "in":
            t = {1: [0], 2: [1, -1], 3: [2, 0, -2]}[two]
            out += [(cc, w, sign * y, z) for z in t]
        elif two < 3:
            t = [0] if w == 1 else [1, -1]
            out += [(cc, two, sign * y, z) for z in t]
    return out


def charge(f):
    return round(f.free[0] * 30), round(f.free[8] * 3), round(f.free[9] * 3)


def components(fields, case):
    net = Counter()
    for f in fields:
        if f.name[0] == "Z":
            for _ in range(3):
                net[1, 1, 0, 0, *charge(f)] += 1
            continue
        for c, w, y, z in pieces(f.five, f.visible[1], case):
            net[c, w, y, z, *charge(f)] += 1
    return net


def readings(fields, case):
    net = components(fields, case)
    keys = list(net)
    v = np.array([k[2:] for k in keys], float)
    n = np.array([net[k] for k in keys])
    colour = np.array([k[0] for k in keys])
    weak = np.array([k[1] for k in keys])
    # basis: independent charge vectors of coloured pieces, Y = triality value + integer
    basis = []
    for i in np.argsort(-abs(colour) * 10 - weak):
        if np.linalg.matrix_rank(v[[*basis, i]]) > len(basis):
            basis.append(i)
    if len(basis) < 5:
        return []
    inv = np.linalg.inv(v[basis])
    unit = []
    for i in basis:
        # sixths of Y mod 6 for integer charge
        base = {(3, 2): 1, (3, 1): 2, (-3, 1): 4, (-3, 2): 5, (1, 2): 3, (1, 1): 0}
        b = base[int(colour[i]), int(weak[i])]
        unit.append([b + 6 * k for k in range(-3, 3)])
    out = []
    for y in itertools.product(*unit):
        coef = inv @ np.array(y, float)
        val = v @ coef
        r = np.round(val)
        whole = abs(val - r).max() < 1e-6
        total = Counter()
        for c, w, q, m in zip(colour, weak, np.round(val, 4), n, strict=True):
            total[int(c), int(w), float(q)] += int(m)
        left = {}
        for (c, w, q), m in total.items():
            conj = (-c if c != 1 else 1, w, -q + 0.0)
            d = m - total.get(conj, 0)
            if d > 0 and conj != (c, w, q):
                left[c, w, q] = d
        if left == FAMILY:
            a = [Fr(float(x)).limit_denominator(1000) / 6 for x in coef]
            c5, t, x, p, q = (float(z) for z in a)
            # y5 in sixths, T3 in halves
            k = 5 * (6 * c5) ** 2 + 3 * (2 * t) ** 2 + 180 * x**2 + 12 * (p * p + p * q + q * q)
            out.append((round(k / 3, 4), whole, [str(z) for z in a]))
    return sorted(out, key=lambda z: (z[0], str(z[2])))


def main(shift, torsion):
    _, fields, *_ = ss.string(shift, torsion)
    for case in ("in", "out"):
        found = readings(fields, case)
        print(case, len(found), "readings; (k_Y / k_2, all charges whole, coefficients)")
        for r in found[:12]:
            print("  ", r)


if __name__ == "__main__":
    main(int(sys.argv[1]), tuple(map(int, sys.argv[2].split(","))))
