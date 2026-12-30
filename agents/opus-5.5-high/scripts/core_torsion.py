# ruff: noqa: B905, E501
r"""core-torsion: the integer rule of the handed charges on M50, from its definition  (report core-torsion.md)

M50 = SO(16) x SO(16) without supersymmetry on T6/Z3, turn (1,1,-2)/3 on the right, shift V = (1^6,0^2)(1^6,0^2)/3 on the left, no Wilson lines.
Built here from the lattice classes (O, V, S, C), without the older program of the line.

rule       v = whole-number charge (every state of the string has v.P in Z).  With dH = p1/2 - (v.v/2) c1^2 and a coupling N B c1, N whole,
           cancelling the anomaly of the left-handed Weyl fermions  sum(Q^3) c1^3/6 - sum(Q) c1 p1/24  gives
           sum Q = 12 N,   sum Q^3 = 3 (v.v) N,   sum Q (index of SU(n), fundamental = 1) = N (level 1), up to one common sign.
degrees    dimensions D whose group TMF^(22+D) has a part of three (degrees of the 3-torsion of tmf, period 72, from the opened tables)
Whole-number arithmetic.  Run: python core_torsion.py   (seconds)
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

import numpy as np

# all charges are stored six times larger, so that everything is a whole number; lengths squared are 36 times larger
V8 = (2,) * 6 + (0,) * 2
TURN = (0, 2, 2, -4)


def shorts(cls, shift, top):
    """vectors of a class of D8, moved by `shift`, with length squared <= top"""
    out = []
    rng = (3, -3, 9, -9) if cls in "SC" else (0, 6, -6, 12, -12)
    want = 6 if cls in "VC" else 0

    def go(i, p, n):
        if i == 8:
            if (sum(p) - sum(shift)) % 12 == want:
                out.append((p, n))
            return
        for x in rng:
            y = x + shift[i]
            if n + y * y <= top:
                go(i + 1, p + (y,), n + y * y)
    go(0, (), 0)
    return out


def right(cls):
    return [r for r in product((3, -3), repeat=4) if sum(x < 0 for x in r) % 2 == (cls == "C")]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def fermions():
    """Counter {6 x charge vector of 16 entries: number of left-handed Weyl fermions}; the first right entry is the 4D helicity"""
    out, zero, W = Counter(), (0,) * 8, V8 + V8
    pairs = {"S": (("O", "S"), ("S", "O")), "C": (("V", "V"), ("C", "C"))}   # space-time spinor class -> left classes
    A0 = {c: shorts(c, zero, 72) for c in "OVSC"}
    A1 = {c: shorts(c, V8, 48) for c in "OVSC"}
    osc = {0: 1, 12: 3, 24: 9}    # 36 x N: vacuum, three modes 1/3, then three modes 2/3 and six pairs of modes 1/3
    for rc, lefts in pairs.items():
        tw = [r for r in (tuple(x + y for x, y in zip(r, TURN)) for r in right(rc)) if dot(r, r) == 12]
        for a, b in lefts:
            for (p, n), (q, m) in product(A0[a], A0[b]):
                if n + m == 72:
                    c = dot(p + q, W)
                    out[p + q] += sum(1 for r in right(rc) if r[0] < 0 and (c - dot(r, TURN)) % 36 == 0)
            # class g: right (r + v)^2 = 1/3, left (P + V)^2 = 4/3 - 2 N; 27 points, every level-matched state survives (order prime)
            for (p, n), (q, m) in product(A1[a], A1[b]):
                N2 = 48 - n - m
                if N2 >= 0 and N2 % 24 == 0:
                    for r in tw:
                        out[p + q if r[0] < 0 else tuple(-x for x in p + q)] += 27 * osc[N2 // 2]    # the antiparticle sits in g^2
    return Counter({p: n for p, n in out.items() if n})


def main():
    f = fermions()
    print("left-handed Weyl fermions:", sum(f.values()), "(published table: 896)")
    roots = {}
    for e in (0, 8):
        for i, j in combinations(range(6), 2):
            v = [0] * 16
            v[e + i], v[e + j] = 1, -1
            roots["SU6", e, i, j] = tuple(v)
        for s in (1, -1):
            v = [0] * 16
            v[e + 6], v[e + 7] = 1, s
            roots["SU2", e, s] = tuple(v)
    ch = lambda p, v: F(dot(p, v), 6)   # noqa: E731
    bad = sum(1 for p in f for r in roots.values() if f[p] != f.get(tuple(x - int(ch(p, r) * 6) * y for x, y in zip(p, r)), 0))
    print("states without their mirror under the forces SU(6)^2 x SU(2)^4:", bad)
    for lab, v in roots.items():
        if lab[0] == "SU2":
            print("SU(2)", lab[1:], "doublets:", sum(n for p, n in f.items() if ch(p, v) == 1), " highest charge:", max(ch(p, v) for p in f))
    for e in (0, 8):
        w = (0,) * e + (1, 1, 1, 1, 1, -5) + (0,) * (10 - e)
        print("SU(6)", e, "cubic anomaly (must be 0):", sum(n * ch(p, w) ** 3 for p, n in f.items()))
    # whole charges v = (a; b): both halves in the even part of Z^8 (whole on O, V, S, C) and v.(V, V) whole
    tails = [(0, 0), (1, 0), (1, 1), (1, -1)]
    half = [u + t for u in product((0, 1), repeat=6) for t in tails if sum(u + t) % 2 == 0]
    X = np.array(list(f), dtype=np.int64)
    M = np.array(list(f.values()), dtype=np.int64)
    vs = np.array([a + tuple(s * x for x in b) for a in half for b in half for s in (1, -1) if any(a + b)], dtype=np.int64)
    vs = vs[(vs @ np.array(V8 + V8)) % 6 == 0]
    Q = X @ vs.T
    assert (Q % 6 == 0).all()
    Q //= 6
    s1, s3, v2 = M @ Q, M @ Q**3, (vs**2).sum(1)
    print("whole charges tried:", len(vs), " sum Q not a multiple of 12:", int((s1 % 12 != 0).sum()), " sum Q^3 != 3 v^2 N:", int((4 * s3 != v2 * s1).sum()))
    Ns = Counter((abs(s1) // 12).tolist())
    print("|N| found:", dict(sorted(Ns.items())), " gcd:", gcd(*Ns))
    for e in (0, 8):
        t = (0,) * e + (1,) * 6 + (0,) * (10 - e)
        idx = {str(lab): str(sum(n * ch(p, t) * ch(p, v) ** 2 for p, n in f.items()) / 2) for lab, v in roots.items() if lab[0] == "SU2" or lab[2:] == (0, 1)}
        print("U(1) of block", e, ": sum Q =", sum(n * ch(p, t) for p, n in f.items()), " sum Q x index per force:", idx)
    tors = (3, 10, 13, 20, 27, 30, 37, 40)
    print("D up to 26 with a part of three in TMF^(22+D):", [D for D in range(27) if (-22 - D) % 72 in tors])


if __name__ == "__main__":
    main()
