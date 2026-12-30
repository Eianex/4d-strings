"""core-sameturn: is the 1/6 of the quark charge the 1/6 of the inner turn?

Exact rational arithmetic only. c = (colour centre, weak sign) as a left shift,
J = c + Y the full phase z, Theta the inner turn. Builds no string and scans none.
Run: python core_sameturn.py > ../data/core_sameturn.txt
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm

import sympy as sp

TURNS = {  # the nine cyclic turns with one supercharge and no still plane (literature)
    "Z3": ((1, 1, -2), 3), "Z4": ((1, 1, -2), 4), "Z6-I": ((1, 1, -2), 6),
    "Z6-II": ((1, 2, -3), 6), "Z7": ((1, 2, -3), 7), "Z8-I": ((1, 2, -3), 8),
    "Z8-II": ((1, 3, -4), 8), "Z12-I": ((1, 4, -5), 12), "Z12-II": ((1, 5, -6), 12),
}
C = tuple(F(x, 6) for x in (2, 2, -4, 3, -3, 0, 0, 0))  # colour e1..e3, weak e4, e5
Y = tuple(F(x, 6) for x in (-2, -2, -2, 3, 3, 0, 0, 0))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def even(x):
    return F(x).denominator == 1 and F(x) % 2 == 0


def e8_roots():
    out = []
    for i, j in combinations(range(8), 2):
        for a, b in product((1, -1), repeat=2):
            v = [F(0)] * 8
            v[i], v[j] = F(a), F(b)
            out.append(tuple(v))
    for s in product((1, -1), repeat=8):
        if s.count(-1) % 2 == 0:
            out.append(tuple(F(x, 2) for x in s))
    return out


def rep(r):
    """(colour triality, weak parity) of a root that is not a colour or weak current."""
    return int(3 * dot(r, C[:3] + (0,) * 5) % 3), int(2 * dot(r, (0,) * 3 + C[3:5] + (0,) * 3) % 2)


def closing(roots):
    print("1. LEVEL MATCHING, geometric turn: N (V^2 - v^2) must be even")
    print(f"   c^2 = {dot(C, C)}, Y^2 = {dot(Y, Y)}, J^2 = {dot(add(C, Y), add(C, Y))}")
    assert add(C, Y) in roots
    print("   c alone, no turn: 6 c^2 =", 6 * dot(C, C), "(odd: does not close)")
    good = []
    for name, (w, m) in TURNS.items():
        n = lcm(6, m)
        v2 = F(sum(x * x for x in w), m * m)
        val = n * (dot(C, C) - v2)
        assert even(val) == even(n * (dot(Y, Y) - v2))  # same element, two writings
        # smallest shift W = u/n of the other E8 that repairs it; u in E8, any even norm
        norm = next((u for u in range(0, 2 * n * n, 2) if even(val + F(u, n))), None)
        good += [name] if even(val) else []
        line = f"   {name:7s} N={n:2d} value={str(val):7s} closes={even(val)!s:5s}"
        print(line, f"least |N W|^2={norm}")
    assert good == ["Z6-I"]
    print("   with one still plane (1,-1,0)/m:", end=" ")
    print({m: even(lcm(6, m) * (dot(C, C) - F(2, m * m))) for m in (2, 3, 4, 6)})
    print("   levels (k3, k2): 6 c^2 - 1 = 4 k3 + 3 k2 - 1, sector-one loose charge c^2 mod 1")
    for k3, k2 in product(range(1, 7), repeat=2):
        closes, whole = even(4 * k3 + 3 * k2 - 1), F(4 * k3 + 3 * k2, 6).denominator == 1
        assert not (closes and whole)
        if k3 == k2 or (k3, k2) in ((3, 1), (3, 2)):
            rest = F(4 * k3 + 3 * k2, 6) % 1
            print(f"   ({k3},{k2}) closes with turn={closes!s:5s} c^2 mod 1={rest}")


def full_phase():
    print("2. THE LEAD: full phase J = c + Y as partner of (1,1,-2)/6, levels one")
    for k in (F(2, 3), F(1), F(4, 3), F(5, 3), F(2), F(7, 3), F(8, 3), F(17, 3)):
        j2 = F(7, 6) + k / 2
        val = 6 * j2 - 1
        print(f"   k_Y={str(k):5s} h={str(j2 / 2):6s} 6(J^2-v^2)={str(val):5s} allowed={even(val)}")
    print("   whole charges: J^2 = 2 N, value 12 N - 1, always odd")
    print("   only colour, weak and Y phases: V = m c (mod J)")
    for m in range(6):
        print(f"   m={m} closes={even(7 * m * m - 1)!s:5s} loose charge per turn={F(7 * m, 6) % 1}")
        assert not (even(7 * m * m - 1) and F(7 * m, 6).denominator == 1)


def literal(roots):
    print("3. LITERAL LINK in one E8: phase of c, and which plane pays it")
    turn = {F(1, 6): "1 or 2", F(4, 6): "3"}
    table = Counter()
    for r in roots:
        table[(dot(r, C) % 1, rep(r))] += 1
    for (ph, (t, s)), n in sorted(table.items()):
        plane = turn.get(-ph % 1, "-")
        print(f"   phase {str(ph):4s} triality {t} weak {s}: {n:3d} roots, plane {plane}")
    q = Counter(dot(r, Y) for r in roots if rep(r) == (1, 1))
    print("   hypercharges of (3,2):", {str(k): v // 6 for k, v in q.items()})
    small = {tuple([F(0)] * 8)} | set(roots)
    small |= {add(a, b) for a in roots for b in roots if dot(a, b) == 0}
    assert len(small) == 1 + 240 + 2160
    for k in range(1, 6):
        kv = tuple(k * x for x in Y)
        norms, loose = Counter(), set()
        for u in small:
            p = add(u, tuple(-x for x in kv))
            loose.add(dot(p, add(C, Y)) % 1)
            if dot(p, p) <= F(3, 2):
                norms[dot(p, p) / 2] += 1
        assert loose == {F(k, 6)}
        if k == 1:
            low = {str(a): b for a, b in sorted(norms.items())}
            print("   sector 1 needs p^2/2 + N = 3/4; states by p^2/2:", low)
        print(f"   sector {k}: loose charge mod 1 = {loose.pop()}")


def order_eight(roots):
    print("4. ORDER EIGHT control: SU(5) x SU(3) x SU(2) x U(1), Q with Y = 1/6")
    # colour nodes + weak node kept, phases 1/8 on the two deleted nodes of the affine diagram
    h = tuple(F(100**i) for i in range(7, -1, -1))
    pos = [r for r in roots if dot(r, h) > 0]
    simple = [r for r in pos if not any(add(r, tuple(-x for x in s)) in pos for s in pos)]
    top = max(pos, key=lambda r: dot(r, h))
    nodes = simple + [tuple(-x for x in top)]
    marks = [1 if i == 8 else None for i in range(9)]
    basis = sp.Matrix([[sp.Rational(x) for x in s] for s in simple])
    sol = basis.T.LUsolve(sp.Matrix([sp.Rational(x) for x in top]))
    marks[:8] = [int(x) for x in sol]
    chain = [8]
    while len(chain) < 6:
        last = nodes[chain[-1]]
        chain += [j for j in range(9) if j not in chain and dot(last, nodes[j]) == -1]
    assert [marks[i] for i in chain] == [1, 2, 3, 4, 5, 6]
    rhs = sp.Matrix([sp.Rational(1, 8) if i in (chain[2], chain[4]) else 0 for i in range(8)])
    v = tuple(F(int(x.p), int(x.q)) for x in basis.LUsolve(rhs))
    a1, a2, w = nodes[chain[0]], nodes[chain[1]], nodes[chain[3]]
    kept = [r for r in roots if dot(r, v).denominator == 1]
    eighth = all((8 * dot(r, v)).denominator == 1 for r in roots)
    print("   kept roots:", len(kept), "= 20 + 6 + 2; order 8:", eighth)
    cc = tuple((a + 2 * b) / 3 + c / 2 for a, b, c in zip(a1, a2, w, strict=True))
    seen = Counter()
    for j in roots:  # J = c + Y is a root; Y neutral under colour and weak
        y = add(j, tuple(-x for x in cc))
        if any(dot(y, x) != 0 for x in (a1, a2, w)):
            continue
        for r in roots:
            if dot(r, a1) == 1 and dot(r, a2) == 0 and dot(r, w) == 1 and dot(r, y) == F(1, 6):
                seen[(dot(r, v) % 1, dot(r, cc) % 1)] += 1
    for (g, c), n in sorted(seen.items()):
        print(f"   Q with Y=1/6: phase of g {g}, phase of c {c}, {n} choices of (Y, Q)")
    assert all(g * 8 % 8 in (1, 2, 3, 5, 6, 7) for g, _ in seen) and seen


def m1_doublet():
    print("5. M1, operation A: phases of the lepton-like doublet, Y = -1/2 (R8395)")
    for a in (F(1, 3), F(5, 6)):
        print(f"   A={a} against c=1/2; A^2={2 * a % 1} against c^2=0")
        assert a != F(1, 2) and 2 * a % 1 != 0


def writings():
    print("6. ONE STRING, THREE WRITINGS (right turn only, c in both E8; R11003)")
    for w, m in (((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 4, 5), 12)):
        t = [F(x, m) for x in w]
        vac = -F(1, 2) + sum(t) / 2
        first = f"first fermion {F(1, 2) - max(t)}, first boson {min(t)}"
        print(f"   {w}/{m}: right vacuum {vac}, {first}; left vacuum -1/6, c on Q 5/6")


if __name__ == "__main__":
    R = e8_roots()
    closing(R)
    full_phase()
    literal(R)
    order_eight(R)
    m1_doublet()
    writings()
