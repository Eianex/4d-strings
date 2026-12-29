# ruff: noqa: E501, E741
r"""The energy balance on the RIGHT side of the string  (report core-right.md)

Right block with g^b in time in the class of g^a (light cone, four planes with angles t = (0, t1, t2, t3), spinor angles s):
    sum over spin structures = prod_i theta1(s_i) / [eta^12 x bosons]  (Riemann), so per plane
    boson turned by x:  -1/12 + x(1 - x)/2      fermion turned by x:  +1/12 - x(1 - x)/2,   x = fractional part of a t_i or a s_i.
E_a = start of the class a.  Ways of the class a (pairs of primitive order, over phi(N)): w_a.
    no s_i whole:  sum_a w_a E_a = -(D - 2) psi(N)/24, and the block has no zero;  f of the s_i whole: -(D - 2 - 2 f) psi(N)/24 after taking out the zero modes.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_right.py [identity|table|cusps|scan|groups|line|writing|both]
"""
import itertools
import math
import sys
from fractions import Fraction as Q

import core_tension as T
import numpy as np


def psi(n):
    return sum(1 for a in range(n) for b in range(n) if math.gcd(math.gcd(a, b), n) == 1) // phi(n)


def phi(n):
    return sum(math.gcd(k, n) == 1 for k in range(n)) if n > 1 else 1


def ways(n, a):
    return Q(sum(math.gcd(math.gcd(a, b), n) == 1 for b in range(n)), phi(n))


def bos(x):
    x = x % 1
    return -Q(1, 12) + x * (1 - x) / 2


def spinor(v, n):
    """the four phases of the right spinor kept by the superstring, as fractions of a turn"""
    return [Q(a * v[0] + b * v[1] + a * b * v[2], 2 * n) for a in (1, -1) for b in (1, -1)]


def order(v, n):
    """order of the operation on vectors and on the spinor kept"""
    return math.lcm(*[Q(x, n).denominator for x in v], *[x.denominator for x in spinor(v, n)])


def right(v, n):
    t, s = [Q(0), *(Q(x, n) for x in v)], spinor(v, n)
    return [sum(bos(a * x) for x in t) - sum(bos(a * x) for x in s) for a in range(n)]


def split(n, e):
    d = sum(ways(n, a) * max(Q(0), -e[a]) for a in range(n))
    u = sum(ways(n, a) * max(Q(0), e[a]) for a in range(n))
    return d, u


def bykind(n, e):
    """starts by gcd(a, N): {order of the class: (ways of the kind, starts)}"""
    out = {}
    for a in range(n):
        m = n // math.gcd(a, n)
        w, x = out.get(m, (0, []))
        out[m] = (w + ways(n, a), [*x, e[a]])
    return {m: (int(w), sorted(set(map(str, x)))) for m, (w, x) in sorted(out.items())}


def identity():
    """Riemann's identity for the right block, and its start, checked with the sums themselves"""
    t = np.array([.13 + .81j, -.31 + 1.2j, .4 + .75j], T.CD)
    worst = 0
    for v, n in (((2, 2, 2), 6), ((7, 1, 2), 6), ((2, 3, 3), 6), ((9, 3, 2), 8), ((10, 2, 4), 9), ((2, 2, 2), 4), ((4, 0, 2), 6)):
        for b in range(1, n):
            x = [T.LD(0), *(T.LD(b * y) / n for y in v)]
            s = [T.LD(int(y.numerator) * b) / int(y.denominator) for y in spinor(v, n)]
            vec = np.prod([T.theta(t, y, 0, 0) for y in x], 0) - np.prod([T.theta(t, y, 0, 1) for y in x], 0)
            spi = np.prod([T.theta(t, y, .5, 0) for y in x], 0) + np.prod([T.theta(t, y, .5, 1) for y in x], 0)
            alt = np.prod([T.theta(t, y, .5, 0) for y in x], 0) - np.prod([T.theta(t, y, .5, 1) for y in x], 0)
            g = np.prod([T.theta(t, y, .5, 1) for y in s], 0)
            r = [np.abs((vec - z) / 2 - k * g).max() for z in (spi, alt) for k in (1, -1)]
            worst = max(worst, min(r))
    print("Riemann, vectors - spinors = product of four theta1(s_i), worst error", float(worst))
    bad = 0
    for n in range(1, 25):
        for v in itertools.product(range(2 * n), range(n), range(n)):
            if v[1] > v[2] or sum(v) % 2 or order(v, n) != n:
                continue
            e = right(v, n)
            f = sum(x.denominator == 1 for x in spinor(v, n))
            d = 2 + 2 * sum(x % n == 0 for x in v)
            bad += sum(ways(n, a) * e[a] for a in range(n)) != -Q((d - 2 * f) * psi(n), 24)
            if f:
                bad += min(e) != 0 or max(e) != 0
    print("orders 1..24, every turn: failures of sum w E = -(D - 2 - 2 f) psi/24, and of 'with a supercharge every class starts at 0':", bad)


NAMED = [("SO(16) x SO(16), D = 10", (2, 0, 0), 2), ("M50 and second left side", (2, 2, 2), 6), ("M52, (7,1,2)/6", (7, 1, 2), 6),
         ("(2,3,3)/6", (2, 3, 3), 6), ("(8,3,3)/6", (8, 3, 3), 6), ("order 8, (9,3,2)/8", (9, 3, 2), 8), ("order 9, (10,2,4)/9", (10, 2, 4), 9), ("order 4, (2,2,2)/4", (2, 2, 2), 4),
         ("exp(2 pi i Y), M30, M51, (1,1,-2)/6", (1, 1, -2), 6)]


def left(name):
    n, turn, a, b, _, _ = T.CASE[name]
    cl = {c[0]: c[2] for c in T.classes(n)}
    return [T.floor_left(n, turn, k) + cl[a][k] + cl[b][k] for k in range(n)]


def show(tag, n, d, e):
    a, u = split(n, e)
    print(f"  {tag}: {{order of class: (ways, starts)}} {bykind(n, e)}  depth {a}, raised {u}, (D - 2) psi/24 = {Q((d - 2) * psi(n), 24)}, zeros {a - u - Q((d - 2) * psi(n), 24)}")


def table():
    for name, v, n in NAMED:
        assert order(v, n) == n, (name, order(v, n))
        e = right(v, n)
        d = 4 + 2 * sum(x % n == 0 for x in v)
        print(name, " spinor", [str(x % 1) for x in spinor(v, n)])
        show("right", n, d, e)
    print("left sides")
    for k in T.CASE:
        show(k, T.CASE[k][0], 4, left(k))


def cusps():
    """starts from the angles against the leading powers of the closed forms of core_tension, class by class"""
    for name, (n, v, _, _, le, ri) in T.CASE.items():
        e, l = right(v, n), left(name)
        lead = [[sum(Q(math.gcd(a or n, d)**2 * x, 24 * d) for d, x in r.items()) for a in range(n)] for r in (le, ri)]
        print(f"  {name}: right equal {e == lead[1]}, left equal {l == lead[0]}", "" if l == lead[0] else [(str(x), str(y)) for x, y in zip(l, lead[0], strict=True)])


def group(name, gens, orders):
    """several commuting operations: the pairs that generate the whole group"""
    els = list(itertools.product(*[range(o) for o in orders]))

    def start(x):
        t = [sum((g[i] * k for g, k in zip(gens, x, strict=True)), Q(0)) for i in range(3)]
        return sum(bos(y) for y in [Q(0), *t]) - sum(bos((a * t[0] + b * t[1] + a * b * t[2]) / 2) for a in (1, -1) for b in (1, -1))

    def full(x, y):
        m = math.lcm(*orders)
        return len({tuple((i * a + j * b) % o for a, b, o in zip(x, y, orders, strict=True)) for i in range(m) for j in range(m)}) == len(els)
    w = {x: sum(full(x, y) for y in els) for x in els}
    tot, s = sum(w.values()), sum(w[x] * start(x) for x in els)
    print(f"  {name}: below zero {[(x, w[x], str(start(x))) for x in els if start(x) < 0]}, raised {any(start(x) > 0 for x in els)}, pairs {tot}, D - 2 = {-24 * s / tot}")


def groups():
    print("the sign as one operation, a supersymmetric turn as another: element, pairs, start")
    sg, z = (Q(1), Q(0), Q(0)), Q(0)
    group("sign", [sg], [2])
    for name, g, n in (("half turn of two planes", (z, Q(1, 2), -Q(1, 2)), 2), ("(0,1,1)/3", (z, Q(1, 3), -Q(1, 3)), 3), ("(1,1,1)/3", (Q(1, 3), Q(1, 3), -Q(2, 3)), 3),
                       ("(1,1,2)/4", (Q(1, 4), Q(1, 4), -Q(1, 2)), 4), ("(1,1,2)/6", (Q(1, 6), Q(1, 6), -Q(1, 3)), 6), ("(1,2,4)/7", (Q(1, 7), Q(2, 7), -Q(3, 7)), 7)):
        group("sign, " + name, [sg, g], [2, n])


def writing():
    """the turn (1,2,4)/9 with the sign, the other writing of M50 in core-one"""
    for v in ((2, 4, 8), (20, 4, 8)):
        n = order(v, 18)
        w = tuple(x * n // 18 for x in v)
        show(f"{w}/{n}", n, 4, right(w, n))


def whole(v, n):
    """does an integer matrix of size 6 with these angles exist? (necessary for a lattice turned alike on both sides or on one)"""
    p = np.array([1.])
    for x in v:
        p = np.convolve(p, [1, -2 * np.cos(2 * np.pi * x / n), 1])
    return np.abs(p - np.round(p)).max() < 1e-9


def scan(top=24):
    """no supercharge, one plane of space or more, a crystallographic turn: where is the right side below zero?"""
    seen = {}
    for n in range(2, top + 1):
        for v in itertools.product(range(2 * n), range(n), range(n)):
            if v[1] > v[2] or sum(v) % 2 or order(v, n) != n or not whole(v, n):
                continue
            s = spinor(v, n)
            if any(x.denominator == 1 for x in s):
                continue
            e = right(v, n)
            key = (n, tuple(sorted(min(Q(x, n) % 1, -Q(x, n) % 1) for x in v)), tuple(map(str, e)))
            sign = n % 2 == 0 and all(x % 2 == 0 for x in v)
            seen.setdefault(key, (v, sign, e))
    print(f"orders 2..{top}: {len(seen)} different turns without supercharge; all have a class below zero on the right: {all(min(x[2]) < 0 for x in seen.values())}")
    one = {}
    for (n, t, _), (v, sign, e) in seen.items():
        d = 4 + 2 * sum(x == 0 for x in t)
        dep, up = split(n, e)
        assert dep - up == Q((d - 2) * psi(n), 24)
        kinds = [m for m, (_, x) in bykind(n, e).items() if any(y[0] == "-" for y in x)]
        one.setdefault((dep == 1, up == 0, sign), []).append((n, d, v, kinds, str(dep), str(up)))
    print("sign is a power of the operation and no other class is below zero:")
    for x in sorted(y for k, z in one.items() if k[2] for y in z):
        if x[3] == [2]:
            print("   ", x)
    print("one kind of class below zero, nothing raised:")
    for x in sorted(y for k, z in one.items() if k[1] for y in z):
        if len(x[3]) == 1:
            print("   ", x)


def line():
    """sign x third with j = 0..3 turned torus planes and K of the eight charge planes turned by a third as well; both sides"""
    print("j turned planes (D = 10 - 2 j), K: left (sign, third, both), right (sign, third, both)")
    for j in range(1, 4):
        for K in range(9):
            f3 = -1 + Q(j + K, 9)
            f6 = -1 + Q(8 - K, 8) + Q(5 * K, 72) + Q(j, 9)
            r = (Q(-1, 2), None if j == 1 else Q(0), -Q(1, 2) + Q(j, 6))
            ok = ((f6 - r[2]) * 6).denominator == 1 and (3 * f3).denominator == 1
            if ok:
                dep = 1 - 3 * f3 - 6 * f6
                print(f"  j {j} D {10 - 2 * j} K {K}: left 0, {f3}, {f6}; right -1/2, {r[1]}, {r[2]}; left sum {dep} = (D - 2)/2 = {4 - j}; both sides below zero in one class: {f6 < 0 and r[2] < 0}")


def both(n=6, v=(2, 2, 2)):
    """all level-matched pairs of shifts for one turn: left depth beyond the unturned one against raised classes and zeros"""
    cl = T.classes(n)
    r = right(v, n)
    fl = [T.floor_left(n, v, k) for k in range(n)]
    need = Q(sum(x * x for x in v), 2 * n * n)
    out = {}
    for i, a in enumerate(cl):
        for b in cl[i:]:
            lv = Q(int(a[1] @ a[1] + b[1] @ b[1]), 8 * n * n) - need
            if (n * lv).denominator != 1:
                continue
            e = [fl[k] + a[2][k] + b[2][k] for k in range(n)]
            tach = any(x < 0 and y < 0 for x, y in zip(e, r, strict=True))
            d, u = split(n, e)
            k = (tach, tuple(map(str, (e[m] for m in range(n) if 2 * m <= n))), str(d), str(u), str(d - u - Q(2 * psi(n), 24)))
            out[k] = out.get(k, 0) + 1
    print(f"turn {v}/{n}, right starts {[str(x) for x in r]}")
    print("  both sides below zero in a class | left starts of g^0, g, .. | left depth | raised | zeros | pairs")
    for k, m in sorted(out.items()):
        print("  ", k, m)


if __name__ == "__main__":
    f = sys.argv[1] if len(sys.argv) > 1 else "all"
    if f == "all":
        for g in (identity, table, cusps, scan, groups, line, writing):
            print("==", g.__name__, flush=True)
            g()
        for v in ((2, 2, 2), (7, 1, 2), (2, 3, 3)):
            print("== both")
            both(6, v)
    else:
        globals()[f](*[eval(x) for x in sys.argv[2:]])
