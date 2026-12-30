"""core-zero: how many parts the zero-energy balance asks for and gets (R12760-R12779).

Exact arithmetic only.  Run: python core_zero_parts.py   (a few seconds)
"""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path

import sympy as sp


def asked(d):
    """Parts asked in D = d; unit chosen so that the D = 4 dilaton gives 1.

    V = W_i W^i / 2 - (d - 1) / (2 (d - 2)) W^2 for L = R / 2 - kinetic - V
    (flat walls, hep-th/0312055 eq. for V with its d equal to d - 1 here).
    """
    return F(2 * (d - 1), d - 2)


def dilaton(d):
    """mass = exp(2 phi_d / (d - 2)) x string mass, metric 4 / (d - 2)."""
    return F(2, d - 2)


def sizes(powers):
    """String mass = product R_i^(-x_i), metric 1 for each ln R_i."""
    return 2 * sum(F(x) ** 2 for x in powers)


def table():
    print("1. PARTS BY DIMENSION (superstring, 10 - D inner directions)")
    print(" D  asked  dilaton  half-per-direction  missing  one circle + dilaton - asked")
    for d in range(9, 2, -1):
        give = sizes([F(1, 2)] * (10 - d))
        miss = asked(d) - give
        assert miss == F((d - 4) ** 2, 2 * (d - 2))
        circle = sizes([1]) + dilaton(d) - asked(d)
        assert circle == 0
        print(f"{d:2} {asked(d)!s:>6} {dilaton(d)!s:>8} {give!s:>12} {miss!s:>14} {circle!s:>10}")
    print(f"10 {asked(10)!s:>6} {dilaton(10)!s:>8} {0:>12} {asked(10)!s:>14}   no circle")
    print(" same, starting from C dimensions: integer D with missing = 0")
    for c in range(5, 27):
        ok = [d for d in range(3, c) if sizes([F(1, 2)] * (c - d)) == asked(d)]
        if ok:
            print("   C =", c, "D =", ok)
    print(" field with q legs spread evenly over all inner directions, dilaton apart:")
    for d in range(3, 10):
        for q in range(1, 11 - d):
            if sizes([F(q, 10 - d)] * (10 - d)) == asked(d):
                print("   D =", d, "q =", q)


def twists():
    """Supersymmetric crystallographic cyclic turns acting alike on both sides."""
    print("2. EQUAL TURNS ON BOTH SIDES, D = 4 (T sizes, U shapes, still planes of powers)")
    seen = {}
    for n in range(2, 31):
        for a in product(range(1, n), repeat=3):
            if sum(a) % n or gcd(gcd(a[0], a[1]), gcd(a[2], n)) != 1:
                continue
            ang = sorted([x % n for x in a] + [-x % n for x in a])
            # integral characteristic polynomial: all primitive roots equally often
            if any(
                sum(F(y, n) == F(k, m) for y in ang) != sum(F(y, n) == F(1, m) for y in ang)
                for m in range(2, n + 1)
                if n % m == 0
                for k in range(1, m)
                if gcd(k, m) == 1
            ):
                continue
            units = [k for k in range(1, n) if gcd(k, n) == 1]
            key = (n, min(tuple(sorted(k * x % n for x in a)) for k in units))
            seen[key] = a
    for n, a in sorted(seen):
        t = sum((x - y) % n == 0 for x in a for y in a)
        u = sum((x + y) % n == 0 for x in a for y in a)
        still = any(k * x % n == 0 for k in range(1, n) for x in a)
        print(f"   order {n:2} {a}: T {t}, U {u}, a power leaves a plane still: {still}")


def noscale():
    print("3. NINE SIZES: K = - ln det(T + T*), W constant")
    m = sp.Matrix(3, 3, sp.symbols("m0:9"))
    x = list(m)
    k = -sp.log(m.det())
    values = [2, sp.Rational(1, 3), 1, sp.Rational(1, 5), 3, 0, 1, sp.Rational(1, 2), 5]
    pt = dict(zip(x, values, strict=True))
    g = sp.Matrix([sp.diff(k, v) for v in x]).subs(pt)
    h = sp.hessian(k, x).subs(pt)
    print("   K_i K^ij K_j =", sp.simplify((g.T * h.inv() * g)[0]))


def sharing():
    print("4. DILATON SHARE p, PLANE SHARES p1 + p2 + p3 = 1 - p (gravitino mass^2 = 1)")
    p, a, b = sp.symbols("p a b", real=True)
    planes = (a, b, 1 - p - a - b)
    twisted = 1 - 3 * sum(sp.Rational(2, 3) * q for q in planes)
    mean = 2 - 6 * (p**2 + sum(q**2 for q in planes))
    print("   scalar at a fixed point:", sp.factor(sp.expand(twisted)))
    third = (1 - p) / 3
    equal = sp.factor(sp.expand(mean.subs({a: third, b: third})))
    print("   mean of breaking direction, equal planes:", equal)
    best = sp.solve([sp.diff(mean, a), sp.diff(mean, b)], [a, b], dict=True)
    print("   best plane shares:", best)
    half = third.subs(p, sp.Rational(1, 2))
    print("   scalar of plane i without turn, 1 - 3 p_i, at p = 1/2:", 1 - 3 * half)


def supertrace():
    print("5. Str M^2 = 2 Q m^2 when only the sizes break (dilaton part 0)")
    nu, nt = sp.symbols("n_untwisted n_twisted")
    q = (1 + 9 + nu + nt) - 1 - (2 * 9 + 1 * nu + 2 * nt)
    print("   Q =", sp.expand(q))


def mixing():
    print("6. ONE-LOOP MIXING: K = - ln(s + e ln t) - 3 ln t, dilaton equation D_S W = 0")
    s, t, e, w = sp.symbols("s t e w", positive=True)
    y = s + e * sp.log(t)
    k = -sp.log(y) - 3 * sp.log(t)
    v = (s, t)
    h = sp.hessian(k, v)
    grad = sp.Matrix([0, sp.diff(k, t)])  # D_S W = 0, W has no T
    yy = sp.symbols("Y", positive=True)
    parts = sp.simplify((grad.T * h.inv() * grad)[0].subs(s, yy - e * sp.log(t)))
    print("   parts from sizes:", sp.factor(parts))


def stored():
    """The 38 stored models of w-minus.md; gross = [U, conj U, T, conj T]."""
    print("7. STORED: third on both sides, two lines, three net families, k_Y = 5/3")
    path = Path(__file__).resolve().parent.parent / "data" / "wminus_types.json"
    count = Counter()
    for i, m in enumerate(json.loads(path.read_text())):
        gross = m["gross"]
        # three light copies are needed; with fewer than three unturned ones the
        # rest can only come from fixed points
        need = [k for k, (unturned, _, _, _) in gross.items() if unturned < 3]
        reach = m["break"]["left unbroken"] == 0
        count[("can reach our forces" if reach else "blocked", bool(need))] += 1
        if reach:
            print("  ", i, m["type"], " ".join(m["group"]), "| must sit at fixed points:", need)
    for (a, b), c in sorted(count.items()):
        print(f"   {a}: some light family member at a fixed point = {b}: {c}")


if __name__ == "__main__":
    table()
    twists()
    noscale()
    sharing()
    supertrace()
    mixing()
    stored()
