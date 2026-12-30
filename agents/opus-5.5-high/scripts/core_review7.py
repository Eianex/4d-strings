"""Exact checks for core-review7: parity of the threes, weighted count of classes, D = 8 sums."""

from fractions import Fraction as F
from math import isqrt

import sympy as sp


def cartan(kind: str, n: int) -> sp.Matrix:
    m = 2 * sp.eye(n)
    edges = [(i, i + 1) for i in range(n - 1)]
    if kind == "D":
        edges[-1] = (n - 3, n - 1)
    if kind == "E":
        edges = [(i, i + 1) for i in range(n - 2)] + [(2, n - 1)]
    for i, j in edges:
        m[i, j] = m[j, i] = -1
    return m


def reflections(c: sp.Matrix, nodes) -> sp.Matrix:
    """Product of simple reflections, acting on root coordinates."""
    n = c.rows
    g = sp.eye(n)
    for i in nodes:
        s = sp.eye(n)
        for j in range(n):
            s[i, j] -= c[i, j]
        g = g * s
    return g


def v3(n: int) -> int:
    k = 0
    while n % 3 == 0:
        n, k = n // 3, k + 1
    return k


def planes(g: sp.Matrix) -> dict[int, int]:
    """Number of real directions for each order of angle."""
    x = sp.symbols("x")
    out = {}
    for f, e in sp.factor_list(g.charpoly(x).as_expr())[1]:
        order = next(m for m in range(1, 100) if sp.expand(sp.cyclotomic_poly(m, x) - f) == 0)
        out[order] = out.get(order, 0) + e * sp.degree(f, x)
    return out


def lattice_cases():
    a2, d4, d6, e6 = cartan("A", 2), cartan("D", 4), cartan("D", 6), cartan("E", 6)
    a5a1 = sp.diag(cartan("A", 5), cartan("A", 1))
    d4a2 = sp.diag(d4, a2)
    cox = reflections(e6, range(6))
    # D6 as integer vectors: minus the product of two three-cycles
    simple = sp.zeros(6, 6)
    for i in range(5):
        simple[i, i], simple[i, i + 1] = 1, -1
    simple[5, 4] = simple[5, 5] = 1
    perm = sp.zeros(6, 6)
    for i, j in enumerate((1, 2, 0, 4, 5, 3)):
        perm[i, j] = -1
    turn = (simple * perm * simple.inv()).T
    return [
        ("A2^3", sp.diag(a2, a2, a2), reflections(sp.diag(a2, a2, a2), range(6))),
        ("E6 third", e6, cox**4),
        ("E6 (1,4,5)/12", e6, cox),
        ("E6 (1,1,2)/6", e6, cox**2),
        ("A5+A1", a5a1, reflections(a5a1, range(6))),
        ("D4+A2", d4a2, reflections(d4a2, range(6))),
        ("A2^2 two planes", sp.diag(a2, a2), reflections(sp.diag(a2, a2), range(4))),
        ("D6 (1,1,3)/6", d6, turn),
    ]


def classes(a: int, fixed: int) -> tuple[int, int]:
    """Number of classes and sum of d^2 after a sign that keeps `fixed` of `a` classes."""
    number = (a + fixed) // 2 + 3 * fixed
    weight = 2 * fixed + 4 * (a - fixed) // 2 + 2 * fixed * (a // fixed)
    assert weight == 4 * a
    return number, weight


def three_square(n: int) -> bool:
    return n % 3 == 0 and isqrt(n // 3) ** 2 == n // 3


def anomaly():
    """Degree five of the index in D = 8, from Chern roots."""
    c1, c2, w, p1, a, b = sp.symbols("c1 c2 w p1 a b")
    col = [c1, c2, -c1 - c2]

    def part(roots):
        s = sum(sp.expand(r) ** 5 / 120 - p1 * sp.expand(r) ** 3 / 144 for r in roots)
        return sp.expand(s)

    doublet = part([r + s * w for r in col for s in (1, -1)])
    anti = part([-r for r in col])
    c2t, c3t = (sum(r**k for r in col) for k in (2, 3))
    want = c3t / 6 * ((2 * a - b) * (c2t - p1) / 24 + a * w**2)
    return sp.expand(a * doublet + b * anti - want)


def main() -> None:
    for name, c, g in lattice_cases():
        n = c.rows
        assert g.T * c * g == c
        q = (g - sp.eye(n)) * c.inv()
        trivial = all(x.is_integer for x in q)
        p = planes(g)
        pure = sum(d for m, d in p.items() if m > 1 and 3 ** v3(m) == m) // 2
        det = int(c.det())
        assert trivial and 1 not in p and v3(det) % 2 == pure % 2
        print(f"{name:18} orders {p} det {det:3} v3 {v3(det)} pure planes {pure}")
    for a, fixed in ((3, 1), (243, 27)):
        n, w = classes(a, fixed)
        ok = three_square(n), three_square(w)
        print(f"A {a} fixed {fixed}: classes {n} (3 x square: {ok[0]}), weight {w} ({ok[1]})")
    print("half turn, left minus right:", F(4, 16) + F(2, 8) - F(1, 2), " third, left:", F(6, 18))
    print("D = 8 sum minus formula:", anomaly())
    for a, b in ((1, 0), (1, 1), (1, 2), (3, 6), (1, 3), (1, -10)):
        t = 2 * a - b
        print(f"a {a} b {b}: k2/k3 =", F(12 * a, t) if t else "no payer")


if __name__ == "__main__":
    main()
