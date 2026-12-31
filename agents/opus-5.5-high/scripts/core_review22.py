"""core-review22: exact checks for the D = 8 pentagon (own derivation, tiny).

Forms are contracted with the 8-index epsilon, so every number is a determinant.
"""

import itertools
import random
from fractions import Fraction as Fr

import sympy as sp

random.seed(22)
D = 8


def det(rows):
    return sp.Matrix(rows).det(method="bareiss")


def vec():
    return [random.randint(-5, 5) for _ in range(D)]


def dot(a, b):
    return -a[0] * b[0] + sum(x * y for x, y in zip(a[1:], b[1:]))


def low(a):
    return [-a[0]] + a[1:]


def kinematics():
    k = [vec() for _ in range(4)]
    k.append([-sum(c) for c in zip(*k)])
    return k, [vec() for _ in range(5)]


def unit(k, e, i):
    """epsilon(k_j e_j, j != i), the only possible change under e_i -> k_i."""
    return det([v for j in range(5) if j != i for v in (k[j], e[j])])


# contact terms: eps(e1..e5, k_a, k_b, k_c), a < b < c among the first four momenta
TRIPLES = list(itertools.combinations(range(4), 3))


def contact(k, e, t):
    return det(list(e) + [k[a] for a in t])


def shifts(k, e):
    out = []
    for t in TRIPLES:
        row = []
        for i in range(5):
            f = list(e)
            f[i] = k[i]
            row.append(sp.Rational(contact(k, f, t), unit(k, e, i)))
        out.append(row)
    return sp.Matrix(out)


def contraction(p, forms):
    """i_p of a wedge of vectors: list of (coefficient, remaining vectors)."""
    return [((-1) ** n * dot(p, v), forms[:n] + forms[n + 1 :]) for n, v in enumerate(forms)]


def exchange(k, e):
    """Two-form between legs {4,5} (weak) and {1,2,3} (colour): omega3 ^ i_p X6 / p^2."""
    p = [a + b for a, b in zip(k[3], k[4])]
    x6 = [v for j in range(3) for v in (k[j], e[j])]
    w3 = [[e[3], k[4], e[4]], [e[4], k[3], e[3]]]
    s = sum(c * det(w + r) for w in w3 for c, r in contraction(p, x6))
    return sp.Rational(s, dot(p, p))


def main():
    k, e = kinematics()
    m = shifts(k, e)
    m2 = shifts(*kinematics())
    print("1. contact terms: change of each leg, in units of eps(others)")
    print("  ", m.tolist(), "same at a second random point:", m == m2)
    print("   rank", m.rank(), "sum over the five legs", [sum(m.row(r)) for r in range(m.rows)])
    a, b = sp.symbols("a b")
    sol = m.rowspace()
    v = sp.Matrix([[a, a, a, b, b]])
    n = sp.Matrix.vstack(*sol).nullspace()
    eq = [sp.expand((v * w)[0]) for w in n]
    print("   three colour legs alike (a), two weak alike (b): need", eq, "= 0")
    full = sp.Matrix.vstack(m, sp.Matrix([[1] * 5]))
    print("   can they undo one equal unit on each leg? ", full.rank() == m.rank())

    base = [exchange(k, e)]
    row = []
    for i in range(5):
        f = list(e)
        f[i] = k[i]
        row.append(exchange(k, f) / unit(k, e, i))
    print("2. two-form exchange: value", base[0], "changes", row, "sum", sum(row))

    x = sp.symbols("x", positive=True)
    loop = sp.integrate(x**3 / (x + 1) ** 5, (x, 0, sp.oo)) / sp.gamma(4)
    print("3. loop: int d^8l m^2/(l^2+m^2)^5 / pi^4 =", loop)

    print("4. traces over a multiplet, /5!")
    c1, c2, w = sp.symbols("c1 c2 w")
    c = [c1, c2, -c1 - c2]
    tr = lambda r: sum(z**r for z in c)
    dbl = sp.expand(sum((z + s * w) ** 5 for z in c for s in (1, -1)))
    trp = sp.expand(sum(z**5 for z in c))
    print("   (3,1): tr C^5 - 5/6 trC2 trC3 =", sp.expand(trp - Fr(5, 6) * tr(2) * tr(3)))
    print("   (3,2) - 2(3,1):", sp.factor((dbl - 2 * trp) / 120), " / (trC3 trW2) =",
          sp.simplify((dbl - 2 * trp) / 120 / (tr(3) * 2 * w**2)))


if __name__ == "__main__":
    main()
