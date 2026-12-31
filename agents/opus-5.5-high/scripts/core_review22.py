# ruff: noqa: E501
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
    return -a[0] * b[0] + sum(x * y for x, y in zip(a[1:], b[1:], strict=False))


def low(a):
    return [-a[0]] + a[1:]


def kinematics():
    k = [vec() for _ in range(4)]
    k.append([-sum(c) for c in zip(*k, strict=False)])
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
    p = [a + b for a, b in zip(k[3], k[4], strict=False)]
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

    def tr(r):
        return sum(z**r for z in c)

    dbl = sp.expand(sum((z + s * w) ** 5 for z in c for s in (1, -1)))
    trp = sp.expand(sum(z**5 for z in c))
    print("   (3,1): tr C^5 - 5/6 trC2 trC3 =", sp.expand(trp - Fr(5, 6) * tr(2) * tr(3)))
    print(
        "   (3,2) - 2(3,1):",
        sp.factor((dbl - 2 * trp) / 120),
        " / (trC3 trW2) =",
        sp.simplify((dbl - 2 * trp) / 120 / (tr(3) * 2 * w**2)),
    )


# ---- who can pay: three-point amplitudes, exact, split signature so that real null momenta exist ----
def ip(a, b):
    return sum(a[i] * b[(i + 4) % 8] for i in range(8))


def anti():
    m = [[0] * 4 for _ in range(4)]
    for i, j in itertools.combinations(range(4), 2):
        m[i][j] = random.randint(-4, 4)
        m[j][i] = -m[i][j]
    return m


def lift(x, m):
    return list(x) + [sum(m[i][j] * x[j] for j in range(4)) for i in range(4)]


def rnd(n):
    return [random.randint(-4, 4) for _ in range(n)]


def through(k, m):
    """Another maximal null space that contains k = lift(x, m)."""
    x = k[:4]
    q = [rnd(4) for _ in range(2)]
    n = sum(c * c for c in x)
    a, b = (
        [
            n * u - sum(s * t for s, t in zip(r, x, strict=False)) * w
            for u, w in zip(r, x, strict=False)
        ]
        for r in q
    )
    return [[m[i][j] + a[i] * b[j] - a[j] * b[i] for j in range(4)] for i in range(4)]


def three():
    """k1 + k2 + p = 0, all null and orthogonal; transverse e1, e2; null vectors orthogonal to p."""
    m = anti()
    k1, k2 = lift(rnd(4), m), lift(rnd(4), m)
    p = [-a - b for a, b in zip(k1, k2, strict=False)]
    return m, k1, k2, p


def transverse(k):
    r, q = rnd(8), rnd(8)
    return [Fr(a) * ip(q, k) - Fr(b) * ip(r, k) for a, b in zip(r, q, strict=False)]


def slot(word, val, boxes):
    """Antisymmetrise the vectors of X inside each column of `boxes`; word = what fills each box."""
    total = Fr(0)
    cols = {}
    for n, c in enumerate(boxes):
        cols.setdefault(c, []).append(n)
    for perms in itertools.product(*(itertools.permutations(c) for c in cols.values())):
        t, sign = Fr(1), 1
        for c, q in zip(cols.values(), perms, strict=False):
            sign *= (-1) ** sum(q[i] > q[j] for i in range(len(q)) for j in range(i + 1, len(q)))
            for a, b in zip(c, q, strict=False):
                t *= ip(word[a], val[b])
        total += sign * t
    return total


def two_gluon(shape, deg):
    """Gauge-invariant (gluon, gluon, X): X = Young shape given by its columns, `deg` momenta."""
    boxes = [c for c, h in enumerate(shape) for _ in range(h)]
    n = len(boxes)
    words = [w for w in itertools.product("abk", repeat=n) if w.count("a") < 2 and w.count("b") < 2]
    terms = []
    for w in words:
        rest = [x for x in "ab" if x not in w]
        if w.count("k") + len(rest) == deg:
            terms.append((w, "k"))
        if len(rest) == 2 and w.count("k") == deg:
            terms.append((w, "ab"))

    def value(term, k1, k2, a, b, x):
        w, mode = term
        out = slot([{"a": a, "b": b, "k": k1}[c] for c in w], x, boxes)
        if mode == "ab":
            return out * ip(a, b)
        if "a" not in w:
            out *= ip(a, k2)
        if "b" not in w:
            out *= ip(b, k1)
        return out

    def field(p, m, gauge):
        s = through(p, m)
        v = [lift(rnd(4), s) for _ in range(max(shape))]
        if gauge:
            v[random.randrange(len(v))] = p
        # highest-weight choice: the same vectors run down every column
        return [v[i] for h in shape for i in range(h)]

    if not terms:
        return 0, 0
    gen, rows = [], []
    for _ in range(3 * len(terms) + 6):
        m, k1, k2, p = three()
        a, b = transverse(k1), transverse(k2)
        x, xg = field(p, m, False), field(p, m, True)
        gen.append([value(t, k1, k2, a, b, x) for t in terms])
        rows.append([value(t, k1, k2, k1, b, x) for t in terms])
        rows.append([value(t, k1, k2, a, k2, x) for t in terms])
        rows.append([value(t, k1, k2, a, b, xg) for t in terms])
    full, bad = sp.Matrix(gen).rank(), sp.Matrix(rows).rank()
    return full, full - bad


def inner(v, form):
    return [((-1) ** n * ip(v, u), form[:n] + form[n + 1 :]) for n, u in enumerate(form)]


def gram(f, g):
    return sp.Matrix([[ip(a, b) for b in g] for a in f]).det() if f else 1


def charged(h):
    """(gluon, X, Xbar) with one momentum, X an antisymmetric field with h indices."""

    def values(k, e, p1, f, g):
        s2 = sum(c * d * gram(u, w) for c, u in inner(e, f) for d, w in inner(k, g))
        s3 = sum(c * d * gram(u, w) for c, u in inner(k, f) for d, w in inner(e, g))
        out = [ip(e, p1) * gram(f, g), s2, s3]
        if h == 3:
            out.append(det(f + g + [e, k]))
        return out

    def form(p, m, gauge):
        s = through(p, m)
        v = [lift(rnd(4), s) for _ in range(h)]
        return [p] + v[1:] if gauge else v

    gen, rows = [], []
    for _ in range(12):
        m, p1, p2, k = three()
        e = transverse(k)
        f, g = form(p1, m, False), form(p2, m, False)
        gen.append(values(k, e, p1, f, g))
        rows.append(values(k, k, p1, f, g))
        rows.append(values(k, e, p1, form(p1, m, True), g))
        rows.append(values(k, e, p1, f, form(p2, m, True)))
    full = sp.Matrix(gen).rank()
    return full, full - sp.Matrix(rows).rank()


def omega35():
    """omega3{4,5} ^ omega5{1,2,3}: change per leg, in units of eps(F of the others)."""
    k, e = kinematics()

    def val(e):
        t = 0
        for a, b in ((3, 4), (4, 3)):
            for x, y, z in itertools.permutations(range(3)):
                t += det([e[a], k[b], e[b], e[x], k[y], e[y], k[z], e[z]])
        return t

    out = []
    for i in range(5):
        f = list(e)
        f[i] = k[i]
        out.append(sp.Rational(val(f), unit(k, e, i)))
    return out


def second():
    v = omega35()
    print("5. omega3{45} ^ omega5{123}: change per leg", v, "sum", sum(v))
    print("6. (gluon, gluon, X), exact: [independent terms, gauge-invariant ones]")
    for name, shape, degs in (
        ("two-form", (2,), (0, 2)),
        ("three-form", (3,), (1,)),
        ("hook (2,1)", (2, 1), (1, 3)),
        ("(2,1,1)", (3, 1), (2,)),
    ):
        for d in degs:
            print(f"   {name}, {d} momenta:", list(two_gluon(shape, d)))
    print("7. (gluon, X, Xbar) with one momentum, the coupling that a charge needs:")
    for h in (1, 2, 3):
        print(f"   X with {h} antisymmetric indices:", list(charged(h)))


if __name__ == "__main__":
    main()
    second()
