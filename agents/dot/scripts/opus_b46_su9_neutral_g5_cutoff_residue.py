"""Exact first jet of the 216-quartet norm and Arb enclosure of its bare Gram."""

from fractions import Fraction as F
from itertools import combinations, permutations
from random import Random


def z(a=0, b=0):
    return F(a), F(b)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[0], -a[1]


def sub(a, b):
    return add(a, neg(b))


def scale(a, k):
    return a[0] * k, a[1] * k


def conj(a):
    return a[0], -a[1]


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def sq(a):
    return a[0] ** 2 + a[1] ** 2


def div(a, b):
    return scale(mul(a, conj(b)), 1 / sq(b))


def pair_moments(u):
    v, w = F(0), z()
    for a, b in combinations(u, 2):
        wt = sq(sub(a, b))
        v += wt
        w = add(w, scale(add(a, b), wt))
    return v, w


def cross_jet(u, c, exterior):
    """Expand x/q=N/(D0+q D1+...) directly, including an infinity."""
    baseline, linear = F(0), z()
    count = 0
    for a, b in combinations(u, 2):
        for pair in combinations(exterior, 2):
            for x, y in (pair, pair[::-1]):
                if x is None:
                    n, d0, d1 = neg(sub(a, b)), sub(c, y), b
                elif y is None:
                    n, d0, d1 = sub(a, b), sub(c, x), a
                else:
                    n = mul(sub(a, b), sub(x, y))
                    cx, cy = sub(c, x), sub(c, y)
                    d0, d1 = mul(cx, cy), add(mul(a, cy), mul(b, cx))
                v = div(n, d0)
                v1 = neg(div(mul(v, d1), d0))
                baseline += sq(v)
                linear = add(linear, mul(v1, conj(v)))
                count += 1
    assert count == 216
    return baseline, linear


def exact_checks():
    rng = Random(690)

    def rv():
        return z(F(rng.randint(-51, 51), 8), F(rng.randint(-49, 49), 9))

    for k in range(24):
        c, t = rv(), rv()
        if t in (z(), z(1)):
            t = z(3, 5)
        u = (z(), z(1), t)
        exterior = tuple(v for v in set(rv() for _ in range(35)) if v != c)[:9]
        if k % 2:
            exterior = (*exterior[:-1], None)
        e = tuple(div(z(1), sub(c, v)) if v is not None else z() for v in exterior)
        S, A = pair_moments(u)
        E, B = pair_moments(e)
        baseline, linear = cross_jet(u, c, exterior)
        assert baseline == 2 * S * E and linear == neg(mul(A, B))
        kappa = scale(A, 1 / (2 * S))
        assert cross_jet(tuple(sub(v, kappa) for v in u), c, exterior) == (baseline, z())
        ss = [sub(u[j], u[i]) for i, j, _ in permutations(range(3))]
        ee = [sub(u[k], u[i]) for i, _, k in permutations(range(3))]
        assert sum(map(sq, ss)) == sum(map(sq, ee)) == 2 * S
        folded = z()
        for a, b in zip(ss, ee, strict=True):
            folded = add(folded, mul(a, conj(b)))
        assert folded == z(S)
    print("24 exact norm-jet, recentering and shape-Gram tests passed.")


def certified_gram(n=640):
    """Use a rectangular interval cover after r=R(theta)*y^3."""
    from flint import arb, ctx

    ctx.prec = 100
    n2 = n * n
    pi = arb.pi()
    total = arb(0)
    for k in range(n):
        x = arb(2 * k + 1, 1) / (2 * n)
        for upper in (False, True):
            if upper:
                # theta=pi/2-(pi/6)*x^3, cube-root endpoint regularized.
                a = pi * x**3 / 6
                cs = a.sin()
                # sinc(a) is positive, decreasing for 0<=a<=pi/6.
                # Handle the box at zero by its exact upper value.
                lo = pi * (arb(k + 1) / n) ** 3 / 6
                hi = pi * (arb(k) / n) ** 3 / 6
                lo = lo.sin() / lo
                hi = arb(1) if k == 0 else hi.sin() / hi
                sinc = lo.union(hi)
                rt = x * (pi * sinc / 3).root(3)
                angular = pi * x**2 / 2
            else:
                cs = (pi * x / 3).cos()
                rt = (1 / (2 * cs)).root(3)
                angular = pi / 3
            subtotal = arb(0)
            for j in range(n):
                y = arb(2 * j + 1, 1) / (2 * n)
                r = (y * rt) ** 3
                s2 = 1 + r**2 - 2 * r * cs
                # On the domain r<=s and 1<=r+s, hence s>=1/2.
                if s2.lower() < arb(1) / 4:
                    s2 = (arb(1) / 4).union(max(s2.upper(), arb(1) / 4))
                val = (1 + r**2 + s2).sqrt() / (s2 ** (arb(5) / 6))
                subtotal += val
            total += 6 * rt * angular * subtotal / n2
    print("rigorous J_rat on D:", total.lower().str(22), total.upper().str(22))
    assert total.lower() > 0
    if n >= 640:
        assert total.lower() > arb(1268) / 100 and total.upper() < arb(1280) / 100
    return total


if __name__ == "__main__":
    exact_checks()
    certified_gram()
