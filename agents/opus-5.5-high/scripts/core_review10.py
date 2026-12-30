"""core-review10: exact checks of the bound D - 2 <= 24 / psi(N) and of its equality.

    1/pole count:  (D-2) psi(N)/24 = 1 - sum_{c|N, c<N} phi(gcd(c,N/c)) w_c E_c - Z
"""
from fractions import Fraction as F
from itertools import product
from math import gcd

W = 6  # orders kept in the q-series


def divs(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def phi(n):
    return sum(gcd(k, n) == 1 for k in range(1, n + 1))


def mu(n):
    return 1 if n == 1 else -sum(mu(d) for d in divs(n)[:-1])


def width(n, c):
    return n // (c * gcd(c, n // c))


def psi(n):
    return sum(phi(gcd(c, n // c)) * width(n, c) for c in divs(n))


def saturating(n):
    """Exponents r[m] of eta(m tau) with one pole, at the unturned class."""
    j = sum(gcd(gcd(a, b), n) == 1 for a in range(n) for b in range(n))
    return {n // d: F(-24 * n * mu(d), d * j) for d in divs(n) if mu(d)}


def eta_energy(r, c):
    return sum(F(gcd(c, m) ** 2, 24 * m) * e for m, e in r.items())


def series(r):
    """Coefficients of prod_m prod_k (1 - q^(m k))^r[m], rational exponents."""
    s = [F(1)] + [F(0)] * W
    log = [F(0)] * (W + 1)  # n * coefficient of log
    for m, e in r.items():
        for n in range(1, W + 1):
            if n % m == 0:
                log[n] -= e * m * sum(divs(n // m))
    for n in range(1, W + 1):
        s[n] = sum(log[k] * s[n - k] for k in range(1, n + 1)) / n
    return s


def e8():
    """Vectors of E8 with norm 2 and 4, doubled coordinates."""
    out = {1: [], 2: []}
    for vals in ((-4, -2, 0, 2, 4), (-3, -1, 1, 3)):
        layer = [((), 0)]
        for left in range(7, -1, -1):
            rest = left * (vals[1] % 2)
            grown = [(v + (x,), n + x * x) for v, n in layer for x in vals]
            layer = [(v, n) for v, n in grown if n + rest <= 16]
        for v, n in layer:
            if n in (8, 16) and sum(v) % 4 == 0:
                out[n // 8].append(v)
    return out


COS = {0: F(1), 1: F(1, 2), 2: F(-1, 2), 3: F(-1), 4: F(-1, 2), 5: F(1, 2)}
E8 = e8()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def theta(v):
    """1 + a q + b q^2 with phases exp(2 pi i p.v); v a tuple of sixths."""
    return [F(1)] + [sum(COS[dot(p, v) // 2 % 6] for p in E8[k]) for k in (1, 2)]


def least(v):
    """Half of the least norm of v + E8, v in sixths (cell vectors: norm 2, 4)."""
    v, size = tuple(v), sum(x * x for x in v)
    while True:
        best = min((size + 6 * dot(v, p) + 9 * dot(p, p), p) for k in E8 for p in E8[k])
        if best[0] >= size:
            return F(size, 72)
        size, v = best[0], tuple(a + 3 * b for a, b in zip(v, best[1], strict=True))


def mul(a, b):
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(3)]


def turned(theta_sixths):
    """Oscillators of a plane turned by t sixths: 1/prod(1-2cos q^n+q^2n), to q^2."""
    x = 2 * COS[theta_sixths % 6]
    one = [F(1), x, x * x - 1]
    two = [F(1), F(0), x]
    return mul(one, two)


def string(n, shifts, planes, still):
    """Left data of shifts on E8 x E8 with planes turned alike; still = D - 2."""
    f = mul(theta(shifts[0]), theta(shifts[1]))
    for _ in range((16 + still) // 2):
        f = mul(f, turned(0))
    for t in planes:
        f = mul(f, turned(t))
    en = {}
    for c in divs(n)[:-1]:
        e = F(-1)
        for t in planes:
            a = F(c * t, 6) % 1
            e += a * (1 - a) / 2
        en[c] = e + sum(least([c * x for x in v]) for v in shifts)
    ways = sum(phi(gcd(c, n // c)) * width(n, c) * e for c, e in en.items())
    z = 1 - ways - F(still * psi(n), 24)
    return f, en, z


def main():
    print("N, ways, 24/ways, energies of the saturating form, first coefficients")
    for n in range(1, 13):
        r = saturating(n)
        en = {c: eta_energy(r, c) for c in divs(n)}
        assert all(e == (-1 if c == n else 0) for c, e in en.items())
        s = series(r)
        print(n, psi(n), F(24, psi(n)), {c: str(e) for c, e in en.items()}, [str(x) for x in s[:5]])
    print("strings: q-series of the trace, energies of the classes g^c, inner zeros")
    zero = (0,) * 8
    so16 = (6,) + (0,) * 7
    k3 = (1, -1) + (0,) * 6
    z3 = (2, 2, -4) + (0,) * 5
    cases = [
        ("E8 x E8, D=10, no operation", 1, (zero, zero), (), 8),
        ("SO16 x SO16, D=10", 2, (so16, so16), (), 8),
        ("third, standard, D=4", 3, (z3, zero), (2, 2, 2), 2),
        ("sixth, standard, D=6", 6, (k3, zero), (1, 1), 4),
    ]
    want = {1: F(1, 3), 2: F(1, 3), 3: F(1, 2)}
    # sign (1,0^7) plus T/3 with T in E8 of norm 6; in sixths: 6 + 2T
    whole = (t for t in product((0, 1, 2), repeat=8) if sum(x * x for x in t) == 6)
    trial = ((6 + 2 * t[0],) + tuple(2 * x for x in t[1:]) for t in whole if sum(t) % 2 == 0)
    best = next(v for v in trial if all(least([c * x for x in v]) == want[c] for c in want))
    cases.append((f"sign and thirds, D=4, both E8 with {best}/6", 6, (best, best), (2, 2, 2), 2))
    for name, n, sh, pl, st in cases:
        f, en, z = string(n, sh, pl, st)
        print(name, "|", [str(x) for x in f], {c: str(e) for c, e in en.items()}, "Z =", z)
        if n in (2, 6) and z == 0:
            assert f == series(saturating(n))[:3]


if __name__ == "__main__":
    main()
