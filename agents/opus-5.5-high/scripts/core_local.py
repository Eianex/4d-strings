"""core-local: is the own turn of one side of the string the integral of a local current?

1. Spread of the turn at temperature 1/beta. A sum of local pieces spreads like the
   length (1/beta); turning only the vibrations of two positions spreads like its square.
2. Cost of closing a string up to a turn t (in whole turns): square for own spin,
   linear for positions.
3. One independent equal copy per space direction, turning into each other: which weights h admit an
   energy current with finite content c?
Exact fractions except in part 1. A few seconds.
"""

from fractions import Fraction as F
from math import exp, pi


def spread(beta, kind):
    """<S^2> in a thermal state, q = exp(-beta), one side."""
    total, n = 0.0, 0
    while True:
        n += 1
        x = beta * (n - 0.5 if kind == "fermion" else n)
        if x > 60:
            return total
        q = exp(-x)
        total += 2 * q / (1 + q) ** 2 if kind == "fermion" else 2 * q / (1 - q) ** 2


def lattice_spread(beta, k):
    """Own turn of level k carried by one compact boson: charges m in k*Z/k, weight m^2/(2k)."""
    num = den = 0.0
    m = 0
    while True:
        w = exp(-beta * m * m / (2 * k)) * (1 if m == 0 else 2)
        if w < 1e-18:
            return num / den
        num, den, m = num + m * m * w, den + w, m + 1


def hurwitz_cost(t, kind):
    """Ground energy of a complex field closed up to t, minus the energy at t = 0.

    Boson: modes n + t and n + 1 - t; fermion: n + 1/2 + t and n + 1/2 - t.
    zeta(-1, a) = -(a^2 - a + 1/6)/2; half of each mode sum, sign - for fermions.
    """
    z = lambda a: -(a * a - a + F(1, 6)) / 2  # noqa: E731
    half = F(1, 2)
    if kind == "boson":
        return half * (z(t) + z(1 - t)) - half * (z(F(0)) + z(F(1)))
    return -half * (z(half + t) + z(half - t)) + z(half)


def singlet_x2(h, sign):
    """x^2 coefficient of G_1111 / x^(-2h) = 1 + x^(2h) (sign + (1 - x)^(-2h)), beyond the 1.

    That sum is what independence (G_1122 = product) plus invariance under turns leaves.
    Identity channel must give 2 h^2 / c. Returns None if 2h is not an integer.
    """
    p = 2 * h
    if p.denominator != 1:
        return None
    p = int(p)
    series = [F(1)]
    for n in range(1, 4):
        series.append(series[-1] * (p + n - 1) / n)
    series[0] += sign
    low = [series[2 - p] if 0 <= 2 - p < 4 else F(0)]
    below = [series[j - p] for j in range(1, 2) if j - p >= 0]
    return low[0], below


def main():
    print("1. spread of the turn; ratio when beta is halved:",
          "2 = like the length, 4 = like its square")
    for name, f in (
        ("spin pair", lambda b: spread(b, "fermion")),
        ("compact boson, level 1", lambda b: lattice_spread(b, 1)),
        ("compact boson, level 3", lambda b: lattice_spread(b, 3)),
        ("vibrations of two positions", lambda b: spread(b, "boson")),
    ):
        b = 0.02
        a1, a2 = f(b), f(b / 2)
        print(f"   {name:29s} beta*<S^2> = {b * a1:10.5f}   ratio = {a2 / a1:.5f}")
    print(f"   expected for positions: beta^2 <S^2> -> pi^2/3 = {pi * pi / 3:.5f};",
          f"found {0.01**2 * spread(0.01, 'boson'):.5f}")

    print("2. cost of closing up to a turn t")
    for t in (F(1, 100), F(1, 50), F(1, 6), F(1, 3), F(1, 2)):
        b, f = hurwitz_cost(t, "boson"), hurwitz_cost(t, "fermion")
        assert b == t * (1 - t) / 2 and f == t * t / 2
        print(f"   t = {t}: positions {b} = t(1-t)/2, own spin {f} = t^2/2")

    print("3. one independent copy per direction, turning into each other")
    for h in [F(2, K + 2) for K in range(2, 11)] + [F(1), F(3, 2), F(2), F(5, 2)]:
        out = []
        for sign, stat in ((1, "boson"), (-1, "fermion")):
            r = singlet_x2(h, sign)
            if r is None:
                out.append("no x^2 term")
            elif any(r[1]):
                out.append(f"{stat}: extra weight-1 term")
            elif r[0] == 0:
                out.append(f"{stat}: no energy current")
            else:
                out.append(f"{stat}: c = {2 * h * h / r[0]}")
        print(f"   h = {h}: " + "; ".join(dict.fromkeys(out)))


if __name__ == "__main__":
    main()
