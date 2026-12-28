# ruff: noqa: E501
r"""D = 8, order by order: the zeros of f_v leave no room without a tachyon  (task origin-19, point 3; exact fractions).

f_v (origin19_lp.py) has weight -3 and no pole inside, so the mean over all pairs (c, d) of its lowest exponent is <= -3/12 = -1/4.  c = 0: exponent -1.
If the angle 2/M of the right plane is not 1/2, 1/3, 1/4 or 1/6 the isometry of the lattice is rational, so its other angles (j/m, j prime to m) turn left planes.  Then
  * vacuum energy of sector c >= -1 + sum over those planes of t(1-t)/2;
  * c prime to M: a left state at E brings states at E + (sums of t, 1-t); no tachyon if none of these energies is a right NS level -|c|/M + (modes of the right plane).
(c prime to M: the turn phase follows from the energy, nothing can be projected out.)  Other sectors: only the vacuum bound is used.
`excluded` = the smallest possible mean is above -1/4.   Run: python FILE
"""
from fractions import Fraction as Fr
from math import gcd


def phi(n):
    return sum(gcd(k, n) == 1 for k in range(1, n + 1))


def reach(E, steps):
    """Energies < 0 reached from E with the steps."""
    seen, new = {E}, [E]
    while new:
        x = new.pop()
        for s in steps:
            y = x + s
            if y < 0 and y not in seen:
                seen.add(y)
                new.append(y)
    return seen


def bound(M):
    """(least mean exponent without tachyon, {c: least exponent}); units: exponents as fractions."""
    m = M // gcd(2, M)
    k0 = 2 * m // M % m                                               # right angle k0 / m
    others = [j for j in range(1, (m + 1) // 2) if gcd(j, m) == 1 and j not in (k0 % m, -k0 % m)]
    low, tot, n = {}, Fr(0), 0
    for c in range(M):
        num = sum(gcd(gcd(c, d), M) == 1 for d in range(M))
        if not num:
            continue
        n += num
        if c == 0:
            low[c] = Fr(-1)
        else:
            t = [Fr(c * j % m, m) for j in others]
            vac = -1 + sum(x * (1 - x) / 2 for x in t)
            E = Fr(-((-vac * M).__floor__()), M)                      # levels are multiples of 1/M
            if gcd(c, M) == 1:
                a = min(c, M - c)
                right = reach(Fr(-a, M), [Fr(2 * a, M), Fr(M - 2 * a, M)])
                steps = [y for x in t for y in (x, 1 - x)]
                while E < 0 and reach(E, steps) & right:
                    E += Fr(1, M)
            low[c] = E
        tot += num * low[c]
    return tot / n, low


if __name__ == "__main__":
    todo = [M for M in range(3, 400) if phi(M // gcd(2, M)) <= 20]
    out = [M for M in todo if phi(M // gcd(2, M)) > 2 and bound(M)[0] > Fr(-1, 4)]
    left = [M for M in todo if M not in out]
    print("orders with room for the isometry (18 left + 2 right):", len(todo))
    print("excluded by counting zeros:", out)
    print("not excluded:", {M: str(bound(M)[0]) for M in left})
