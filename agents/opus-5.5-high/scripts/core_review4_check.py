"""core-review4, steps 2 to 5: independent evaluation of the core-lumps bound and of its hypotheses.

Convention of core-lumps from here on: pair energy (a/n)/r^n, n = D - 3, force a/r^(n+1), l = 1.
(Step 1, core_review4.py, wrote a/r^n: its number is a/n.)
"""

from __future__ import annotations

import math

import numpy as np
from core_review4 import amax, bose
from scipy.integrate import quad
from scipy.optimize import brentq, minimize


def area(d: int) -> float:
    return 2 * math.pi ** (d / 2) / math.gamma(d / 2)


def kappa_half_space(d: int) -> float:
    """Field energy of a unit point charge beyond a plane at distance 1 (own quadrature)."""

    def ring(x):
        return quad(lambda y: y ** (d - 2) * (x * x + y * y) ** (1 - d), 0, np.inf)[0]

    n = d - 2
    slab = quad(ring, 1, np.inf)[0] * area(d - 1)
    return 0.5 * n / area(d) * slab


KAP = {d: kappa_half_space(d) for d in range(3, 10)}


def ratio(x, a, D, q, Z, m):
    """Lieb-Thirring loss / nuclear repulsion; at most 1 proves E >= 0 for every number."""
    t = 1 / (1 + math.exp(-x[0]))
    M = m + math.exp(x[1])
    d, n, e = D - 1, D - 3, (D + 1) / 2
    g = a / n * (Z + 0.5) * 2**n
    top = 2 * (M - m)
    if top <= g:
        return 1e9
    k = 2 * M * g / (1 - g / top)
    theta = k / t / (2 - t)
    if theta >= 1:
        return 1e9
    ball = (k * d / (2 - t)) ** e / d
    out = k**e / (n * e - d)
    lt = 1.456 / ((4 * math.pi) ** (d / 2) * math.gamma(2 + d / 2))
    loss = q * lt * (1 - theta) ** (-d / 2) * area(d) * (ball + out) / (2 * M)
    return loss / (a / n * KAP[d] * Z * Z)


def least(a, D, Z=1.0, m=0.0):
    """Least loss / repulsion for q = 1; it is linear in q, so 1/least copies are allowed."""
    g = a / (D - 3) * (Z + 0.5) * 2 ** (D - 3)
    return min(
        minimize(ratio, [t, math.log(c * g)], (a, D, 1, Z, m), method="Nelder-Mead").fun
        for t in (-1, 1, 3)
        for c in (0.8, 1.5, 4)
    )


def lumps(D, q, Z=1.0, m=0.0):
    """Largest a with one fermionic sign of q states."""

    def f(la):
        return math.log(q * least(math.exp(la), D, Z, m))

    return math.exp(brentq(f, math.log(1e-3), math.log(0.25), xtol=1e-5))


def main():
    a = 1 / 25
    print("kappa by quadrature", {d + 1: round(v, 5) for d, v in KAP.items()})
    print("D q | one sign fermionic | both signs (twice) | step 1 (q = 1), same convention")
    for D, q in {5: 2, 6: 4, 7: 4, 8: 8, 9: 8, 10: 16}.items():
        one = lumps(D, q)
        cop = [1 / least(x, D) for x in (a, a / 2)]
        print(
            f"{D:2d} {q:2d} | {one:.4f} | {2 * one:.4f} | {(D - 3) * amax(0, D - 1):.4f}"
            f" | copies allowed at 1/25: {cop[0]:.2f}, {cop[1]:.2f}"
        )
    fam = {D: round(lumps(D, 42), 4) for D in (5, 6, 7)}
    print(
        "q = 42 (three families), one sign:", fam, "both signs:", {D: 2 * v for D, v in fam.items()}
    )
    print(
        "D = 5, q = 2, Z = 2, 3, m = 1:",
        [round(lumps(5, 2, Z), 4) for Z in (2, 3)],
        round(lumps(5, 2, 1, 1), 4),
    )
    print("a_D / a_4 if the extra directions have volume 1, or circles of radius 1 (length 2 pi)")
    for D in range(5, 11):
        f = 4 * math.pi / area(D - 1)
        print(f"  D = {D}: {f:.3f}, {f * (2 * math.pi) ** (D - 4):.3g}")
    print("Gaussian exp(-beta q^2): beta giving the self energy of a sphere of diameter s")
    for D, s in {7: 1.12, 8: 1.24, 9: 1.30, 10: 1.37}.items():
        d, n = D - 1, D - 3
        print(f"  D = {D}: beta = {(s / 2) ** 2 / 4 / math.gamma(d / 2) ** (2 / n):.4f} l^2")
    print("bosons of both signs, D = 5, a = 1/25: density, size, number (cost 3.83/R per piece)")
    for rho in (1, 10, 100, 1000):
        R = 3.83 / -bose(a / 2, rho)
        print(f"  {rho}: R = {R:.0f}, N = {math.pi**2 / 2 * R**4 * rho:.1e}")
    x = 0.94e-18
    print("D = 2: one massless charge", round(math.sqrt(2 * a / math.pi), 3))
    print("D = 2, quark/body for n = 6, 17:", [f"{x ** (8 / 3 / (3 + k)):.1e}" for k in (6, 17)])
    nc = 128 / 3 / math.pi**2 * 8 / 3
    print("D = 3, threshold", round(nc, 2), "quark/body for n = 22:", f"{x ** (nc / 88):.1e}")


if __name__ == "__main__":
    main()
