"""core-review4: own bound for "no body of light excluding pieces" in d = D - 1 space directions.

Units l = 1, hbar = c = 1. Pieces: charge +-1, q copies of each sign, exclusion inside a copy,
kinetic energy sqrt(p^2+m^2) - m, pair energy +-a / r^(d-2) for r >= 1 (charge smeared on shells
of diameter 1). The chain is written in reports/core-review4.md, section 1. The program only
optimises its free numbers; every inequality of the chain holds for any choice of them.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize
from scipy.special import gamma as Gam

LT = 1.456  # Frank, Hundertmark, Jex, Nam: L_{1,d} <= 1.456 L_{1,d}^cl (literature)
X = np.geomspace(1e-6, 1, 800)


def loss(g: float, lam: float, t: float, m: float, d: int) -> float:
    """C in  sum_red T >= g sum_red u(red-blue) - C sum_blue u(blue-blue), u = 1/max(r,1)^2."""
    high = lam**2 / (lam + 2 * m)  # kinetic energy of the part above momentum lam
    if high <= g or not 0 < t < 1:
        return np.inf
    big = (lam + 2 * m) * g * high / (high - g)  # p^2 - big * u on the part below lam
    h = d - 2
    disc = h * h / 4 - big / (1 - t)
    if disc <= 0:
        return np.inf
    s = h / 2 - np.sqrt(disc)  # (1-t) s (h-s) = big
    hardy = (1 - t) * (s * (h - s) * X ** (-s - 2) - d * s) / (X ** (-s) + s / 2 * X**2)
    w = float(np.max(big / X**2 - hardy))
    sphere = 2 * np.pi ** (d / 2) / Gam(d / 2)
    lt = LT / ((4 * np.pi) ** (d / 2) * Gam(2 + d / 2)) * t ** (-d / 2)
    e = 1 + d / 2
    far = 4 * sphere * (w**e / d + big**e / 2)
    near = sphere * big**e * (1 / d + 0.5)
    return lt * max(far, near) / (lam + 2 * m)


def best(fun, starts) -> float:
    out = np.inf
    for x0 in starts:
        r = minimize(
            fun, x0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-9, fatol=1e-12)
        )
        out = min(out, r.fun)
    return -out if out < 1 else float("nan")


def kappa(m: float, d: int) -> float:
    """T >= kappa sum u(distance to nearest equal piece), by random two-colouring."""

    def f(x):
        g, lam, t = np.exp(x)
        c = loss(g, lam, t, m, d)
        return 1.0 if not np.isfinite(c) else -(g / 2 - c)

    return best(f, [np.log([0.1 * k, 0.4 * k, 0.4]) for k in (0.2, 1, 3)])


def amax(m: float, d: int) -> float:
    """Largest a*q allowed by the chain."""
    k = kappa(m, d)

    def f(x):
        g, lam, t = np.exp(x)
        c = loss(g, lam, t, m, d)
        return 1.0 if not np.isfinite(c) else -(g * k / (k + c)) / 2 ** (d - 3)

    return best(f, [np.log([0.1 * k0, 0.4 * k0, 0.4]) for k0 in (0.2, 1, 3)])


def bose(a: float, rho: float) -> float:
    """Pair-fluctuation energy per piece (l = 1), d = 4, massless bosons of both signs, density rho.

    v(k) = 4 pi^2 a / k^2 * F(k)^2, F = form factor of a shell of radius 1/2."""
    from scipy.special import j1

    k = np.linspace(1e-4, 200, 100001)
    v = 4 * np.pi**2 * a / k**2 * (2 * j1(k / 2) / (k / 2)) ** 2
    f = k + rho * v - np.sqrt(k * k + 2 * k * rho * v)
    return float(-0.5 * np.trapezoid(f * k**3, k) / (8 * np.pi**2) / rho)


if __name__ == "__main__":
    for d in range(4, 10):
        print(
            "D",
            d + 1,
            "kappa",
            round(float(kappa(0, d)), 4),
            "a q <",
            [round(float(amax(m, d)), 4) for m in (0, 0.01, 0.1)],
        )
    for rho in (0.01, 0.1, 1, 10, 100, 1000):
        e = bose(0.04, rho)
        # copies q at which the Fermi cost 0.8 p_F, p_F = (32 pi^2 rho/q)^(1/4), drops below it
        print(
            "bosons rho",
            rho,
            "E/N",
            round(e, 5),
            "copies q >",
            f"{32 * np.pi**2 * rho * (0.8 / e) ** 4:.1e}",
        )
