# ruff: noqa: E501
"""Dilaton with one or two condensates and a small W0 (task hidden-condense, points 3, 4 and 7).

Planck units. S with K = -ln(S + S*), x = 4 pi Re S = 1/alpha of the string (level 1). A pure factor of level k and Casimir C gives
W_a = P_a C0 (C / 2) exp(-8 pi^2 k S / C) = P_a C0 (C / 2) e^(-2 pi k x / C), C0 as in b8_condensate.py, P_a = product of hidden masses = eps^K_a (hidden_condense.py).
Anomalous U(1) integrated out exactly for one charged vev phi: K(Z + Z*) = extremum over V of -ln(Z + Z* - d V) + |phi|^2 e^(-q V). With r = 2 Re S (the physical coupling)
and rho = |phi|^2 = d / (q r) in Planck units: Z + Z* = r + r0 rho0 ln(r / r0), K' = -1 / r, K'' = 1 / (r^2 (1 + rho)) (symbolic, derivation in the report). W is a function of Z, so D W = 0 at a
given r is the same as without it and V = e^rho / r [ (1 + rho) |r W' - W|^2 - 3 |W|^2 ]. Gauge invariance of eps^K exp(-a S) fixes rho = K / (a r).
Assumed: canonical Kaehler potential, all other fields fixed at F = D = 0 by larger masses, no loop correction of K, no uplift except where said.
Run: python FILE [OUT.json]
"""

import json
import sys
from math import exp, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq

C0, MP = 2 * 2.5 * 0.216**3 * 2**1.5, 2.435e18


class Dilaton:
    def __init__(self, terms, w0=0.0, rho=0.0, x0=10.0, up=0.0, n=2):
        """terms: [(amplitude, a)] of W = w0 + sum A exp(-a Z), amplitudes as they are at x0; rho: size of the charged vevs at x0; up / r^n is an uplift by hand."""
        self.t, self.w0, self.rho0, self.r0, self.up, self.n = terms, w0, rho, x0 / 2 / pi, up, n

    def r(self, z):
        """2 Re S of the physical coupling from Z."""
        u, r, c = 2 * z.real, 2 * z.real, self.rho0 * self.r0
        for _ in range(60 if c else 0):
            r = max(r - (r + c * log(r / self.r0) - u) / (1 + c / r), 1e-3)
        return r

    def w(self, z, d=0):
        return (self.w0 if d == 0 else 0) + sum(p * (-a) ** d * np.exp(-a * z) for p, a in self.t)

    def v(self, z):
        r = self.r(z)
        w, rho = self.w(z), self.rho0 * self.r0 / r
        return float(exp(rho) * ((1 + rho) * abs(r * self.w(z, 1) - w) ** 2 - 3 * abs(w) ** 2) / r + self.up / r**self.n)

    def m32(self, z):
        r = self.r(z)
        return exp(self.rho0 * self.r0 / r / 2) * abs(self.w(z)) / sqrt(r) * MP

    def masses(self, z, h=1e-4):
        """Masses (GeV) of the two parts of Z (canonical: sqrt(2 K'') dZ), sign kept for a negative square."""
        e, r = np.eye(2), self.r(z)
        f = lambda a: self.v(z + complex(*a))  # noqa: E731
        hs = np.array([[(f(h * (e[i] + e[j])) - f(h * (e[i] - e[j])) - f(h * (e[j] - e[i])) + f(-h * (e[i] + e[j]))) / 4 / h**2 for j in range(2)] for i in range(2)])
        k2 = 2 / r**2 / (1 + self.rho0 * self.r0 / r)
        return [float(np.sign(x) * sqrt(abs(x)) * MP) for x in np.linalg.eigvalsh(hs / k2)]


def term(p, k, c):
    return p * C0 * c / 2, 8 * pi**2 * k / c


def ratio(x, one, two):
    """|P_1 / P_2| with D_S W = 0 at x, for (k, C) = one (faster) and two, without W0."""
    s = x / 4 / pi
    (a, p), (b, q) = term(1, *one), term(1, *two)
    return b * (2 * q * s + 1) / a / (2 * p * s + 1) * exp((p - q) * s)


def race(p1, p2, one, two):
    """x of the supersymmetric extremum with prefactors P_1, P_2, or None."""
    f = lambda x: log(ratio(x, one, two) * p2 / p1)  # noqa: E731
    return brentq(f, 0.05, 60) if f(0.05) * f(60) < 0 else None


def single(x, k, c):
    """(W0 / P, m_3/2 / P in GeV) that put the minimum at x."""
    a, p = term(1, k, c)
    s = x / 4 / pi
    w0 = -a * exp(-p * s) * (1 + 2 * p * s)
    return w0, 2 * p * s * a * exp(-p * s) / sqrt(2 * s) * MP


def lifted(d, s0, target=0.0):
    """Smallest uplift that brings the minimum to V = target: (V at the minimum, x, m_3/2, masses) or None."""
    def bottom(up):
        d.up = up
        s = s0
        for _ in range(4000):
            h = 1e-4 * s
            g, c = (d.v(complex(s + h)) - d.v(complex(s - h))) / 2 / h, (d.v(complex(s + h)) - 2 * d.v(complex(s)) + d.v(complex(s - h))) / h**2
            if c <= 0:
                return None
            t = -g / c
            s += max(-0.02 * s, min(0.02 * s, t))
            if abs(t) < 1e-10 * s:
                return s
        return None
    lo, hi = 0.0, abs(d.v(complex(s0))) * d.r(complex(s0))**d.n * 3
    for _ in range(80):
        m = (lo + hi) / 2
        s = bottom(m)
        if s is None or d.v(complex(s)) > target:
            hi = m
        else:
            lo = m
    s = bottom(lo)
    if s is None:
        return None
    return {"V": d.v(complex(s)), "x": 2 * pi * d.r(complex(s)), "m_3/2": d.m32(complex(s)), "masses of S": d.masses(complex(s))}


def main(out=None):
    res = {"control": {}, "one condensate": {}, "race": {}}
    # controls: b8_condensate.py (2.1e-13, 3.9e5 GeV) and the races of wide2-filters (23726 with equal C0) and a2cubed-dilaton (5e-14), all at x = 10
    res["control"]["SU(2)_1 / SU(3)_1 with equal C0, x = 10"] = ratio(10, (1, 2), (1, 3)) * 2 / 3
    res["control"]["SU(2)_1 / SU(2)_2, x = 10"] = 1 / ratio(10, (2, 2), (1, 2))
    res["control"]["SU(2)_1, x = 10: W0/P, m_3/2/P"] = single(10, 1, 2)
    d = Dilaton([term(1, 1, 2)])
    xs = np.linspace(0.5, 14, 200)
    res["control"]["one condensate alone, V has a minimum for x in 0.5 to 14"] = any(np.diff(np.sign(np.diff([d.v(complex(x / 4 / pi)) for x in xs]))) > 0)
    for c, k in ((2, 1), (3, 1), (4, 1), (2, 2), (2, 4)):
        res["one condensate"][f"C {c} level {k}"] = [{"x": x, "|W0/P|": abs(single(x, k, c)[0]), "m_3/2 / P (GeV)": single(x, k, c)[1], "runaway value of m_3/2 / P (GeV)": single(x, k, c)[1] / (4 * pi * k * x / c)} for x in (6, 8, 10, 12, 14)]
    for name, one, two in (("SU(2)_1 / SU(3)_1", (1, 2), (1, 3)), ("SU(2)_2 / SU(2)_1", (2, 2), (1, 2)), ("SU(2)_1 / SU(4)_1", (1, 2), (1, 4)), ("SU(3)_1 / SU(4)_1", (1, 3), (1, 4)), ("SU(2)_2 / SU(3)_1", (2, 2), (1, 3))):
        res["race"][name] = [{"x": x, "P1/P2 needed": ratio(x, one, two)} for x in (6, 8, 10, 12, 14)]
    print(json.dumps(res, indent=1, default=str))
    if out:
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1, default=str)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
