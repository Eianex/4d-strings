"""core-light: light atoms, a weak force and the number of dimensions.

Strength of a charge force at distance r in D flat dimensions (Gauss):
    a(r) = r^2 F(r) = a (l/r)^(D-4),
with l the string length and a = a(l). Units hbar = c = l = 1, masses in units of 1/l.

(1) D >= 5, exact no-binding condition. Hardy: p^2 >= (d-2)^2/(4 r^2) in d = D-1 >= 3 space
    dimensions. The square root is operator monotone, so sqrt(p^2+m^2) - m >= V(r) whenever
    (sup rV)^2 + 2 m sup(r^2 V) <= (d-2)^2/4.
(2) D = 3: lower bound of 2|p| + a ln(r/l) with Kato's |p| >= k/r in the plane.
    D = 2: number for 2|p| + a|x|.
(3) The 24-piece sum in D = 8 (R12989) and the 12-piece sum in D = 4 (R12982), with other code
    than core_weak.py.
(4) Atoms made of string-mass pieces are not black holes; how many atoms a cold body can have.
"""

import math
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

CHECKS = []


def check(name, ok):
    CHECKS.append(bool(ok))
    print(f"[{'ok' if ok else 'FAIL'}] {name}")


def margin(D, a, m):
    """(d-2)^2/4 - A^2 - 2mB, V = a/((D-3) max(r,1)^(D-3)); positive means no bound state."""
    A = Fr(a) / (D - 3)
    return Fr((D - 3) ** 2, 4) - A * A - 2 * Fr(m) * A


def largest_n(D, a):
    """Largest N of massless equal pieces, every pair attracting, proved unbound."""
    n = 2
    while margin(D, Fr(a) * n / 2, 0) >= 0:  # N = n + 1 pieces: strength (N-1) a / 2
        n += 1
    return n


def critical(d, steps=6000, tmax=14.0):
    """First binding lam of p^2 - lam / max(r,1)^(d-2): zero-energy equation, RK4 in ln r."""

    def binds(lam):
        def f(t, s):
            r = math.exp(t)
            w = r * r if r < 1 else r ** (4 - d)
            return -s * s - (d - 2) * s - lam * w

        t, s, h = -10.0, 0.0, (tmax + 10.0) / steps
        for _ in range(steps):
            k1 = f(t, s)
            k2 = f(t + h / 2, s + h * k1 / 2)
            k3 = f(t + h / 2, s + h * k2 / 2)
            k4 = f(t + h, s + h * k3)
            s += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            t += h
            if s < -(d - 2):
                return True
        return False

    lo, hi = 0.0, 200.0
    for _ in range(24):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if binds(mid) else (mid, hi)
    return hi


def ground_abs(n, half):
    """Lowest value of |p| + |x| on a line: plane waves on a periodic box."""
    x = np.linspace(-half, half, n, endpoint=False)
    k = 2 * np.pi * np.fft.fftfreq(n, d=x[1] - x[0])
    f = np.fft.fft(np.eye(n), axis=0)
    h = np.fft.ifft(np.abs(k)[:, None] * f, axis=0).real + np.diag(np.abs(x))
    return np.linalg.eigvalsh((h + h.T) / 2)[0]


print("== 1. Strength at distance r: a (l/r)^(D-4)")
for D in range(2, 11):
    print(f"  D={D}: a(r)/a = (r/l)^({4 - D})")

print("== 2. D >= 5: pieces weakly charged at the string length do not bind")
a = Fr(1, 25)
for D in range(5, 11):
    z = 0
    while margin(D, a * (z + 1), 0) >= 0:
        z += 1
    top, crit = Fr((D - 3) ** 2, 2), critical(D - 1)
    print(f"  D={D}: a=1/25, light: Z a <= {top}, Z up to {z}, N up to {largest_n(D, a)}")
    check(f"D={D}: no bound pair for m=0 and m=1/l", min(margin(D, a, 0), margin(D, a, 1)) > 0)
    check(f"D={D}: numerical threshold respects the bound", crit >= (D - 3) ** 2 / 4 - 1e-2)
    print(f"     threshold {crit:.3f} against bound {(D - 3) ** 2 / 4}")

print("== 3. D = 3 and D = 2: atoms cannot be light")
kato = 2 * (math.gamma(0.75) / math.gamma(0.25)) ** 2
e1, e2 = ground_abs(1024, 14.0), ground_abs(2048, 14.0)
print(f"  Kato constant in the plane {kato:.4f}; ground of |p|+|x|: {e1:.4f}, {e2:.4f}")
check("the line value is stable to 1 %", abs(e1 - e2) < 0.01 * e2)
for den in (25, 50):
    s = 1 / den
    three, two = s * (1 + math.log(2 * kato / s)), math.sqrt(2 * s) * e2
    print(f"  a=1/{den}: least mass D=3 {three:.3f} M_s, D=2 {two:.3f} M_s")

print("== 4. Sums")
Q, X, c1, c2_, p1, p2, z = sp.symbols("Q X c1 c2 p1 p2 z")
col = {3: [c1, c2_, -c1 - c2_], -3: [-c1, -c2_, c1 + c2_], 1: [sp.Integer(0)]}


def form(content, deg):
    """Degree deg part (in F) of sum over left pieces of exp(F) times the gravity factor."""
    ahat = {0: 1, 2: -p1 / 24, 4: (7 * p1**2 - 4 * p2) / 5760}
    tot = 0
    for mult, rep, q in content:
        for w in col[rep]:
            for k, g in ahat.items():
                if k <= deg:
                    tot += mult * g * (w + q) ** (deg - k) / sp.factorial(deg - k)
    return sp.expand(tot)


A, B = Q + X / 2, -Q + X / 2
eight = [(1, 3, A), (1, 3, B), (1, -3, A), (1, -3, B), (6, 1, -A), (6, 1, -B)]
t = sum(w**2 for w in col[3])
check("D=8: 24 pieces", sum(m * len(col[r]) for m, r, _ in eight) == 24)
paid = (t + X**2 + 12 * Q**2 - p1) * t * X / 24
check("D=8: whole sum = (t + X^2 + 12 Q^2 - p1) t X / 24", sp.expand(form(eight, 5) - paid) == 0)
four = [(1, 3, Q + X / 2), (1, -3, -Q + X / 2), (1, 3, -Q - X / 2), (1, -3, Q - X / 2)]
check("D=4: 12 pieces, whole sum zero", sum(3 for _ in four) == 12 and form(four, 3) == 0)
by = {
    s: {abs(sp.Poly(q, Q, X).coeff_monomial(X)) for _, r, q in four if r == s} for s in (3, -3)
}
check("D=4: there quarks and left antiquarks feel X equally strongly", by[3] == by[-3] != {0})

print("== 5. Sizes in D = 4")
MP, ms, mp, al = 1.22e19, 1e18, 0.938, 1 / 137.036
print(f"  pieces of 1e18 GeV, a=1/25: atom / horizon = {25 / (2 * 2 * (ms / MP) ** 2):.0f}")
for name, m, aa in (("nucleon", mp, al), ("1e18 GeV", ms, 1 / 25)):
    print(f"  {name}: (a / gravity)^(3/2) = {(aa * (MP / m) ** 2) ** 1.5:.2e} atoms at most, cold")
check("atoms of string-mass pieces are not black holes", 25 / (4 * (ms / MP) ** 2) > 100)
for inv in (45, 48, 51):
    scale = 1e18 * math.exp(-2 * math.pi * inv / 7)
    print(f"  colour 1/alpha={inv} at 1e18 GeV: 1e18 exp(-2 pi/(7 alpha)) = {scale:.2g} GeV")
print(f"{sum(CHECKS)} of {len(CHECKS)} checks")
