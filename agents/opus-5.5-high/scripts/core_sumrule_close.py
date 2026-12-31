# ruff: noqa: E501, E741
r"""Closing pass of core-sumrule: (1) Astra's proof of the table of `graviton(D)`, symbolic; (2) all states of M50 with L + R < 0; (3) the box of hep-th/9503055, footnote.
Run (a minute): PYTHONPATH=src:agents/opus-5.5-high/scripts python core_sumrule_close.py
"""
import itertools
from fractions import Fraction as Q

import core_sumrule as C
import sympy as sp
from mpmath import exp, mp, mpc, mpf, nstr, pi


def symbolic():
    """B_0 = J; B_j = E_(12 - 2j)/Delta raised j times with R_k = 2i d/dtau + k/y.  x = 1/y.  On q^-1 P(x): P -> (4 pi + k x) P - x^2 P'; on the constant mode: P -> k x P - x^2 P'."""
    x, y, t = sp.symbols("x y t")
    E4, E6 = 1 + 240 * t, 1 - 504 * t
    inv = 1 / t + 24                                                          # 1/Delta to the order needed
    P, K = [sp.Integer(1)], [sp.Integer(0)]
    for j, E in ((1, E4 * E6), (2, E4**2), (3, E6), (4, E4)):
        c = sp.expand(E * inv).coeff(t, 0)
        p, q = sp.Integer(1), sp.Integer(c)
        for k in range(-2 * j, 0, 2):
            p, q = (sp.expand((4 * sp.pi + k * x) * p - x**2 * sp.diff(p, x)), sp.expand(k * x * q - x**2 * sp.diff(q, x)))
        assert sp.expand(q - c * p.coeff(x, j) * x**j) == 0
        P.append(p)
        K.append(q)
    for m in range(1, 5):
        a = sp.symbols(f"a0:{m + 1}")
        sol = sp.solve(sp.Poly(sum(u * p for u, p in zip(a, P, strict=False)) - x**m, x).coeffs(), a, dict=True)[0]
        out = sp.expand(y**m * (24 * sol[a[0]] + sum(sol[a[j]] * K[j] for j in range(1, m + 1)).subs(x, 1 / y)))
        num = [mpf(sp.N(out.coeff(y, i), 20)) for i in range(m + 1)]
        ok = max(abs(u - v) for u, v in zip(num, C.graviton(2 * m + 2), strict=True))
        print(f"  D = {2 * m + 2}: per state q^-1: {out};  distance to graviton(D) {nstr(ok, 2)}")


def low(v):
    """smallest |P + v|^2 for P in E8"""
    best = None
    for h in (Q(0), Q(1, 2)):
        r = [x + h - round(x + h) for x in v]                                 # distance to the nearest point, coordinate by coordinate
        odd = sum(int(n - x - h) for n, x in ((u, w) for u, w in zip(r, v, strict=True))) % 2
        s = sum(u * u for u in r)
        if odd:
            s += min(1 - 2 * abs(u) for u in r)                              # move the cheapest one to its second nearest point
        best = s if best is None else min(best, s)
    return best


def sectors():
    X = [Q(k, 12) for k in (-1, 1, 1, 1, 1, 1, 3, 9)]
    TW = [Q(1), Q(1, 3), Q(1, 3), Q(-2, 3)]
    print("lowest left and right energies of M50 before projection, sectors a = 0..5 (torus momentum zero):")
    for a in range(6):
        e8 = low([a * x for x in X])
        f = Q(a % 3, 3)
        turn = 3 * f * (1 - f) / 2                                           # three complex planes turned by a/3
        L = 2 * e8 / 2 - 1 + turn
        rs = []
        for h in (Q(0), Q(1, 2)):                                            # vectors: odd sum; spinor: even sum of integers
            for n in itertools.product(*[range(-round(a * w) - 2, -round(a * w) + 3) for w in TW]):
                if sum(n) % 2 == (1 if h == 0 else 0):
                    rs.append(sum((u + h + a * w)**2 for u, w in zip(n, TW, strict=True)) / 2)
        print(f"  a = {a}: |P|^2 = {e8} per E8, left {L}, right {min(rs) - Q(1, 2) + turn}")
    # sector 0: left -1 + E8 roots (integers) + |p_L|^2/2 + oscillators (integers)
    e6 = [sorted({sum(c) for c in itertools.product(*[A[k] for k in g])}) for g in ((0, 0, 0), (0, 1, 1)) for A in [{0: (Q(0), Q(2)), 1: (Q(2, 3), Q(8, 3))}]]
    print("  sector 0: norms of E6 (class 0, glue 000)", [str(v) for v in e6[0][:3]], "; class +-1 (glue 0 1 1)", [str(v) for v in e6[1][:3]], "; class 0 with glue 111 starts at 2")
    print("  left energies -1 + |p_L|^2/2 below -1/2: only p_L = 0 (next: -1 + 2/3 = -1/3); then p_R is in class 0 and R = 0 leaves p_R = 0")
    n = [0, 0]
    for h in (Q(0), Q(1, 2)):
        for r in itertools.product((-1, 0, 1) if h == 0 else (-1, 0), repeat=4):
            r = [u + h for u in r]
            if sum(u * u for u in r) == 1 and (h == 0 or sum(int(u - h) for u in r) % 2 == 0):
                if sum(u * w for u, w in zip(r, TW, strict=True)).denominator == 1 and (sum(u * w for u, w in zip(r, TW, strict=True)) % 1 == 0):
                    n[int(2 * h)] += 1
    print("  states (-1, 0) with integer phase:", n[0], "vectors and", n[1], "spinors")


def spin_one():
    """net number of states with left - right = 1 and left + right = 0 in M50 (left 1/2, right -1/2): their size does not fall, only 1/y in Zhat/y"""
    mp.dps = 40
    for y in (mpf(3), mpf(5)):
        c = sum(C.m50(mpc(mpf(k) / 64, y)) * exp(-2j * pi * mpf(k) / 64) for k in range(64)) / 64
        print(f"  M50, mode exp(2 pi i x) at y = {nstr(y, 2)}: {nstr(c.real, 9)}")
    mp.dps = 25


def box():
    """SO(16) x SO(16) with its eight space directions on circles of radius r (r = 1 self-dual), D = 2: S(y) should have a limit for y -> 0 at fixed volume if the footnote is read literally.
    p_L^2/2, p_R^2/2 = (n/r +- w r)^2/4: momentum n = 1 gives q^-1 |q|^(2 delta) with delta = 1/(4 r^2) < 1/2 for r^2 > 1/2."""
    def f(tau, r2):
        s = mpc(0)
        cut = int(mp.sqrt((mp.dps + 5) * mp.log(10) / (pi * tau.imag) * 2 * max(r2, 1 / r2))) + 1
        # sum over n, w of exp(2 pi i x n w - pi y (n^2/r2 + w^2 r2)), a product of one-dimensional sums for each w
        for w in range(-cut, cut + 1):
            g = exp(-pi * tau.imag * w * w * r2)
            if g > mpf(10)**(-mp.dps - 3):
                s += g * C.th(mpc(0, tau.imag / r2), 0, tau.real * w)
        return C.ten(tau) * s**8
    for r2 in (mpf(1), mpf(2)):
        k = 1 - 1 / (2 * r2)
        print(f"  box, r^2 = {nstr(r2, 3)}: exp(pi (1 - 2 delta)/y) with 1 - 2 delta = {nstr(k, 3)}")
        for y in (mpf("0.5"), mpf("0.3"), mpf("0.2"), mpf("0.15")):
            mp.dps = int(2 * pi / y / mp.log(10)) + 20
            M = C.points(y) * 5 // 4
            s = C.mean(lambda t, r2=r2: f(t, r2), y, M)
            print(f"    y = {nstr(y, 3)}: S = {nstr(s, 6)}, S exp(-pi (1 - 2 delta)/y) = {nstr(s * exp(-pi * k / y), 4)}", flush=True)
    mp.dps = 25


if __name__ == "__main__":
    print("table of R15602 by Astra's route")
    symbolic()
    sectors()
    spin_one()
    print("order of the limits: box first at fixed volume")
    box()
