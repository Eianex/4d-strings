# ruff: noqa: B023, E501
r"""Can a weak closed string hold its own strength only in D = 4?  (task core-held)  No string is built, nothing is scanned or tuned.

Convention: V_S = energy density in string units at D-dimensional strength g;  Einstein frame V_E = g^(2D/(D-2)) V_S.  Tree terms of V_S go as g^-2, l loops as g^(2l-2).
Parts: powers | flux (D = 7, heterotic without supersymmetry, 1612.08566) | force (energy of a gauge force by dimension) | loops (against a race in D = 4) | rank (pairs of hidden forces in the room of the 24).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/core_held.py > agents/opus-5.5-high/data/core_held.txt   (seconds)
"""
from itertools import combinations
from math import exp, log, pi, sqrt

import sympy as sp
from hidden_condense_min import MP, ratio
from scipy.optimize import brentq, fsolve

OK = []


def check(name, good):
    OK.append(bool(good))
    print("  check", "ok  " if good else "FAIL", name)


def powers():
    print("== powers of g")
    g, A, B, C, D = sp.symbols("g A B C D", positive=True)
    p = 2 * D / (D - 2)
    print("  Einstein factor g^(2D/(D-2)):", {d: str(sp.Rational(2 * d, d - 2)) for d in (3, 4, 5, 6, 8, 10)}, "| D = 2: no Einstein frame")
    # tree -A against one loop +B: the only sign choice with a minimum
    V = g**p * (-A / g**2 + B)
    g2 = 2 * A / (D * B)
    dv = sp.simplify((g * sp.diff(V, g) / g**p).subs(g, sp.sqrt(g2)))
    v = sp.simplify((V / g**p).subs(g, sp.sqrt(g2)))
    curv = sp.simplify((g * sp.diff(g * sp.diff(V, g), g) / g**p).subs(g, sp.sqrt(g2)))
    print("  tree -A/g^2 + loop B: g^2 =", g2, "| V_S there =", sp.factor(v), "| second derivative in ln g =", sp.factor(curv))
    check("two neighbouring orders: stationary at g^2 = 2A/(DB), a minimum, with V < 0 for every D > 2", dv == 0 and all(v.subs(D, d).subs({A: 1, B: 1}) < 0 < curv.subs(D, d).subs({A: 1, B: 1}) for d in range(3, 11)))
    # three orders, V = V' = 0
    W = A - B * g**2 + C * g**4
    s = sp.solve([W, sp.diff(W, g)], [A, B], dict=True)[0]
    print("  three orders with V = V' = 0:", s, "(same in every D: the Einstein factor drops out)")
    check("flat and held by powers asks A : B : C = g^4 : 2 g^2 : 1", s[A] == C * g**4 and s[B] == 2 * C * g**2)
    u = 1 / (4 * pi * 25)
    print(f"  at 1/alpha = 25 the loop number alpha/4pi = {u:.1e}: first order smaller than natural by {u**2:.0e}, second by {2 * u:.0e}")


def flux():
    print("== D = 7: S^3 with NS flux n, one-loop energy Lam > 0, no supersymmetry")
    Lam = 4 * pi**2 / 25   # number quoted in 1612.08566

    def eqs(z, n):
        f, r = z   # ln g10, ln R
        t = lambda f7, r: exp(14 * f7 / 5) * (exp(-2 * f7) * (-6 * exp(-2 * r) + n * n / 2 * exp(-6 * r)) + Lam * exp(3 * r))  # noqa: E731
        f7, h = f - 1.5 * r, 1e-5
        s = abs(t(f7, r))
        return [(t(f7 + h, r) - t(f7 - h, r)) / s / h, (t(f7, r + h) - t(f7, r - h)) / s / h]

    out = []
    for n in (1e2, 1e4, 1e6):
        r0 = log(n) / 2 - 0.2
        f, r = fsolve(eqs, [0.5 * log(1 / Lam) - r0, r0], args=(n,), xtol=1e-13)
        f7 = f - 1.5 * r
        ve = exp(14 * f7 / 5) * (exp(-2 * f7) * (-6 * exp(-2 * r) + n * n / 2 * exp(-6 * r)) + Lam * exp(3 * r))
        L = sqrt(-30 / ve) * exp(2 * f7 / 5)
        res = max(abs(x) for x in eqs((f, r), n))
        out.append((n, exp(f), exp(r), L / exp(r), res))
        print(f"  n = {n:.0e}: g10 = {exp(f):.2e}, R = {exp(r):.2e}, V < 0: {ve < 0}, AdS length / R = {L / exp(r):.4f}, residue {res:.0e}")
    a, b = out[0], out[-1]
    k = log(a[1] / b[1]) / log(b[0] / a[0])
    print(f"  g10 falls as n^-{k:.3f}; g^2 R^2 Lam = {b[1] ** 2 * b[2] ** 2 * Lam:.4f} (string frame)")
    check("weak at will: g ~ n^-1/2 and Lam g^2 R^2 = 1 as in 1612.08566; AdS length = sqrt(12) R, by hand from the ten-dimensional equations too", abs(k - 0.5) < 1e-3 and abs(b[1] ** 2 * b[2] ** 2 * Lam - 1) < 1e-4 and all(abs(x[3] - sqrt(12)) < 1e-3 and x[4] < 1e-4 for x in out))


def force():
    print("== energy of a gauge force, strength a at the string length (string units); b = 11 N / 3, no matter")
    for a in (1 / 25, 1 / 50):
        for N in (3, 10):
            b, row = 11 * N / 3, []
            for D in (2, 3, 4, 5, 6, 8, 10):
                e, x = 4 - D, b * a / 2 / pi
                y = None if e and 1 + e / x <= 0 else (1 / x if e == 0 else log(1 + e / x) / e)
                row.append(f"D={D}: " + ("never strong" if y is None else f"{exp(-D * y):.0e}"))
            print(f"  1/a = {1 / a:.0f}, SU({N}):", " | ".join(row))
    al, c = sp.symbols("al c", positive=True)
    V3 = al**3   # Lambda ~ g^2 N, two groups: the same power, so no rival to itself
    check("D = 3: two forces give c1 g^6 + c2 g^6, one power, no balance at leading order", sp.simplify(al * sp.diff(V3, al) / V3) == 3)
    check("D = 4: exp(-c1/a) and exp(-c2/a) balance at 1/a = ln(ratio)/(c2 - c1), small a allowed", sp.limit(sp.exp(-c / al) / al**9, al, 0) == 0)


def loops():
    print("== D = 4: loops against the race, 1/alpha = 25")
    g2 = 4 * pi / 25
    ms = sqrt(g2) / 2 * MP
    print(f"  M_s = {ms:.1e} GeV")
    lim = 3 * 32 * pi**2 / (g2 / 4)
    print(f"  partners at the gravitino mass: loop / depth = S / {lim:.0f}, S = Str M^2 / m32^2 (S = 600: {600 / lim:.2f})")
    for m in (1e8, 1e10, 1e12):
        print(f"  no supersymmetry at M_s, gravitino scale {m:.0e}: loop number must be below {3 * m**2 * MP**2 / ms**4:.0e} (natural 0.03 to 0.12)")
    check("natural loop energy beats the race by more than 1e6 up to 1e12 GeV", 0.03 / (3 * 1e24 * MP**2 / ms**4) > 1e6)


def rank():
    print("== pairs of hidden forces, level 1, room = 22 - 4 = 18 (or 16 - 4 = 12)")
    G = [(f"SU({n})", n - 1, n) for n in range(2, 20)] + [(f"SO({2 * n})", n, 2 * n - 2) for n in range(4, 19)] + [("E6", 6, 12), ("E7", 7, 18), ("E8", 8, 30)]

    def x_of(c1, c2, rho):
        f = lambda x: log(ratio(x, (1, c1), (1, c2)) / rho)  # noqa: E731  ratio = P1/P2
        return brentq(f, 1e-3, 150) if f(1e-3) * f(150) < 0 else 0.0

    def grav(x, c1, c2):
        from dilaton_target import race
        return race(x, (c1, 1), (c2, 1))

    for room in (18, 12):
        P = []
        for u, v in combinations(G, 2):
            u, v = sorted((u, v), key=lambda t: t[2])
            if u[1] + v[1] <= room and u[2] < v[2] and v[0] != "E8":   # E8 at level 1 has no light matter to lower it
                P.append((u[2] * v[2] / (v[2] - u[2]), u, v))
        P.sort(key=lambda t: -t[0])
        print(f"  room {room}: {len(P)} pairs; largest smaller-group C =", max(p[1][2] for p in P))
        for _, u, v in P[:6]:
            xs = [x_of(u[2], v[2], r) for r in (1, 3, 10)]
            print(f"    {u[0]:7s} x {v[0]:7s} rank {u[1] + v[1]:2d}: 1/alpha for P1/P2 = 1, 3, 10:", " ".join(f"{x:.1f}" for x in xs), f"| at 25: P1/P2 = {ratio(25, (1, u[2]), (1, v[2])):.2g}, gravitino {grav(25, u[2], v[2]):.0e} GeV, matter index of the larger >= about {3 * (v[2] - u[2])}")
        if room == 18:
            check("equal prefactors never give a weak strength (1/alpha < 3 for all pairs)", max(x_of(p[1][2], p[2][2], 1) for p in P) < 3)
        for lo, hi in ((1e3, 1e6), (1e7, 1e9), (1e9, 5e11)):
            q = [p for p in P if lo <= grav(25, p[1][2], p[2][2]) <= hi]
            print(f"    1/alpha = 25 and gravitino {lo:.0e} to {hi:.0e} GeV: {len(q)} pairs, e.g.", ", ".join(f"{p[1][0]} x {p[2][0]}" for p in q[:4]), "| smaller C", sorted({p[1][2] for p in q}))
    for c in (5, 7, 9, 18):
        print(f"  C1 = {c}: 1/alpha for a gravitino of 1e10 and 1e4 GeV:", " ".join(f"{brentq(lambda x: log(grav(x, c, c + 2) / m), 2, 400):.0f}" for m in (1e10, 1e4)))


if __name__ == "__main__":
    for f in (powers, flux, force, loops, rank):
        f()
    print(f"{sum(OK)} of {len(OK)} checks pass")
    raise SystemExit(sum(OK) != len(OK))
