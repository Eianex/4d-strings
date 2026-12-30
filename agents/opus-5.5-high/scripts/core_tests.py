# ruff: noqa: E501
"""core-tests (R13180-R13199): what 'closed' and 'weak at every distance' forbid in 4D with the level left free.

Conventions: M_s = 1/sqrt(alpha'); common strength A = k_a alpha_a = 8 G M_s^2 (tree level, R12540); a massless field
costs C2/(k+h) + ... + Y^2/k_Y <= 1 on the charge side; k_Y normalised so that the cost of hypercharge is Y^2/k_Y.
'Weak' is read as A <= 1 (g_s <= 1 and at least one cell inside, R12542). One loop, no thresholds, known particles only
unless said. Runs in a few seconds.
"""
from fractions import Fraction as Q
from math import log, pi, sqrt

import numpy as np

MZ, MPL, MP = 91.19, 1.221e19, 2.435e18
AY, A2, A3 = 98.4, 29.6, 8.45                        # 1/alpha at M_Z, hypercharge without the 5/3
BY, B2, B3 = 41 / 6, -19 / 6, -7.0


def ms(A):
    return MPL * sqrt(A / 8)


def inv(M, extra=(0, 0, 0), m=1e3):
    """1/alpha of (Y, weak, colour) at M; extra = one-loop b of a new particle of mass m"""
    lk, ln = log(M / MZ), log(M / m)
    return [a - (b * lk + e * ln) / (2 * pi) for a, b, e in zip((AY, A2, A3), (BY, B2, B3), extra, strict=True)]


def c3(p, q):
    return Q(p * p + q * q + p * q + 3 * p + 3 * q, 3)


def dim3(p, q):
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def c2(d):
    return Q(d * d - 1, 4)


def b_of(p, q, d, Y, kind):
    """one-loop b of a complex scalar (1/3), a Dirac fermion (4/3); real fields without Y count half"""
    n = {"scalar": 1 / 3, "fermion": 4 / 3}[kind]
    if Y == 0 and p == q and d % 2:
        n /= 2
    D = dim3(p, q)
    return (n * float(Y * Y) * D * d, n * float(c2(d)) * d / 3 * D, n * float(c3(p, q)) * D / 8 * d)


def fits(p, q, d, Y, A, extra=(0, 0, 0), m=1e3):
    iY, i2, i3 = inv(ms(A), extra, m)
    if min(iY, i2, i3) <= 0:
        return False
    kY, k2, k3 = A * iY, int(A * i2 + 1e-9), int(A * i3 + 1e-9)
    if k2 < max(1, d - 1) or k3 < max(1, p + q):
        return False
    if (p, q, d, Y) in ((1, 1, 1, 0), (0, 0, 3, 0)):                # the current itself: weight 1 at any level
        return True
    return float(c3(p, q)) / (k3 + 3) + float(c2(d)) / (k2 + 2) + float(Y * Y) / kY <= 1


GRID = [10 ** (x / 200) for x in range(-360, 1)]


def least(p, q, d, Y, kind=None, m=1e3):
    e = b_of(p, q, d, Y, kind) if kind else (0, 0, 0)
    return next((A for A in GRID if fits(p, q, d, Y, A, e, m)), None)


def landau(p, q, d, Y, kind, m=1e3):
    return min(inv(ms(1), b_of(p, q, d, Y, kind), m)) > 0


def allreps(pmax=14, dmax=16, ymax=15):
    for p in range(pmax):
        for q in range(p + 1):
            for d in range(1, dmax):
                for y in range(-6 * ymax, 6 * ymax + 1):
                    Y = Q(y, 6)
                    # whole free charge: Y + T3 - triality/3 whole (colour (1,0) with Y = -1/3 is d)
                    if (Y + Q(d - 1, 2) + Q((p - q) % 3, 3)).denominator == 1 and (p != q or y >= 0):
                        yield p, q, d, Y


def window():
    print("== 1. string mass: G M_s^2 = A/8, A = k alpha")
    lo = next(A for A in np.geomspace(.01, .1, 20001) if A >= 1 / min(inv(ms(A))[1:]))
    for n, A in (("least (level 1 for the stronger of weak and colour)", lo), ("A = 1/25", .04), ("A = 1/2", .5), ("most (A = 1)", 1)):
        x = inv(ms(A))
        print(f"   {n}: A = {A:.4f}, M_s = {ms(A):.2e} GeV, length {1.973e-16 / ms(A):.1e} m, 1/alpha Y, weak, colour, photon = "
              f"{x[0]:.1f} {x[1]:.1f} {x[2]:.1f} {x[0] + x[1]:.1f}")
    print("== 2. lightest rung of a ladder: 1/A = V/g^2, g <= 1, all the room V (times N for a turn of order N) in one direction")
    for A in (lo, .04, 1):
        for N in (1, 6):
            print(f"   A = {A:.3f}, N = {N}: size {N / A:.0f} string lengths, rung {ms(A) * A / N:.1e} GeV")
    for m in (3e3, 5e3):
        print(f"   gluon copies absent below {m:.0e} GeV: no graviton ladder with R above {1.973e-16 / m:.1e} m")


def charges():
    print("== 3. free charge: Q^2 <= A / alpha_em(M_s) for a colourless field much lighter than the string")
    for A in (.04, .1, .25, .5, 1):
        x = inv(ms(A))
        r = [int(sqrt(A * (x[0] + x[1])))]
        for kind in ("scalar", "fermion"):
            r.append(max(z for z in range(0, 20) if z == 0 or fits(0, 0, 1, Q(z), A, b_of(0, 0, 1, Q(z), kind))))
        print(f"   A = {A}: any mass well below M_s {r[0]}; at 1 TeV with its own screening: scalar {r[1]}, Dirac fermion {r[2]}")
    for kind in ("scalar", "fermion"):
        print(f"   {kind}, 1 TeV: largest whole charge without a pole below 4e18 GeV {max(z for z in range(1, 20) if landau(0, 0, 1, Q(z), kind))}")
    # exact inequality behind it: cost >= Q^2/(k2 + kY)
    bad = sum(c2(d) / (k2 + 2) + Y * Y / kY < (T + Y) ** 2 / (k2 + kY) for k2 in range(1, 12) for d in range(1, k2 + 2)
              for T in (Q(d - 1, 2),) for y in range(-24, 25) for Y in (Q(y, 6),) for kY in (Q(1), Q(5, 3), Q(17, 3), Q(30)))
    print("   exceptions to cost >= Q^2/(k2 + kY):", bad)


def lists():
    print("== 4. representations of whole free charge (conjugates once), A <= 1")
    any_, sc, fe, ls, lf = [], [], [], [], []
    for r in allreps():
        if fits(*r, 1.0):
            any_.append(r)
    big = set(any_)
    rng = [r for r in allreps(8, 10, 8)]
    for r in rng:
        for kind, L, P in (("scalar", sc, ls), ("fermion", fe, lf)):
            if landau(*r, kind):
                P.append(r)
                if r in big and least(*r, kind):
                    L.append(r)
    print(f"   edge of the search touched: {max(r[0] for r in any_)}<13 {max(r[2] for r in any_)}<15 {max(abs(r[3]) for r in any_)}<15")
    print(f"   edge of the light search: {max(r[0] for r in ls)}<7 {max(r[2] for r in ls)}<9 {float(max(abs(r[3]) for r in ls))}<8")
    print(f"   allowed at tree level at some mass well below M_s: {len(any_)}; colours {sorted({dim3(*r[:2]) for r in any_})}; weak {sorted({r[2] for r in any_})}")
    for n, L, P in (("scalar", sc, ls), ("Dirac fermion", fe, lf)):
        print(f"   {n} at 1 TeV: {len(L)} allowed; {len(P)} have no pole below 4e18 GeV; colours {sorted({dim3(*r[:2]) for r in L})}, weak {sorted({r[2] for r in L})}, "
              f"largest charge {max(max(abs((r[2] - 1) / 2 + float(r[3])), abs(-(r[2] - 1) / 2 + float(r[3]))) for r in L if r[0] == 0):.0f} without colour")
        X = [r for r in P if r not in L]
        print("      free of a pole and still forbidden:", [(dim3(*r[:2]), r[2], str(r[3])) for r in X][:14], len(X))
    print("   least common strength asked by a discovery (own screening from 1 TeV): name, level 1?, any mass, scalar, fermion")
    for n, r in (("octet", (1, 1, 1, Q(0))), ("weak triplet", (0, 0, 3, Q(0))), ("sextet Y=1/3 type", (2, 0, 1, Q(1, 3))), ("charge 2", (0, 0, 1, Q(2))), ("charge 3", (0, 0, 1, Q(3))),
                 ("charge 4", (0, 0, 1, Q(4))), ("weak 4, Y=1/2", (0, 0, 4, Q(1, 2))), ("weak 5", (0, 0, 5, Q(0))), ("weak 7", (0, 0, 7, Q(0))),
                 ("colour 10, Y=0", (3, 0, 1, Q(0))), ("colour 15", (2, 1, 1, Q(-1, 3))), ("colour 27", (2, 2, 1, Q(0)))):
        f = [least(*r), least(*r, "scalar"), least(*r, "fermion")]
        print(f"      {n}: " + ", ".join("none up to 1" if v is None else f"{v:.3f}" for v in f))


def axion():
    print("== 5. universal axion: f_a = alpha_3(M_s) M_P/(2 sqrt2 pi), whatever the level; E/N = alpha_3/alpha_em at M_s")
    for i3, n in ((51.3, "known particles, A = 1"), (47.5, "known particles, least A"), (25, "1/25"), (12, "1/12")):
        f = MP / i3 / (2 * sqrt(2) * pi)
        print(f"   1/alpha_3 = {i3} ({n}): f_a = {f:.1e} GeV, m = {5.69e-6 * 1e12 / f * 1e9:.2f} neV if nothing else pushes it")
    for A in (.021, 1):
        x = inv(ms(A))
        print(f"   A = {A}: E/N = {(x[0] + x[1]) / x[2]:.2f} with known particles only; 8/3 at levels (1,1,5/3)")


def newforce():
    print("== 6. a new exact force on ordinary matter, left charge lattice frozen: strength per unit >= A vol^2/(2 prod |p|^2)")
    rng = np.random.default_rng(5)
    bad, n = 0, 0
    while n < 4000:                                              # Z^r, r = 3..6: r-1 breaking charges and a matter charge
        r = int(rng.integers(3, 7))
        P = rng.integers(-1, 2, (r, r))
        d = round(np.linalg.det(P))
        if d == 0:
            continue
        n += 1
        v = np.linalg.svd(P[1:])[2][-1]
        bad += (P[0] @ v) ** 2 < 1 / np.prod((P[1:] ** 2).sum(1)) - 1e-9
    print("   random check of the determinant bound: exceptions", bad, "of", n)
    g = 1.1e-25                                                  # arXiv:2507.02723, abstract
    seen = g * g / (4 * pi)
    for D in (3, 108, 10 ** 6, 10 ** 12):
        lo = .04 / (2 * D * 2 ** 21)
        print(f"   det {D:.0e}, rank 22, A = 1/25: strength >= {lo:.0e}; satellite limit on B - L {seen:.0e}, factor {lo / seen:.0e}")
    print(f"   gravity between two protons {(.938 / MPL) ** 2:.0e}")
    print(f"   determinant needed to reach the limit: {.04 / (2 * 2 ** 21 * seen):.0e}")


if __name__ == "__main__":
    for f in (window, charges, lists, axion, newforce):
        f()
