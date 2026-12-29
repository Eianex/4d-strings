# ruff: noqa: E501, E741
r"""Orders with the ceiling of 2 x 3, the weight of the fixed points and what moves it  (report core-tension.md)

tension: one-loop energy of the pairs of primitive order, which no internal size or field without turn can change.
orders : superstring on the right, all six inner directions turned alike on both sides, shifts of E8 x E8, one operation of order N.
         Which strings have every turned left class at zero or above?
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_tension.py [orders|tension]
"""
import itertools
import sys
from fractions import Fraction as Q

import numpy as np

MARK = (1, 2, 3, 4, 5, 6, 4, 2, 3)
ROOT = np.array([v for v in itertools.product((-2, 0, 2), repeat=8) if sum(map(abs, v)) == 4]
                + [v for v in itertools.product((-1, 1), repeat=8) if v.count(-1) % 2 == 0])      # twice the roots


def simple():
    """Bourbaki simple roots, twice; the marks of the highest root are 2, 3, 4, 6, 5, 4, 3, 2"""
    a = [(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)]
    a += [tuple(-2 if j == i else 2 if j == i + 1 else 0 for j in range(8)) for i in range(6)]
    return np.array(a), (2, 3, 4, 6, 5, 4, 3, 2)


def reduce(x, n):
    """shortest vector of x / n + E8, times 2 n (x integer, in units 1/(2n))"""
    x = np.array(x)
    while True:
        p = ROOT @ x                    # = 4 n (root . x)
        i = p.argmax()
        if p[i] <= 4 * n:
            return x
        x = x - n * ROOT[i]


def classes(n):
    """all elements of E8 with g^n = 1: list of (Kac labels, V in units 1/(2n), energies |kV|^2/2 for k = 0..n-1, number of roots left)"""
    a, m = simple()
    w = np.rint(np.linalg.inv(a / 2.).T * 2).astype(int)               # twice the fundamental weights
    out = []

    def rec(i, left, s):
        if i == 8:
            v = np.array(s) @ w
            e = [Q(int((y := reduce(k * v, n)) @ y), 8 * n * n) for k in range(n)]
            keep = int(((ROOT @ v) % (4 * n) == 0).sum())
            out.append(((left, *s), v, e, keep))
            return
        for x in range(left // m[i] + 1):
            rec(i + 1, left - x * m[i], (*s, x))
    rec(0, n, ())
    return out


TURN = {6: [(1, 1, 1), (2, 2, 2), (1, 1, 2), (1, 2, 3), (1, 2, 2), (1, 1, 3), (1, 3, 3), (2, 2, 3), (2, 3, 3)],
        8: [(1, 3, 2), (1, 3, 4), (2, 2, 2), (2, 2, 4), (2, 4, 4), (4, 4, 4)],
        9: [(1, 2, 4), (3, 3, 3)], 4: [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)], 3: [(1, 1, 1)], 7: [(1, 2, 4)]}


def lifts(n, t):
    """the two lifts to spinors (t and t + a full turn), those with g^n = 1 on spinors; the spinor phases of one handedness in 1/(2n)"""
    for add in (0, n):
        v = (t[0] + add, *t[1:])
        if sum(v) % 2 == 0:
            plus = sorted((a * v[0] + b * v[1] + a * b * v[2]) // 2 % n for a in (1, -1) for b in (1, -1))
            yield v, plus


def floor_left(n, t, k):
    s = Q(-1)
    for x in t:
        y = Q(k * x % n, n)
        s += y * (1 - y) / 2
    return s


def orders(ns=(3, 4, 6, 7, 8, 9), show=6):
    for n in ns:
        cl = classes(n)
        print(f"\norder {n}: {len(cl)} elements of E8 with g^{n} = 1")
        for t in TURN[n]:
            for v, plus in lifts(n, t):
                fl = [floor_left(n, t, k) for k in range(n)]
                need = Q(sum(x * x for x in v), 2 * n * n)
                good, match, best = [], 0, None
                for i, a in enumerate(cl):
                    for b in cl[i:]:
                        lv = Q(int(a[1] @ a[1] + b[1] @ b[1]), 8 * n * n) - need
                        if (n * lv).denominator != 1:
                            continue
                        match += 1
                        e = [fl[k] + a[2][k] + b[2][k] for k in range(1, n)]
                        lo = min(e)
                        best = lo if best is None else max(best, lo)
                        if lo >= 0:
                            good.append((a, b, e))
                susy = 0 in plus
                sign = any(all(k * x % n == 0 for x in v) and k * plus[0] % n == n // 2 for k in range(1, n)) if n % 2 == 0 else False
                print(f"  turn {v}/{n}  spinor phases {plus}/{n}  supersymmetry {susy}  pure sign is a power {sign}  handed matter {sorted(plus) != sorted(-x % n for x in plus)}"
                      f"  level-matched pairs {match}  nothing below zero {len(good)}  best lowest class {best}")
                for a, b, e in good[:show]:
                    print("      ", a[0], b[0], "roots left", a[3], b[3], "energies", [str(x) for x in e])


LD, CD = np.longdouble, np.clongdouble
PI = LD("3.14159265358979323846264338327950288")
UNIT = -LD(1) / 2 / (2 * PI)**4                 # V = UNIT x int_F d^2tau / tau2^3 Z, in units of M_s^4 (bosons count +)
# order: (turn with its lift, Kac labels of the two E8, eta quotient of the left trace, eta quotient of the right trace up to a number)
CASE = {
    "(2,2,2)/4, pure sign x half": (4, (2, 2, 2), (0, 0, 0, 0, 0, 0, 1, 0, 0), (1, 0, 1, 0, 0, 0, 0, 0, 0), {2: 14, 1: -4, 4: -12}, {1: 4, 4: 4, 2: -10}),
    "M50, (2,2,2)/6, pure sign x third": (6, (2, 2, 2), (0, 0, 0, 1, 0, 0, 0, 0, 1), (0, 0, 0, 1, 0, 0, 0, 0, 1), {2: 2, 3: 3, 1: -1, 6: -6}, {1: 2, 6: 3, 2: -1, 3: -6}),
    "second left side, (2,2,2)/6": (6, (2, 2, 2), (1, 0, 0, 0, 0, 1, 0, 0, 0), (0, 1, 0, 0, 0, 0, 1, 0, 0), {2: 2, 3: 3, 1: -1, 6: -6}, {1: 2, 6: 3, 2: -1, 3: -6}),
    "(7,1,2)/6": (6, (7, 1, 2), (0, 0, 0, 0, 1, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0, 0, 0, 1), {2: 2, 3: 3, 1: -1, 6: -6}, {3: 2, 2: 3, 6: -1, 1: -6}),
    "(8,3,3)/6": (6, (8, 3, 3), (1, 0, 0, 0, 0, 1, 0, 0, 0), (0, 0, 1, 0, 0, 0, 0, 1, 0), {2: 2, 3: 3, 1: -1, 6: -6}, {6: 2, 1: 3, 3: -1, 2: -6}),
    "(2,3,3)/6": (6, (2, 3, 3), (1, 0, 0, 0, 0, 1, 0, 0, 0), (0, 0, 1, 0, 0, 0, 0, 1, 0), {2: 2, 3: 3, 1: -1, 6: -6}, {6: 2, 1: 3, 3: -1, 2: -6}),
    "(9,3,2)/8": (8, (9, 3, 2), (0, 0, 0, 0, 1, 0, 0, 0, 1), (0, 0, 0, 1, 0, 0, 1, 0, 0), {4: 2, 8: -4}, {2: 2, 1: -4}),
    "(10,2,4)/9": (9, (10, 2, 4), (0, 0, 0, 0, 1, 0, 0, 1, 0), (0, 0, 0, 0, 1, 0, 0, 1, 0), {3: 1, 9: -3}, {3: 1, 1: -3}),
}


def eta(t):
    t = np.array(t, CD)
    ph = np.ones(t.shape, CD)
    for _ in range(80):
        n = np.round(t.real)
        t = t - n
        ph = ph * np.exp(1j * PI * n / 12)
        k = np.abs(t) < LD(.9999)
        if not k.any():
            break
        ph[k] /= np.sqrt(-1j * t[k])
        t[k] = -1 / t[k]
    q = np.exp(2j * PI * t)
    s = 1 + sum((-1)**k * (q**(k * (3 * k - 1) // 2) + q**(k * (3 * k + 1) // 2)) for k in range(1, 7))
    return ph * np.exp(1j * PI * t / 12) * s


def quot(r, t):
    out = np.ones(np.shape(t), CD)
    for d, x in r.items():
        out = out * eta(d * t)**x
    return out


def theta(t, v, half, alt):
    """sum over n of (-1)^(alt n) q^((n + half)^2 / 2) exp(2 pi i v (n + half))"""
    n = np.arange(-14, 14) + half
    return np.exp(1j * PI * np.multiply.outer(t, n**2) + 2j * PI * v * n) @ ((-1.)**(alt * np.arange(-14, 14)))


def turned(t, x):
    """two bosons turned by x, trace with the vacuum at one"""
    q, z = np.exp(2j * PI * t), np.exp(2j * PI * x)
    return np.exp(-1j * PI * t / 6) / np.prod([(1 - z * q**k) * (1 - q**k / z) for k in range(1, 60)], 0)


def blocks(name, t):
    """left and right traces of g (the pair 0, g) from the lattice sums"""
    n, turn, a, b, _, _ = CASE[name]
    lab = {c[0]: c[1] for c in classes(n)}
    lf = np.ones(t.shape, CD) / eta(t)**18
    for k in (a, b):
        v = lab[k] / LD(2 * n)
        lf = lf * sum(np.prod([theta(t, x, h, alt) for x in v], 0) for h in (0, .5) for alt in (0, 1)) / 2
    v = [LD(0), *(LD(x) / n for x in turn)]
    vec = np.prod([theta(t, x, 0, 0) for x in v], 0) - np.prod([theta(t, x, 0, 1) for x in v], 0)
    spi = np.prod([theta(t, x, .5, 0) for x in v], 0)
    rt = (vec - spi) / 2 / eta(t)**6
    for x in turn:
        o = turned(t, LD(x) / n)
        lf, rt = lf * o, rt * o
    return lf, rt


def coset(n):
    out = []
    for c in range(n + 1):
        for d in range(-n, n + 1):
            if np.gcd(c, d) == 1 and (c or d > 0) and all((c * y - d * x) % n for x, y in out):
                out.append((c, d))
    return [next((a, b, c, d) for a in range(-2 * n, 2 * n) for b in range(-2 * n, 2 * n) if a * d - b * c == 1) for c, d in out]


def weight(n, left, right, nodes=40):
    """int over the domain of Gamma0(n) of d^2tau tau2^-3 left conj(right), tau1 first"""
    cos = coset(n)

    def f(t):
        out = 0
        for a, b, c, d in cos:
            s = (a * t + b) / (c * t + d)
            out = out + quot(left, s) * np.conj(quot(right, s)) / s.imag
        return out
    x, w = np.polynomial.legendre.leggauss(nodes)
    x, w = x.astype(LD), w.astype(LD)
    t1 = x / 2
    lo = np.sqrt(1 - t1**2)
    t2 = lo[:, None] + (x[None] + 1) / 2 * (1 - lo[:, None])
    cap = np.einsum("i,ij,ij->", w / 2, w / 2 * (1 - lo[:, None]) / t2**2, f(t1[:, None] + 1j * t2))
    line = np.arange(96).astype(LD) / 96
    tail, y = 0, None
    for u, v in ((1, 2), (2, 3.5), (3.5, 6), (6, 9)):
        y = u + (x + 1) / 2 * (v - u)
        m = f(line[:, None] + 1j * y[None]).mean(0) * y
        tail += (m / y**3 * w / 2 * (v - u)).sum()
    end = m[-1]
    return complex(cap + tail + end / 162), complex(end), len(cos)


def tension(only=""):
    t = np.array([.13 + .81j, -.31 + 1.2j, .4 + .75j], CD)
    for name, (n, _, _, _, le, ri) in CASE.items():
        if only not in name:
            continue
        a, b = blocks(name, t)
        ra, rb = a / quot(le, t), b / quot(ri, t)
        phi = sum(np.gcd(k, n) == 1 for k in range(n))
        z, end, idx = weight(n, le, ri)
        c = complex(rb[0]).real
        print(f"{name}: left/eta quotient {np.round(ra.astype(complex), 10)}  right/eta quotient {np.round(rb.astype(complex), 10)}  index {idx}")
        print(f"     integral {z:.10f}  massless constant {end:.6f}   V of the pairs of order {n} = {float(UNIT * phi / n * c * LD(z.real)):+.9f} M_s^4")


if __name__ == "__main__":
    f = sys.argv[1] if len(sys.argv) > 1 else "orders"
    globals()[f](*[eval(x) for x in sys.argv[2:]])
