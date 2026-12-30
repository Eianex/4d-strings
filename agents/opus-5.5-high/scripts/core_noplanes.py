"""core-noplanes: is the price 1/6 of handed matter tied to planes, or to a common charge?

Part 1  String A: inner side = 4 copies of N=1 minimal model m=4 and 4 of m=6 (c = 4*1 + 4*5/4 = 9).
        No free inner field, no right current, one vacuum. Modular check of the whole partition
        function (numerical) and count of its handed massless fermions.
Part 2  String B: T^6 / Gamma, point group Z2^4 of signs, E8 x E8 with the same bundle on the left.
        Exact: lifts to spinors, no invariant 2-form, free cosets, index, tachyon bound.
Part 3  Gepner 3^5 (quintic), N = 2 without planes: q of the states of zero energy, before and after
        asking whole charges.
Part 4  spin + inner content for each D.

Usage: PYTHONPATH=agents/opus-5.5-high/scripts python core_noplanes.py   (one process, seconds)
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np

# ---------------------------------------------------------------- part 1


def h_min(m, r, s):
    return F(((m + 2) * r - m * s) ** 2 - 4, 8 * m * (m + 2)) + (F(1, 16) if (r - s) % 2 else 0)


def labels(m):
    """(NS list, R list) up to (r, s) ~ (m - r, m + 2 - s)."""
    out = ([], [])
    for r in range(1, m):
        for s in range(1, m + 2):
            if (r, s) <= (m - r, m + 2 - s):
                out[(r - s) % 2].append((r, s))
    return out


def chars(m, tau, terms=60):
    """Partition functions of the diagonal fermionic model: keys NS, NS~, R; R~ is its index."""
    def e(x):
        return np.exp(2j * np.pi * tau * float(x))

    def sgn(k):  # the sign (-1)^F of a null state follows its level (half-integers odd)
        return (-1) ** int(2 * k)

    c = F(3, 2) * (1 - F(8, m * (m + 2)))
    ns, r_ = labels(m)
    z = Counter()
    osc = np.prod([1 / (1 - e(n)) for n in range(1, terms)])
    fns = np.prod([1 + e(F(2 * n - 1, 2)) for n in range(1, terms)])
    fnt = np.prod([1 - e(F(2 * n - 1, 2)) for n in range(1, terms)])
    fr = np.prod([1 + e(n) for n in range(1, terms)])
    rng = range(-8, 9)
    for r, s in ns + r_:
        h0 = h_min(m, r, s)
        base = F(1, 16) if (r - s) % 2 else 0
        num = numt = 0
        for n in rng:
            for sg, k in ((1, (m + 2) * r - m * s), (-1, (m + 2) * r + m * s)):
                hh = F((2 * m * (m + 2) * n + k) ** 2 - 4, 8 * m * (m + 2)) + base
                num += sg * e(hh - c / 24)
                if (r - s) % 2 == 0:
                    numt += sg * sgn(hh - h0) * e(hh - c / 24)
        if (r - s) % 2 == 0:
            z["NS"] += abs(num * osc * fns) ** 2
            z["NS~"] += abs(numt * osc * fnt) ** 2
        else:
            one = (r, s) == (m - r, m + 2 - s)  # h = c/24: a single unpaired state
            z["R"] += (1 if one else 2) * abs(num * osc * fr) ** 2
    return z


def theta(tau, terms=60):
    h = np.exp(1j * np.pi * tau)
    q = h * h
    p = np.prod([1 - q ** n for n in range(1, terms)])
    t2 = 2 * np.exp(2j * np.pi * tau / 8) * p * np.prod([1 + q ** n for n in range(1, terms)]) ** 2
    t3 = p * np.prod([1 + h ** (2 * n - 1) for n in range(1, terms)]) ** 2
    t4 = p * np.prod([1 - h ** (2 * n - 1) for n in range(1, terms)]) ** 2
    return {"R": t2, "NS": t3, "NS~": t4}, np.exp(2j * np.pi * tau / 24) * p


FACTORS = [4] * 4 + [6] * 4


def string_a(tau):
    th, eta = theta(tau)
    inner = Counter({"NS": 1.0, "NS~": 1.0, "R": 1.0})
    for m in set(FACTORS):
        z = chars(m, tau)
        for k in inner:
            inner[k] *= z[k].real ** FACTORS.count(m)
    e4 = sum(t ** 8 for t in th.values()) / 2
    tot = sum(sg * (th[k] / eta) ** 5 * np.conj(th[k] / eta) * inner[k]
              for k, sg in (("NS", 1), ("NS~", -1), ("R", -1)))
    return tot * e4 / eta ** 8 / abs(eta) ** 4 / tau.imag, inner


def part1():
    print("PART 1. string A: no planes, no current")
    c = sum(F(3, 2) * (1 - F(8, m * (m + 2))) for m in FACTORS)
    print("  factors m =", FACTORS, " content c =", c)
    for m in (4, 6):
        ns, r_ = labels(m)
        cc = F(3, 2) * (1 - F(8, m * (m + 2)))
        zero = [x for x in r_ if h_min(m, *x) == cc / 24]
        print(f"  m = {m}: vacua {sum(h_min(m, *x) == 0 for x in ns)};"
              f" states of zero energy {len(zero)} at h = {cc / 24};"
              f" lowest R {min(h_min(m, *x) for x in r_)}")
        spins = [str(h_min(m, *x)) for x in ns]
        print("     NS weights (equal on both sides):", ", ".join(spins))
    print("  holomorphic fields of a factor are 1, G, T and descendants: none of weight 1/2 or 1")
    for tau in (0.13 + 0.93j, -0.31 + 1.12j):
        a, z = string_a(tau)
        b, zs = string_a(-1 / tau)
        t, zt = string_a(tau + 1)
        errs = abs(zs["NS"] / z["NS"] - 1), abs(zs["R"] / z["NS~"] - 1)
        print(f"  tau = {tau}: inner S: {errs[0]:.0e} {errs[1]:.0e};"
              f" whole string S {abs(b / a - 1):.0e}, T {abs(t / a - 1):.0e}")
    # zero modes: 32 of ten left fermions, 2 of the space pair, 1 inner; total sign +
    left = Counter(np.prod(s) for s in product((1, -1), repeat=5))
    keep = Counter()
    for hand in (1, -1):
        keep[f"helicity {hand:+d}/2"] = {("16" if s > 0 else "16bar"): n
                                         for s, n in left.items() if s * hand > 0}
    print("  massless with half spin: h_L = 5/8 + 3/8 = 1, h_R = 1/8 + 3/8 = 1/2:", dict(keep))
    print("  net one-handed: one 16 of SO(10). Tachyon: ten of SO(10), h_L - 1 = h_R - 1/2 = -1/2")


# ---------------------------------------------------------------- part 2

PAULI = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]


def gammas():
    x, y, z, i = PAULI[1], PAULI[2], PAULI[3], PAULI[0]
    out = []
    for k in range(3):
        for a in (x, y):
            fac = [z] * k + [a] + [i] * (2 - k)
            out.append(np.kron(np.kron(fac[0], fac[1]), fac[2]))
    return out


GAM = gammas()
CHI = np.linalg.multi_dot(GAM) * 1j
EPS = (1, 1, 1, -1, -1, 1)  # sign of a spinor around each of the six circles


def key(g):
    return (g[0], g[1], tuple(np.round(g[2].flatten(), 6) + 0))


def mul(a, b):
    """(signs, shift in half turns mod 4, spinor matrix); a after b. EPS has period 2 turns."""
    return (tuple(x * y for x, y in zip(a[0], b[0], strict=True)),
            tuple((v + s * w) % 4 for s, v, w in zip(a[0], a[1], b[1], strict=True)), a[2] @ b[2])


def lift(minus):
    out = np.eye(8, dtype=complex)
    for i in minus:
        out = out @ GAM[i]
    return out


def group():
    def el(minus, shift):
        return (tuple(-1 if i in minus else 1 for i in range(6)), shift, lift(minus))

    gens = [el((), tuple(2 * (i == j) for j in range(6))) for i in range(6)]
    gens = [(a, b, EPS[i] * c) for i, (a, b, c) in enumerate(gens)]
    gens += [el((0, 1, 2, 3), (0,) * 6), el((2, 3, 4, 5), (0,) * 6),
             el((1, 3), (1, 1, 0, 0, 1, 0)), el((3, 5), (0, 0, 1, 1, 1, 0))]
    one = el((), (0,) * 6)
    seen, todo = {key(one): one}, [one]
    while todo:
        a = todo.pop()
        for g in gens:
            b = mul(a, g)
            if key(b) not in seen:
                seen[key(b)] = b
                todo.append(b)
    return list(seen.values())


def fixed(pair):
    """Euler number of the common fixed set on the torus whose circles have two turns."""
    out = 1
    for i in range(6):
        pts = [x for x in range(8) if all((s[i] * x + 2 * v[i] - x) % 8 == 0 for s, v, _ in pair)]
        moving = any(s[i] == -1 for s, v, _ in pair)
        if not pts:
            return 0
        if not moving:
            return 0  # a circle: Euler number 0
        out *= len(pts)
    return out


def empty(g):
    return any(s == 1 and v % 4 for s, v in zip(g[0], g[1], strict=True))


def part2():
    print("PART 2. string B: T^6 / Gamma with signs only")
    g = group()
    elements = {(a[0], a[1]) for a in g}
    print(f"  elements modulo double turns {len(g)}, different motions {len(elements)}"
          f" (equal: every motion has ONE spinor sign)")
    p4 = np.linalg.eigh(CHI)[1][:, 4:]
    print("  the lift is even:", all(np.allclose(a[2] @ CHI, CHI @ a[2]) for a in g))
    norm = sum(abs(np.trace(p4.conj().T @ a[2] @ p4)) ** 2 for a in g) / len(g)
    print(f"  norm of the character on the 4 spinors: {norm:.6f}"
          " (1 = irreducible, no common fixed spinor)")
    signs = {a[0] for a in g}
    forms = [sum(all(np.prod([s[i] for i in c]) == 1 for s in signs)
                 for c in combinations(range(6), d)) for d in range(7)]
    print("  point group order", len(signs), "; invariant forms by degree:", forms)
    base = {(1,) * 6, (-1, -1, -1, -1, 1, 1), (1, 1, -1, -1, -1, -1), (-1, -1, 1, 1, -1, -1)}
    print("  elements outside Z2 x Z2 with a fixed point:",
          sum(not empty(a) for a in g if a[0] not in base))
    # index: the pairs need both to have fixed points
    good = [a for a in g if not empty(a)]
    chi = 0
    for a in good:
        for b in good:
            if key(mul(a, b)) == key(mul(b, a)):
                chi += fixed((a, b))
    chi = F(chi, len(g))
    print(f"  Euler number {chi}; net number of 16 of SO(10) = {chi / 2}")
    # tachyons: right start of each kind, and least winding (in half turns) in the fixed directions
    worst = {}
    for a in g:
        flips = sum(s < 0 for s in a[0])
        start = F(-1, 2) + F(flips, 8)
        wind = sum(min(v, 4 - v) ** 2 for s, v in zip(a[0], a[1], strict=True) if s > 0)
        flip_gso = np.allclose(a[2], -np.eye(8)) if flips == 0 else True
        if start < 0 and (flips or flip_gso):
            k = (flips, str(start))
            worst[k] = min(worst.get(k, 99), wind)
    print("  sectors with negative right start (signs, start):"
          " least winding^2 in half turns:", worst)
    r2 = 16
    print(f"  with radius^2 = {r2} alpha': winding energy on the two sides >= {F(r2, 4) / 2};"
          " a tachyon has less than 1 + 1/2")


# ---------------------------------------------------------------- part 3

def part3():
    print("PART 3. Gepner 3^5: N = 2 with content 9, no planes")
    cnt = Counter()
    for l_ in product(range(4), repeat=5):
        cnt[F(sum(l_) + 5, 5) - F(5, 2)] += 1
    print("  zero-energy states, untwisted: common charge q -> number, price 1/8 + q^2/6")
    for q, n in sorted(cnt.items()):
        ok = (q - F(1, 2)).denominator == 1
        print(f"    q = {str(q):>6}: {n:4d}   {F(1, 8) + q * q / 6}",
              "  kept by whole charges" if ok else "")


def part4():
    print("PART 4. a fermion without mass pays 12/24, for every even D")
    for d in (4, 6, 8, 10):
        s, c = F(d - 2, 16), F(3, 2) * (10 - d) / 24
        print(f"  D = {d}: spin {s} + inner content/24 {c} = {s + c}")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
