"""core-review20: sign with which the two-index field reads the levels of the two sides (R15380-3).

Exact fractions. It checks numbers and signs, not the lemmas.
Author: opus-5.5-high (Opus 5.6), 2026-12-31.  Run: python core_review20.py [output file]
"""

import sys
from fractions import Fraction as F
from itertools import product

OUT = []


def say(*a):
    OUT.append(" ".join(str(x) for x in a))


# --- 1. Three closed strings: one of the graviton family and two gluons ------------------------
# Split signature (4,4): null momenta with k1.k2 = 0 that are not parallel exist over the rationals.
G = [1] * 4 + [-1] * 4


def dot(a, b):
    return sum(g * x * y for g, x, y in zip(G, a, b, strict=True))


def add(a, b, s=1):
    return [x + s * y for x, y in zip(a, b, strict=True)]


def e(i, *rest):
    v = [F(0)] * 8
    for j in (i, *rest):
        v[j] += 1
    return v


def three(k1, k2, e1, e2):
    """Side that carries the vector index of both gluons: T with a free index."""
    k3 = [-x for x in add(k1, k2)]
    a, b, c = dot(e1, e2), dot(e1, add(k2, k3, -1)), dot(e2, add(k3, k1, -1))
    return [a * x + b * y + c * z for x, y, z in zip(add(k1, k2, -1), e2, e1, strict=True)]


def amplitude(z, k1, k2, e1, e2, side, level):
    """Gluons made of a current of `side`: that side gives level * k1, the other one gives T."""
    t = three(k1, k2, e1, e2)
    left, right = (k1, t) if side == "left" else (t, k1)
    return level * sum(
        z[m][n] * G[m] * G[n] * left[m] * right[n] for m, n in product(range(8), repeat=2)
    )


def part1():
    k1, k2 = e(0, 4), e(1, 5)
    e1, e2 = e(1, 2), e(0, 3)
    k3 = [-x for x in add(k1, k2)]
    assert dot(k1, k1) == dot(k2, k2) == dot(k1, k2) == dot(e1, k1) == dot(e2, k2) == 0
    # transverse polarisations of the third string: products of vectors orthogonal to k3
    u, v = add(e(0), e(1), -1), e(3)
    assert dot(u, k3) == dot(v, k3) == 0
    sym = [[u[m] * v[n] + v[m] * u[n] for n in range(8)] for m in range(8)]
    anti = [[u[m] * v[n] - v[m] * u[n] for n in range(8)] for m in range(8)]
    say("1. Three strings: X + gluon + gluon, gluons from a current of one side, level 1")
    for name, z in (("graviton or dilaton (symmetric)", sym), ("two-index field (antisym.)", anti)):
        a, b = (amplitude(z, k1, k2, e1, e2, s, 1) for s in ("left", "right"))
        say(f"   {name}: left {a}, right {b}, ratio {b / a if a else 'zero'}")
        assert a != 0 and b == (a if z is sym else -a)
    # gauge checks: moving a gluon polarisation along its momentum changes nothing
    for s in ("left", "right"):
        assert amplitude(anti, k1, k2, k1, e2, s, 1) == 0
        assert amplitude(anti, k1, k2, e1, k2, s, 1) == 0
    say("   gauge checks: zero for a pure change of either gluon")


# --- 2. Circle at the special radius: SU(2) on the left, SU(2) on the right ---------------------
def part2():
    say("2. Circle: H = dB - (A1 dA2 + A2 dA1)/2, A1 from the metric, A2 from B")
    say("   A1 = (L + R)/r, A2 = (L - R)/r, r^2 = 2: coefficient of L dL, R dR, L dR:")
    eta = [[F(0), F(1)], [F(1), F(0)]]
    c = [[F(1), F(1)], [F(1), F(-1)]]  # columns L, R; the factor 1/r^2 = 1/2 is put below
    m = [
        [sum(c[i][a] * eta[i][j] * c[j][b] for i in (0, 1) for j in (0, 1)) / 2 for b in (0, 1)]
        for a in (0, 1)
    ]
    say("  ", m[0][0], m[1][1], m[0][1])
    assert (m[0][0], m[1][1], m[0][1]) == (1, -1, 0)
    say("   both turned together (L = R): total", m[0][0] + m[1][1] + 2 * m[0][1])
    say("   charges of the carriers (n, w) -> (left, right) = (n + w, n - w):")
    for n, w in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
        left, right = n + w, n - w
        assert left**2 - right**2 == 4 * n * w and 0 in (left, right)
        say(f"   n={n:2d} w={w:2d}: left {left:2d}, right {right:2d}; L^2 - R^2 = {4 * n * w}")


# --- 3. D = 8, known string with the own spin on one side and the forces on the other -----------
def loop(fields):
    """tr C^3 times (tr C^2, tr W^2, p1); fields = (number, colour sign, weak dimension)."""
    net = sum(n * s * d for n, s, d in fields)
    weak = sum(n * s for n, s, d in fields if d == 2)
    return F(5, 6) * F(net, 120), F(weak * 10, 120), F(-net, 6 * 24)


def part3():
    say("3. D = 8, tr C^3 times (tr C^2, tr W^2, p1)")
    so32 = loop([(2, 1, 2), (22, 1, 1), (2, -1, 1)])
    say("   SO(32) with colour flux, 2(3,2) + 22(3,1) + 2(3b,1):", *so32)
    a = so32[0]
    say("   divided by the first: (+1, +1, -1): colour and weak left, own spin right ->",
        *[x / a for x in so32])
    assert [x / a for x in so32] == [1, 1, -1]
    fam = loop([(1, 1, 2), (2, -1, 1)])
    say("   one family of our quarks:", *fam)
    assert fam == (0, F(1, 12), 0)
    say("   to be paid by alpha x (colour level L - R, weak level, own spin level L - R)")
    for name, kl, kr in (("24 + 12", 0, 1), ("12 + 12", 1, 1), ("24 + 24", 0, 0)):
        d = kl - kr
        say(f"   {name}: own spin level {kl} - {kr} = {d}:",
            "alpha = 0, 1/12 unpaid" if d else "says nothing about alpha")


# --- 4. When would colour cancel between the two sides? -----------------------------------------
def part4():
    say("4. Colour on both sides, D = 8, 24 + 12: rooms 18 and 3; a light octet on the side of 12")
    say("   asks level >= 3, that is content >= 4")
    for k in range(1, 6):
        c, w = F(8 * k, k + 3), F(3, k + 3)
        say(f"   level {k}: content {c}, weight on the side of 12 {w},",
            "light" if w <= F(1, 2) else "heavy", "| fits in 18:", c <= 18, "| fits in 3:", c <= 3)
        assert not (w <= F(1, 2) and c <= 3)
    say("   equal levels k - k = 0 would pay the sum: '4 > 3' forbids exactly this")


# --- 5. Two-index fields of two sides of 12 in D = 8 ---------------------------------------------
def part5():
    say("5. Massless two-index fields, D = 8, six directions across")
    say("   24 + 12: position x partner, one")
    say("   12 + 12: partner x partner, one; and spin 1/2 x spin 1/2 when the interior allows it:")
    # weights of the two spinors of so(6): signs with even or odd number of minus
    sp = {p: [s for s in product((1, -1), repeat=3) if (s[0] * s[1] * s[2] == 1) == (p == "4")]
          for p in ("4", "4b")}
    for a, b in (("4", "4"), ("4", "4b")):
        w = [tuple((x + y) // 2 for x, y in zip(s, t, strict=True)) for s in sp[a] for t in sp[b]]
        two = sum(1 for x in w if sorted(map(abs, x)) == [0, 1, 1])
        one = sum(1 for x in w if sorted(map(abs, x)) == [0, 0, 1])
        three_ = sum(1 for x in w if sorted(map(abs, x)) == [1, 1, 1])
        say(f"   {a} x {b}: 16 states, with weights of size 1,1,0: {two}; 1,0,0: {one};",
            f"1,1,1: {three_}; 0: {w.count((0, 0, 0))}")
    say("   the twelve weights (1,1,0) with three zeros are the 15, a two-index field")


if __name__ == "__main__":
    for part in (part1, part2, part3, part4, part5):
        part()
    text = "\n".join(OUT) + "\n"
    print(text, end="")
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as f:
            f.write(text)
