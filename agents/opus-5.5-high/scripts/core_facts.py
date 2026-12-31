"""core-facts: which reading of the quark facts survives in which D. Exact, under a second.

1. Hand: spinor weights of SO(D-2) (fast quark) and SO(D-1) (quark at rest), and three readings.
2. Colour: the D = 8 sums for any matter, and what "only 3 and 3bar" is needed for.
3. Numbers: colours from W decays, sextets in gluon fusion, light W against the string.
"""

from fractions import Fraction as Fr
from itertools import product
from math import pi, sqrt


def hands(n):
    """Spinors of SO(n) as sets of weights (signs of the turn in each plane)."""
    w = list(product((1, -1), repeat=n // 2))
    if n % 2 or n == 0:
        return [set(w)]
    out = {1: set(), -1: set()}
    for s in w:
        p = 1
        for x in s:
            p *= x
        out[p].add(s)
    return [out[1], out[-1]]


def anti(rep):
    return {tuple(-x for x in s) for s in rep}


print("1. HAND. The W feels a quark of hand H. n = D - 2 directions across the flight.")
print("   D planes | one plane: sides seen | mirror half possible | antiquark of same hand felt")
passes = {k: [] for k in ("one plane", "mirror half", "whole table", "at rest")}
for D in range(4, 13):
    reps = hands(D - 2)
    H = reps[0]
    sides = {s[0] for s in H}
    mirror = len(reps) == 2
    same = anti(H) == H
    if len(sides) == 1:
        passes["one plane"].append(D)
    if mirror:
        passes["mirror half"].append(D)
    if mirror and not same:
        passes["whole table"].append(D)
    rest = hands(D - 1)
    # the mass sign that goes with the antiparticle swaps the two spinors once more (R14961)
    if len(rest) == 2 and anti(rest[0]) == rest[0]:
        passes["at rest"].append(D)
    print(f"   {D:2d}   {(D - 2) // 2}    | {len(sides)} | {mirror} | {same}")
for k, v in passes.items():
    print(f"   reading '{k}': D = {v}")
print("\n2. COLOUR IN D = 8. (cubic index A, quintic traces odd; A(3) = 1, A(6) = 7, A(8) = 0)")
A = {"3": 1, "3b": -1, "6": 7, "6b": -7, "8": 0}
DIM = {"3": 3, "3b": 3, "6": 6, "6b": 6, "8": 8}
T = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}


def weights(c):
    f = [(Fr(1, 2), Fr(1, 6)), (Fr(-1, 2), Fr(1, 6)), (Fr(0), Fr(-1, 3))]
    if c == "8":
        return [(a[0] - b[0], a[1] - b[1]) for a in f for b in f][1:]
    if c[0] == "3":
        r = f
    else:
        r = [(f[i][0] + f[j][0], f[i][1] + f[j][1]) for i in range(3) for j in range(i, 3)]
    return [(-a, -b) for a, b in r] if c.endswith("b") else r


def power(c, k, x):
    return sum((a * x[0] + b * x[1]) ** k for a, b in weights(c))


X = (Fr(2), Fr(3))
for c, a in A.items():
    assert power(c, 3, X) == a * power("3", 3, X)


def sums(m):
    c5 = sum(n * w * power(c, 5, X) for n, c, w in m)
    c3 = sum(n * w * power(c, 3, X) for n, c, w in m)
    c3w2 = sum(n * A[c] * T[w] for n, c, w in m)
    return c5, c3, c3w2


cases = {
    "one family": [(1, "3", 2), (2, "3b", 1)],
    "R8304: (3b,3) feels the W": [(4, "3", 2), (1, "3b", 3), (5, "3b", 1)],
    "sextet that feels the W": [(7, "3", 2), (14, "3b", 1), (1, "6b", 2), (2, "6", 1)],
    "sextet without the W": [(1, "3", 2), (5, "3", 1), (1, "6b", 1)],
}
for k, m in cases.items():
    q = {c: sum(n * w * s for n, cc, w in m for s in [(cc == c) - (cc == c + "b")]) for c in "36"}
    antiq = any(c == "3b" and w > 1 for _, c, w in m)
    print(f"   {k}: colour^5, colour^3, colour^3 weak^2 = {[str(x) for x in sums(m)]};")
    print(f"      net 3 and 6: {q}; an antiquark feels the W: {antiq}")

print("\n3. NUMBERS")
B, al = 0.6741, 0.118
nc = 1.5 * B / (1 - B) / (1 + al / pi)
print(f"   colours from W -> hadrons (67.41 +- 0.27 %): {nc:.2f}")
for n in (2, 3, 4):
    print(f"   SU({n}): C_A = {n}, C_F = {(n * n - 1) / (2 * n):.2f}   (seen 2.89(21), 1.30(9))")
print("   Sp(4): C_A = 3, C_F = 1.25: the two factors alone do not exclude it; 4 colours do")
amp = 1 + 2 * 5
print(f"   handed doublet of sextets, gg -> H amplitude over top: {amp}, seen 0.95(7)")
r2 = 0.009
print(f"   right over left coupling of the W to quarks: < {sqrt(r2):.3f}")
Ab = 0.901
print(f"   b quark, right over left Z coupling squared: {(1 - Ab) / (1 + Ab):.3f}, not zero")
c = 3 / (12 * (2 * pi) ** 4)
g = sqrt(4 * pi / 25)
mW, MPl = 80.4, 2.435e18
print(f"   needed m_W / M_s < c g^5 = {c * g**5:.1e}, so M_s > {mW / (c * g**5):.1e} GeV")
print(f"   seen: M_s > 7.9e3 GeV, m_W / M_s < {mW / 7.9e3:.1e}")
for ia in (25, 50):
    gg = sqrt(4 * pi / ia)
    print(f"   closed string, 1/alpha = {ia}: M_s = g M_Pl / sqrt 2 = {gg * MPl / sqrt(2):.1e} GeV")
v = 246.0
print(f"   at fixed Higgs value the margin ends at g = {(v / 2 / 8.6e17 / c) ** 0.25:.0e}")
