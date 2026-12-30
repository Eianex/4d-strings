"""core-weakall: what must 'weak' mean in the law?  Exact sums, plus four orders of magnitude.

A. E8 on a two-dimensional interior: no net quark doublet and no net cubic colour, for any flux.
B. Which list of payers (two-forms) lets a quark doublet with balanced colour live in D = 8.
C. SO(32) as open strings (type I) on a two-torus: the content fits one payer.
D. Numbers: weak inside = weak outside times copies; the eleventh direction at strong coupling.
"""

import random
from fractions import Fraction as F
from itertools import combinations, product
from math import pi, sqrt

random.seed(13240)
OUT = []


def check(name, ok):
    OUT.append(ok)
    print(("ok   " if ok else "FAIL ") + name)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


# --- A. E8 ---------------------------------------------------------------------------------------
ROOTS = []
for i, j in combinations(range(8), 2):
    for s, t in product((1, -1), repeat=2):
        r = [F(0)] * 8
        r[i], r[j] = F(s), F(t)
        ROOTS.append(tuple(r))
for s in product((1, -1), repeat=8):
    if s.count(-1) % 2 == 0:
        ROOTS.append(tuple(F(x, 2) for x in s))
check("E8 has 240 roots", len(ROOTS) == 240)

ok5 = ok3 = True
for _ in range(20):
    q = [F(random.randint(-5, 5)) for _ in range(8)]
    x = [F(random.randint(-5, 5)) for _ in range(8)]
    s5 = sum(dot(a, q) * dot(a, x) ** 5 for a in ROOTS)
    s3 = sum(dot(a, q) * dot(a, x) ** 3 for a in ROOTS)
    ok5 &= s5 == 60 * dot(x, x) ** 2 * dot(x, q) / 2
    ok3 &= s3 == 36 * dot(x, x) * dot(x, q)
check("sum (a.Q)(a.x)^5 = 30 (x.x)^2 (x.Q), 20 random points", ok5)
check("sum (a.Q)(a.x)^3 = 36 (x.x) (x.Q), 20 random points", ok3)

# colour e1-e2, e2-e3; weak e4-e5; flux Q orthogonal to all of them
C1 = (1, -1, 0, 0, 0, 0, 0, 0)
C2 = (0, 1, -1, 0, 0, 0, 0, 0)
W = (0, 0, 0, 1, -1, 0, 0, 0)
nonzero_pieces = 0
okA = True
for _ in range(200):
    a, b = random.randint(-6, 6), random.randint(-6, 6)
    q = [F(a)] * 3 + [F(b)] * 2 + [F(random.randint(-6, 6)) for _ in range(3)]
    kinds = {}
    for r in ROOTS:
        lab = (dot(r, C1), dot(r, C2), abs(dot(r, W)))
        # highest weights: (1,0) triplet, (0,1) antitriplet; |weak| = 1 doublet, 0 singlet
        if dot(r, W) >= 0 and lab[:2] in ((1, 0), (0, 1)):
            kinds.setdefault(lab, []).append(dot(r, q))
    n_q = sum(kinds[(1, 0, 1)])  # net left (3,2); the (3bar,2) are the antiparticles
    n_t = sum(kinds[(1, 0, 0)])
    nonzero_pieces += any(kinds[(1, 0, 1)])
    okA &= n_q == 0 and 2 * n_q + n_t == 0
    okA &= sum(kinds[(0, 1, 1)]) == -n_q
check(f"E8: net (3,2) = 0 and net triplets = 0 in 200 fluxes, {nonzero_pieces} not all zero", okA)


# --- B. payers -----------------------------------------------------------------------------------
def rank(rows):
    rows = [[F(x) for x in r] for r in rows]
    rk = 0
    for c in range(len(rows[0])):
        p = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[rk], rows[p] = rows[p], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                f = rows[i][c] / rows[rk][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[rk], strict=True)]
        rk += 1
    return rk


def allowed(k3, k2, g):
    """Is there a with a.k3 = 0, a.g = 0 and a.k2 != 0?  Then D = 8 is open to the quark."""
    return rank([k3, g, k2]) > rank([k3, g])


# brute check of the criterion against an explicit search for a
okB = True
for n in (1, 2):
    for v in product(range(-1, 3), repeat=3 * n):
        k3, k2, g = v[:n], v[n : 2 * n], v[2 * n :]
        found = any(
            dot(a, k3) == 0 and dot(a, g) == 0 and dot(a, k2) != 0
            for a in product(range(-2, 3), repeat=n)
        )
        okB &= found == allowed(k3, k2, g)
check("criterion = explicit search, all small cases with 1 and 2 payers", okB)
check("one payer, felt by colour: closed", not allowed([1], [1], [0]))
check("one payer, felt by curvature only: closed too", not allowed([0], [1], [1]))
check("one payer felt by neither: open", allowed([0], [1], [0]))
check("two payers, sheets (1,0) and (0,1), no curvature term (R13085): open",
      allowed([1, 0], [0, 1], [0, 0]))
check("two payers, equal proportions: closed", not allowed([1, 2], [2, 4], [0, 0]))
check("two payers, colour and curvature independent: closed", not allowed([1, 0], [0, 1], [1, 1]))


# --- C. type I on a two-torus --------------------------------------------------------------------
def type_one(stacks):
    """stacks: (N, m) with one wrapping, 2 sum N = 32.  Returns index sums for stack 0 (colour)
    and stack 1 (weak): cubic colour index, net (3,2)."""
    n0, m0 = stacks[0]
    cubic = (n0 - 4) * 2 * m0  # antisymmetric with its image
    for n, m in stacks[1:]:
        cubic += n * ((m0 - m) + (m0 + m))
    m1 = stacks[1][1]
    return cubic, (m0 - m1) + (m0 + m1)


okC = True
for _ in range(200):
    parts = [3, 2] + [1] * 11
    st = [(n, random.randint(-4, 4)) for n in parts]
    cubic, quarks = type_one(st)
    okC &= cubic == 24 * st[0][1] and quarks == 2 * st[0][1] and cubic == 12 * quarks
check("type I: net colour index = 24 m and net (3,2) = 2 m, so 12 per doublet, 200 fluxes", okC)

# --- D. numbers ----------------------------------------------------------------------------------
print("\nD1. copies below the string mass, 1/alpha = v / g_s^2, v in cells (2 pi)^6 alpha'^3")
c = pi**3 / 6
print(f"    N = (pi^3/6) v = {c:.2f} v, so alpha N = {c:.2f} g_s^2: copies carry the rest")
for ia in (12, 25, 50):
    print(f"    1/alpha = {ia}: g_s = 1 at v = {ia}, N = {c * ia:.0f}; g_s = 10 at v = {100 * ia}")

print("\nD2. eleven dimensions, hep-th/9602070 (1.13)")
print("    G = k2/(16 pi^2 V rho), a = (4 pi k2)^(2/3)/(2 V)")
G = 1 / 1.221e19**2
M = 1 / 1.97327e-16  # 1 metre in 1/GeV
for ia in (12, 25, 50):
    a = 1 / ia

    def rho_of(mv, a=a):
        v = mv**-6
        return (2 * a * v) ** 1.5 / (4 * pi) / (16 * pi**2 * v * G)

    # rho = C mv^-3
    cc = rho_of(1.0)
    mv = (cc / (30e-6 * M)) ** (1 / 3)
    crit = a / (4 * pi * sqrt(G))
    print(f"    1/alpha = {ia}: rho = 30 um asks V^(-1/6) = {mv:.1e} GeV; at V^(-1/6) = 2e16 GeV "
          f"1/rho = {1 / rho_of(2e16):.1e} GeV; unequal halves ask V^(-1/6) >~ {crit:.1e} GeV")

print(f"\n{sum(OUT)} of {len(OUT)} checks pass")
