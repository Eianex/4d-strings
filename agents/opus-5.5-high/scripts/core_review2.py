"""core-review2: exact sums behind the sentence of the law, own code.

u = tr C^2, v = tr C^3 (colour, 3), w = tr W^2 (doublet), p1, p2 = Pontryagin classes, X = a charge.
A left fermion in D dimensions gives the degree D/2 + 1 part of ch(F) A-roof
(F has degree 1, p1 degree 2).
STATUS: symbolic, exact. Report: agents/opus-5.5-high/reports/core-review2.md
"""

from itertools import combinations_with_replacement

import sympy as sp

a, b, s, X, t, u, v, w, p1, p2 = sp.symbols("a b s X t u v w p1 p2")
NMAX = 9
THREE = [a, b, -a - b]
SIX = [x + y for x, y in combinations_with_replacement(THREE, 2)]
REPS = {"1": [0], "3": THREE, "3b": [-x for x in THREE], "6": SIX, "6b": [-x for x in SIX]}
WEAK = {1: [0], 2: [s, -s]}
AROOF = [1, 0, -p1 / 24, 0, (7 * p1**2 - 4 * p2) / 5760]
U, V, W = a**2 + b**2 + (a + b) ** 2, a**3 + b**3 - (a + b) ** 3, 2 * s**2


def ch(n, col, weak, q=0):
    return sum((x + y + q) ** n for x in REPS[col] for y in WEAK[weak]) / sp.factorial(n)


def form(dim, matter):
    """matter: list of (number, colour, weak, charge), all left-handed."""
    n = dim // 2 + 1
    return sp.expand(
        sum(
            m * ch(n - g, c, k, q) * AROOF[g] for m, c, k, q in matter for g in range(min(n, 4) + 1)
        )
    )


def same(expr, invariant):
    return sp.expand(expr - invariant.subs({u: U, v: V, w: W}, simultaneous=True)) == 0


def pays(form_inv, k3=1, k2=1):
    """Is the form divisible by p1 - k3 u - k2 w?"""
    return sp.expand(form_inv.subs(p1, k3 * u + k2 * w)) == 0


checks = []


def check(name, ok):
    checks.append(bool(ok))
    print(("ok   " if ok else "FAIL ") + name)


# conventions: tr F^2 = 2 a^2 + ..., so X4 is proportional to p1 - k3 u - k2 w
quark = [(1, "3", 2, 0), (2, "3b", 1, 0)]
check("D=4: one quark family gives zero", form(4, quark) == 0)
check("D=8: it gives v w / 12", same(form(8, quark), v * w / 12))
k2, k3 = sp.symbols("k2 k3", positive=True)
al = sp.symbols("alpha")
rest = sp.Poly(sp.expand((p1 - k3 * u - k2 * w) * al * v - v * w / 12), u, v, w, p1)
check(
    "D=8: no alpha pays it at any positive levels", sp.solve(rest.coeffs(), [al], dict=True) == []
)

i12 = v * w * (u + w - p1) / 288
check("D=12: it gives v w (u + w - p1) / 288", same(form(12, quark), i12))
check("D=12: one two-form pays it at levels 1 and 1", pays(i12))
check("D=12: not at level k3 = 2", not pays(i12, k3=2))
f16 = form(16, quark)
pure = sp.expand(f16.coeff(p2, 1))
check("D=16: the p2 part is -v w / 17280, unpaid", same(pure, -v * w / 17280))

sext = [(7, "3", 2, 0), (14, "3b", 1, 0), (1, "6b", 2, 0), (2, "6", 1, 0)]
check("D=8 and 4: sextet counterexample gives zero", form(8, sext) == 0 and form(4, sext) == 0)
flux = [(2, "3", 2, 0), (22, "3", 1, 0), (2, "3b", 1, 0)]
check("D=8: colour flux form is v (u + w - p1) / 6", same(form(8, flux), v * (u + w - p1) / 6))
charge = [(1, "3", 1, X), (1, "3b", 1, 0)]
check("D=8: bare charge form has a factor X", form(8, charge).subs(X, 0) == 0)
check("D=8: its v X^2 part is not zero", form(8, charge) != 0)

# Three stacks of sheets on a two-torus: 3 (1,0), 2 (0,1), 1 (-3,-2).
stacks = {"C": (3, (1, 0)), "W": (2, (0, 1)), "L": (1, (-3, -2))}


def cut(x, y):
    (n, m), (r, q) = stacks[x][1], stacks[y][1]
    return n * q - m * r


check(
    "sheets: total charge zero", all(sum(N * c[i] for N, c in stacks.values()) == 0 for i in (0, 1))
)
check("sheets: cuts 1, -2, 3", (cut("C", "W"), cut("C", "L"), cut("W", "L")) == (1, -2, 3))
sheets = [(1, "3", 2, 0), (2, "3b", 1, 0), (3, "1", 2, 0)]
f8 = form(8, sheets)
check("sheets, D=8: same unpaid-by-one-field sum v w / 12", same(f8, v * w / 12))


def chs(n):
    """Total sheet charges sum_a (n_a, m_a) ch_n(F_a)."""
    tr = {"C": THREE, "W": [s, -s], "L": [0]}
    return [
        sum(stacks[k][1][i] * sum(x**n for x in tr[k]) for k in stacks) / sp.factorial(n)
        for i in (0, 1)
    ]


P = [chs(n) for n in range(6)]
two = sum((-1) ** (5 - n) * (P[n][0] * P[5 - n][1] - P[n][1] * P[5 - n][0]) for n in range(6)) / 2
flat = sp.expand(f8.subs({p1: 0, p2: 0}))
check("sheets: the sum is a sum of products of the two total charges", sp.expand(two - flat) == 0)

# Weight 2: a modular form with a pole has no constant term.
# With one E2 (a factor X4) it can have one.
q = sp.symbols("q")
e2, e4, e6 = 1 - 24 * q, 1 + 240 * q, 1 - 504 * q
inv_delta = (1 + 24 * q) / q


def const(expr):
    return sp.expand(expr).coeff(q, 0)


check("weight 2 without E2: constant term 0", const(e4**2 * e6 * inv_delta) == 0)
check(
    "weight 2 with E2: 720 and -1008",
    (const(e2 * e4**3 * inv_delta), const(e2 * e6**2 * inv_delta)) == (720, -1008),
)

print(f"{sum(checks)} of {len(checks)}")
if not all(checks):
    raise SystemExit(1)
