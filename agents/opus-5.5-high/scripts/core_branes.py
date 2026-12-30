"""Open strings in D = 8: who pays the sums, where the tachyon goes (R13020-R13039).

STATUS: symbolic / exact fractions; the energies are the textbook zero-point sums on one plane.
Stacks on a plane T^2 are (N, n, m, eps); I_ab = n_a m_b - m_a n_b. ch(F) is the trace of e^F.
Energies are L0 per side; a state is a tachyon when its energy is negative.
"""

from fractions import Fraction as Fr
from itertools import product
from math import gcd

import sympy as sp


def ch(weights, sign=1):
    """List of the pieces of degree 0..5 in F of tr e^(sign F)."""
    return [sp.expand(sum((sign * w) ** k for w in weights)) / sp.factorial(k) for k in range(6)]


def mul(a, b, deg):
    return sum(a[k] * b[deg - k] for k in range(deg + 1))


def two_stack_payers():
    """Torus: sum over pairs I_ab ch_a(F) ch_b(-F), degree 5, against products of total charges."""
    st = [("c", 3, 1, 0), ("w", 2, 0, 1), ("d", 1, -1, 0), ("e", 2, -1, 0), ("f", 2, 0, -1)]
    chs = {k: (ch(sp.symbols(f"{k}0:{n}")), ch(sp.symbols(f"{k}0:{n}"), -1)) for k, n, _, _ in st}
    ten = 0
    for i, a in enumerate(st):
        for b in st[i + 1:]:
            ind = a[2] * b[3] - a[3] * b[2]
            ten += ind * mul(chs[a[0]][0], chs[b[0]][1], 5)
    xn = [sum(t[2] * chs[t[0]][0][k] for t in st) for k in range(6)]
    xm = [sum(t[3] * chs[t[0]][0][k] for t in st) for k in range(6)]
    # degree k of ch(-F) is (-1)^k that of ch(F)
    pay = {k: (-1) ** (5 - k) * xn[k] * xm[5 - k] for k in range(6)}
    ok = sp.expand(ten - sum(pay.values())) == 0
    return ok, [k for k in range(6) if sp.expand(pay[k]) != 0], (xn[0], xm[0])


def cone(ns=(3, 3, 3)):
    """Fractional sheets at the tip of C/Z_3: left fermions (N1,N2b)+(N2,N3b)+(N3,N1b)."""
    w = [sp.symbols(f"{k}0:{n}") for k, n in zip("cwd", ns, strict=True)]
    p = [ch(x) for x in w]
    q = [ch(x, -1) for x in w]
    out = {}
    for deg in (3, 5):  # degree 3 multiplies the curvature, degree 5 stands alone
        ten = sum(mul(p[i], q[(i + 1) % 3], deg) for i in range(3))
        a = [p[0][k] - p[2][k] for k in range(6)]
        b = [p[1][k] - p[2][k] for k in range(6)]
        parts = {k: (-1) ** (deg - k) * a[k] * b[deg - k] for k in range(deg + 1)}
        out[deg] = (sp.expand(ten - sum(parts.values())) == 0,
                    [k for k in parts if sp.expand(parts[k]) != 0])
    # traceless parts only, colour^3 x (force of pile 2)^2
    tl = [list(x[:-1]) + [-sum(x[:-1])] for x in w]
    p = [ch(x) for x in tl]
    q = [ch(x, -1) for x in tl]
    ten = sp.expand(sum(mul(p[i], q[(i + 1) % 3], 5) for i in range(3)))
    c3, w2 = sum(x**3 for x in tl[0]), sum(x**2 for x in tl[1])
    zero = dict.fromkeys(w[2], 0)
    odd = sp.expand(ten.subs(zero))
    top = sp.Poly(odd, *w[0][:-1], *w[1][:-1])
    c3w2 = sum(c * sp.prod(v**e for v, e in zip(top.gens, m, strict=True))
               for m, c in top.terms() if sum(m[:2]) == 3)
    return out, sp.simplify(c3w2 / (c3 * w2))


def type0_flux():
    """Fermion-only crossings of the 0' string, D = 8: antisymmetric of U(32), flux q_a.

    Returns the single-trace F^5 coefficient, net colour triplets and quark number."""
    qc, qw, sq = sp.symbols("q_c q_w S")  # S = sum over all 32 sheets of the flux
    # strings (c, b): sum_b N_b (q_c + q_b) minus the diagonal part; antisymmetric: (N - 2^(k-1))
    single = {k: sp.expand(32 * qc + sq - 2 ** (k - 1) * 2 * qc) for k in (3, 5)}
    return single, qc + qw


def plane(theta):
    """NS energies of a string whose two ends (or two sides) are turned by theta in one plane."""
    return -(1 - theta) / 2, -theta / 2


def cones(nmax=12):
    """Every turned sector of a rotation 1/N has a state below zero in BOTH sign classes."""
    return all(e < 0 for n in range(2, nmax) for k in range(1, n) for e in plane(Fr(k, n)))


def no_free_mirror(side=9):
    """Mirror with a half shift (no net sheet charge) on rectangular tori, sides L in units of
    2 pi sqrt(alpha'). T survives with odd momentum (energy 1/(4 L^2) - 1/2) and with winding
    (L^2/4 - 1/2). Return the largest value, over L, of the lower of the two: at most -1/4."""
    grid = [Fr(k, 100) for k in range(20, 100 * side)]
    return max(min(1 / (4 * x * x), x * x / 4) - Fr(1, 2) for x in grid)


def parallel_rule(rng=3):
    """Fermion-only crossings need all e-sheets parallel. If the mirror charge (0', m -> -m) is
    cancelled, a crossing with the image exists only when sheets and antisheets cancel."""
    for n, m in product(range(-rng, rng + 1), repeat=2):
        if gcd(n, m) != 1:
            continue
        for tot, o in product(range(-4, 5), range(-4, 5)):
            if (tot * n, tot * m) == (-o, 0) and n * -m - m * n != 0:
                assert tot == 0 and o == 0
    return True


def main():
    ok, deg, tot = two_stack_payers()
    print("torus: ten-form = sum of products of the two total charges:", ok)
    print("  degrees in F of the first factor:", deg, "; total charges:", tot)
    forms, c3w2 = cone()
    print("cone Z3, piles 3,3,3: factorises, degrees:", forms)
    print("  coefficient of trC^3 trF2^2:", c3w2, "; net triplets:", 3 - 3)
    single, quarks = type0_flux()
    print("0' with flux (S = total flux): single traces", single, "; quarks", quarks)
    print("cone Z3 closed string, two classes:", [str(e) for e in plane(Fr(1, 3))])
    print("both classes negative for every rotation 1/N, N < 12:", cones())
    print("mirror with half shift, best lower energy:", no_free_mirror())
    print("parallel sheets rule:", parallel_rule())


if __name__ == "__main__":
    main()
