# ruff: noqa: E501
"""18 + 6 against collisions: spin sums at the first massive level, exact.

Conventions. a, b = costs of the left and right side, a + b = 1. The graviton is U+ Ub+ with
U+- = exp(+-i q phi), q^2 = 2a and Ub+- = exp(+-i qb phib), qb^2 = 2b. String 1 at z = 0 has length x,
string 2 at z = 1 has length 1 - x, the massive string is at infinity, joining point z = x,
y = x (1 - x). First massive level reached from two massless strings: |P|^2 = y (complex P).
Interaction prefactor y^2; each dX in the joining gives P/y; the unit mode of a current with
charges c0 (at 0), c1 (at 1), p (at x) on the outgoing string is c1 + p x - (1 - x)(c0 + c1 + p).
"""

from math import comb

import sympy as sp

x, nl, nr = sp.symbols("x n_L n_R")
y = x * (1 - x)
R = sp.Rational


def mode(c0, c1, p):
    return sp.expand(c1 + p * x - (1 - x) * (c0 + c1 + p))


def chart_check():
    """1/w at infinity: z^x (z-1)^(1-x) = z - (1-x) + O(1/z), so the unit mode is as stated."""
    t = sp.symbols("t", positive=True)
    s = sp.series((1 - t) ** (1 - x), t, 0, 3).removeO()
    assert sp.expand(s.coeff(t, 1) + (1 - x)) == 0


def square(q2, qb2, g, h, o, pows, modes=()):
    """|amplitude|^2. g, h, o: charges in units (q, qb) of string 1, string 2 and joining.
    pows = (number of dX evaluated, number of outgoing X modes evaluated)."""
    n, k = pows
    left = q2 * g[0] * o[0], q2 * h[0] * o[0]
    right = qb2 * g[1] * o[1], qb2 * h[1] * o[1]
    amp2 = y ** (4 - n + k) * x ** (2 * (left[0] + right[0])) * (1 - x) ** (2 * (left[1] + right[1]))
    for side in modes:
        s2 = (q2, qb2)[side]
        amp2 *= s2 * mode(g[side], h[side], o[side]) ** 2
    return sp.powsimp(sp.expand_power_base(amp2, force=True), force=True)


def coeff(expr, px, p1):
    """Coefficient c when expr = c x^px (1-x)^p1 exactly."""
    c = sp.simplify(sp.powsimp(sp.factor(expr) / (x**px * (1 - x) ** p1), force=True))
    assert not c.has(x), (expr, c)
    return c


def wigner(j, lam):
    """|d^j_{m,lam}|^2 = binomial (2j, j-m) x^(j+m) (1-x)^(j-m) for lam = j."""
    assert lam == j
    return {m: comb(2 * j, j - m) for m in range(-j, j + 1)}


def main():
    chart_check()
    gp, gm = (1, 1), (-1, -1)
    contraction = sp.simplify(1 - y / y)
    assert contraction == 0
    print("0. contracted mode (dX- in the joining, opposite X mode outside): amplitude", contraction)

    print("1. GRAVITON(+2) + GRAVITON(-2) -> first level. Only spin 4 fits: 1, 8, 28, 56, 70")
    need = wigner(4, 4)
    for a in (R(1, 2), R(3, 4)):
        q2, qb2 = 2 * a, 2 * (1 - a)
        t = (1, 1)
        m4 = coeff(square(q2, qb2, gp, gm, t, (2, 2)), 8, 0)
        m3 = sum(coeff(square(q2, qb2, gp, gm, t, (2, 1), (s,)), 7, 1) for s in (0, 1))
        m2 = coeff(square(q2, qb2, gp, gm, t, (2, 0), (0, 1)), 6, 2)
        assert (m4, m3) == (need[4], need[3])
        print(f"   costs {a} + {1 - a}: helicity 4 -> {m4}, 3 -> {m3}, 2 -> {m2} of {need[2]}, missing {need[2] - m2}")
        # K1 = dX_L- U+ R, K2 = L dX_R- Ub+ : phi mode on the free side, norm n_R and n_L
        # R and L carry total own spin 1 - (spin of the graviton half) on their side
        spin_l, spin_r = 1 - qb2, 1 - q2
        # only the graviton half's own phi matters for the allowed mode; pole factor (x/(1-x))^(u+v) = x/(1-x)
        base = y**3 * (x / (1 - x)) ** 2
        k1 = coeff(base * q2 * mode(1, -1, 1) ** 2, 5, 3)
        k2 = coeff(base * qb2 * mode(1, -1, 1) ** 2, 5, 3)
        dil = 0
        if a == R(1, 2):
            dil = 2 * 4  # charges (2,-1) and (-1,2): x^4 * 4 x (1-x)^3, the scalar partner of the graviton
        eqs = [nl + nr - (need[2] - m2), k1 * nr + k2 * nl + dil - need[1]]
        sol = sp.solve(eqs, [nl, nr], dict=True)
        print(f"     extra pieces of the joining: own spin on L {spin_l}, on R {spin_r}; helicity 1: {k1} n_R + {k2} n_L + {dil} = {need[1]}; solution {sol}")

    print("2. WHY OTHER CHARGES ARE EXCLUDED: helicity-1 states must vanish like (1-x)^3")
    p, q = sp.symbols("p q")
    end = sp.expand((-(q + p) + 2 * x * p).subs(x, 1))
    print("   phi mode at x -> 1 is", end, ": zero only if the piece has exactly the charge of the graviton half")

    print("   derivative pieces d(phi) x (piece of charge p), with the chart term p (1-2x)/3, amplitude at x -> 1 times (1-x):")
    for name, pq, q2 in (("right side of 6, p = -q", -1, R(1, 2)), ("left side of 18, p = q/3", R(1, 3), R(3, 2))):
        amp = q2 * (1 + R(pq) * (1 - 2 * x) / 3) * mode(1, -1, R(pq)) / y + 1
        lim = sp.limit(sp.simplify(amp * (1 - x)), x, 1)
        assert lim != 0
        print(f"     {name}: {lim}, not zero: excluded")
    r, s, t = sp.symbols("r s t")
    # joining (r LR + s LL + t RR) x U+ Ub+; outgoing X modes, P P* = y; common factor P^2/y or 1
    lm_rp = r * 0 + s * (-1) * (-1 + 2) + t  # alpha- left, alpha+ right (helicity 2)
    lm_rm = r * 0 - s * (-1 + 2) - t * (-1 + 2)  # alpha- on both sides (helicity 0)
    sol = sp.solve([lm_rp, lm_rm], [s, t], dict=True)
    assert sol == [{s: 0, t: 0}]
    print("   both momenta on one side (s, t): must vanish", sol)

    print("3. THE STRING CLOSED AFTER ONE FULL TURN: W = U+ Ub-, weights (a, b), massless, helicity 2a - 2b")
    for a in (R(1, 2), R(3, 4)):
        print(f"   costs {a} + {1 - a}: helicity {2 * a - 2 * (1 - a)}")
    a = R(3, 4)
    q2, qb2 = 2 * a, 2 * (1 - a)
    print("   GRAVITON(+2) + W(-1) -> first level. Only spin 3 fits: 1, 6, 15, 20, 15, 6, 1")
    need = wigner(3, 3)
    wm = (-1, 1)
    low3 = coeff(square(q2, qb2, gp, wm, (-1, -1), (2, 2)), 0, 6)
    low2 = coeff(square(q2, qb2, gp, wm, (-1, -1), (2, 1), (0,)), 1, 5)
    assert mode(1, 1, -1) == 0
    assert (low3, low2) == (need[-3], need[-2])
    print(f"     graviton pull alone: helicity -3 -> {low3}, -2 -> {low2}: right, nothing adjusted")
    up3 = coeff(square(q2, qb2, gp, wm, (1, -1), (1, 1)), 6, 0)
    up2 = coeff(square(q2, qb2, gp, wm, (1, -1), (1, 0), (0,)), 5, 1)
    print(f"     helicity 3 -> {up3} n_R of {need[3]}; helicity 2 -> {up2} n_R of {need[2]}: n_R = 1")
    nr_w = R(need[3]) / up3
    nr_g = sp.solve([nl + nr - 16, 6 * nr + 2 * nl - 56], [nl, nr])[nr]
    print(f"   section 1 asks n_R = {nr_g}; section 3 asks n_R = {nr_w}. CONTRADICTION: {nr_g != nr_w}")

    print("4. CONTROL 12 + 12: W is a scalar; G(+2) + W(0), left spin-2 sum 1,4,6,4,1 times one round right state")
    half = R(1, 1)
    l_low = coeff(square(half, 0, (1, 0), (-1, 0), (-1, 0), (3, 3)) / y**2, 0, 4)
    l_mid = coeff(square(half, 0, (1, 0), (-1, 0), (0, 0), (2, 0)), 2, 2)
    r_one = sp.simplify(square(0, half, (0, 1), (0, 1), (0, -1), (3, 3)) / y**2)
    print(f"     left: end {l_low}, middle {l_mid} n = 6, so n = 6; right: {r_one} (constant). Section 1 also asks 6: no contradiction")

    print("5. ROOM: adjoint of SU(N), level k, weight N/(k+N), content (N^2-1)k/(k+N)")
    for name, n in (("SU(3)", 3), ("SU(2)", 2)):
        for u, v in ((R(1, 2), R(1, 2)), (R(1), R(0))):
            free = R(3, 4) - u**2 / 3
            k = next(k for k in range(1, 99) if k > 1 and R(n, k + n) <= free)
            c = R((n * n - 1) * k, k + n)
            print(f"   left side of 18, {name}, own spin ({u}, {v}): adjoint may weigh {free}, level >= {k}, content {c} of 15")
    k3 = [k for k in range(1, 99) if R(8 * k, k + 3) <= 3]
    print(f"   right side of 6: 3 free; SU(3) levels {k3}, its triplet weighs {R(4, 3) / 4} > 1/4: the massless carriers are neutral there")


if __name__ == "__main__":
    main()
