# ruff: noqa: E501
"""Second reading of core-observer 3.3: the joining of three strings, exact checks.

Conventions (one side): a = cost, content c = 24 a, A = a_left + a_right. String 3 has
length 1, strings 1 and 2 have lengths 1 - x and x, y = x (1 - x),
rho = x log z + (1 - x) log(z - 1), joining point z = x, w^2 = -2 (rho - rho(x)),
P = (1 - x) p2 - x p1 up to sign. The partner of the graviton is U = exp(+-i q phi), q^2 = 2a.
Everything is sympy algebra: no floating point.
"""

from fractions import Fraction

import sympy as sp

x, a, h, d, n, delta = sp.symbols("x a h d n delta")
Y = x * (1 - x)


def chart():
    """z(w) = x + b1 w + b2 w^2 + b3 w^3 at the joining point."""
    b = sp.symbols("b1:4")
    w = sp.symbols("w")
    s = sum(bi * w ** (i + 1) for i, bi in enumerate(b))

    def rho(k):
        return (-1) ** (k - 1) * sp.factorial(k - 1) * (x / x**k + (1 - x) / (x - 1) ** k)

    assert sp.simplify(rho(1)) == 0
    series = sp.expand(-2 * sum(rho(k) * s**k / sp.factorial(k) for k in (2, 3, 4)))
    c2, c3, c4 = (series.coeff(w, k) for k in (2, 3, 4))
    b1 = sp.sqrt(Y)
    assert sp.simplify(c2.subs(b[0], b1) - 1) == 0
    b2 = sp.solve(c3.subs(b[0], b1), b[1])[0]
    b3 = sp.solve(c4.subs({b[0]: b1, b[1]: b2}), b[2])[0]
    return b1, sp.simplify(b2), sp.simplify(b3)


B1, B2, B3 = chart()
V1 = sp.simplify(B2 / B1)
V2 = sp.simplify(B3 / B1 - V1**2)


def currents(q, legs):
    """Regular parts J_-1/q and J_-2/q acting on exp(-i q phi)(x); legs = [(charge/q, position)]."""
    j1 = -V1 + sum(s * B1 / (x - z) for s, z in legs)
    j2 = -(2 * V2 + V1**2) + sum(s * (2 * B2 / (x - z) - B1**2 / (x - z) ** 2) for s, z in legs)
    return j1, j2


def zero(e):
    return sp.simplify(sp.together(e)) == 0


def weights():
    print("1. WEIGHT OF THE JOINING")
    # each side: (a1 a2 a3)^(-a/2) from the vacuum, rho''^(-h/2) from the operator; the momentum
    # factor has degree 0; the amplitude (P/a3)^2 / sqrt(a1 a2 a3) needs degree -3 in total
    al, ar, hh = sp.symbols("a_L a_R h_tot")
    sol = sp.solve(-sp.Rational(3, 2) * (al + ar) - hh / 2 + 3, hh)[0]
    assert zero(sol - (6 - 3 * (al + ar)))
    print("   only the total is fixed: h_L + h_R =", sp.expand(sol))
    for name, l_, r_ in (("bosonic", 1, 1), ("24 + 12", 1, sp.Rational(1, 2)), ("12 + 12", *[sp.Rational(1, 2)] * 2)):
        print(f"   {name}: h_L + h_R = {sol.subs({al: l_, ar: r_})}")
    # spin of the joining in rho when both sides carry 1 + a
    print("   both sides 1 + a: a_L + a_R =", 1, "; orientation (h_L-h_R)/2 + (c_L-c_R)/16 = 2(a_L - a_R)")


def relatives():
    print("2. SU(2)_K RELATIVES, a = 2/(K+2): is (3 - 3a) - (1 + a) = 2 - 4a a whole number?")
    minimal = {1 - Fraction(6, m * (m + 1)) for m in range(2, 200)}
    for k in range(2, 8):
        cost = Fraction(2, k + 2)
        gap = 2 - 4 * cost
        rest = 24 * cost - 3 - Fraction(3 * k, k + 2)
        ok = rest >= 1 or rest in minimal
        print(f"   K={k}: a={cost}, content={24 * cost}, gap={gap}, whole={gap.denominator == 1}, "
              f"content left={rest}, positive={ok}")


def level_one():
    print("3. EXTRA DESCENDANTS WITH ONE LEVEL (a_L = 1, a_R = 1/4)")
    dx = 1 / (x * (x - 1))
    t2 = sp.simplify((2 * B2 * dx + B1**2 * sp.diff(dx, x)) / (B1 * dx))
    print("   dX dU pulls as", sp.factor(V1), "; d2X U as", sp.factor(t2))
    assert V1.subs(x, sp.Rational(1, 2)) == 0 and t2.subs(x, sp.Rational(1, 2)) == 0


def quarter():
    print("4. COST 1/4, TWO LEVELS")
    q4 = sp.Rational(1, 4)

    def l2(c, cost=q4):
        return (4 * cost + c / 2) * V2 + 3 * cost * V1**2

    l11 = 6 * q4 * V2 + 2 * q4 * (2 * q4 + 1) * V1**2
    assert zero(-4 * V2 - 3 * V1**2 - 1)
    assert zero((4 * l2(sp.Integer(6)) - 24 * l11) / 5 - 1)
    assert zero((4 * l2(sp.Integer(4)) - 16 * l11) / 3 - 1)
    print("   Astra's identity and her two operators: exact")
    # on shell the momentum part of the full stress tensor is P^2/(2y) with P^2/2 = a
    assert zero(l2(sp.Integer(6)) + q4 / Y)
    print("   full L_-2 (c = 6) with its momenta adds to zero on shell: only the c = 4 form is an operator")
    ja, jb = currents(None, [])[1], currents(None, [])[0] ** 2
    assert zero(2 * ja - jb - 1)
    print("   same constant from phi alone: V = 2 J_-2/q - J_-1^2/q^2 (blind to the rest of the interior)")
    dx = 1 / (x * (x - 1))
    t3 = sp.simplify((3 * B3 * dx + 2 * B2 * B1 * sp.diff(dx, x) + B1**3 * sp.diff(dx, x, 2) / 2) / (B1 * dx))
    ca, cb, cg, ck, s1, s2 = sp.symbols("A B g k s1 s2")

    def total(legs):
        j1, j2 = currents(None, legs)
        return ca * j2 + cb * j1**2 + cg * V2 + ck * t3

    # graviton on leg 3 / leg 2 with two scalars, and three gravitons ++-; s1, s2 = signs left free
    conds = [total([]) - 1, x * total([(1, 0)]) - s1, Y * total([(1, 1), (1, 0)]) - s2]

    def solve(extra, unknowns):
        eqs = []
        for e in conds:
            num = sp.numer(sp.together(sp.simplify(e.subs(extra))))
            eqs += sp.Poly(sp.expand(num), x).coeffs()
        return sp.solve(eqs, unknowns, dict=True)

    print("   scalars + three gravitons, all operators:", solve({}, [ca, cb, cg, ck, s1, s2]))
    none = solve({cg: 0}, [ca, cb, ck, s1, s2])
    print("   the same, with equal pull on scalars of any inner weight (g = 0):", none or "no solution")
    assert not none
    for legs, need in (([], 1), ([(1, 0)], -1 / x), ([(1, 1), (1, 0)], -1 / Y), ([(1, 1), (-1, 0)], -x / (1 - x))):
        j1, j2 = currents(None, legs)
        assert zero(sp.Rational(5, 2) * j2 - j1**2 / 2 + V2 - need)
    print("   (A, B, g) = (5/2, -1/2, 1) passes scalars, ++- and +-+ ; a scalar of inner weight H adds (2H/c') / y")


def light():
    print("5. PULL ON A PARTICLE OF OWN HELICITY s: extra power (length)^(-2 a s) times whole powers")
    for cost in (sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 4), sp.Rational(2, 9), sp.Rational(1, 6)):
        # relative to the scalar, up to whole powers from descendants
        print(f"   a = {cost}: scalars 4a = {4 * cost}, photon 2a = {2 * cost}, whole: {(2 * cost).is_integer}")


def flip():
    print("6. TWO MOMENTA ON THE SAME SIDE, on strings 1 and 2 with one alpha_-1 each")
    p, z = sp.symbols("P z")
    pull = (p / (z * (z - 1))) ** 2  # dX dX read by the momenta of strings 1 (z = 1) and 2 (z = 0)
    turn = 1 / (z - 1) ** 2 * 1 / z**2  # dX dX contracted with alpha_-1 of string 1 and of string 2
    ratio = sp.simplify(turn / pull)
    print("   (turn by 2) / (pull on a scalar) =", ratio, "with length 3 = 1: the pull is (P/l3)^2,")
    print("   the turn by 2 is 1, and it stays when string 3 gets short")
    assert ratio == 1 / p**2


def flip_with_d3x():
    print("   all level-two operators with both momenta on one side, blind to the inner weight (one number k in d3X dX):")
    k, f3 = sp.symbols("k f3")
    ca, cb = sp.symbols("A B")

    def level2(f):
        f1, f2 = sp.diff(f, x), sp.diff(f, x, 2)
        return sp.simplify((3 * B3 * f + 2 * B2 * B1 * f1 + B1**3 * f2 / 2) / (B1 * f))

    t3 = level2(1 / (x * (x - 1)))
    j1, j2 = currents(None, [])
    num = sp.numer(sp.together(sp.simplify(ca * j2 + cb * j1**2 + k * t3 - 1)))
    sol = sp.solve(sp.Poly(sp.expand(num), x).coeffs(), [ca, cb], dict=True)[0]
    j1, j2 = currents(None, [(1, 0)])  # graviton on the short string 2
    inner = (ca * j2 + cb * j1**2).subs(sol)
    pull = sp.limit(sp.simplify(x * (inner + k * t3)), x, 0)
    legs = (level2(1 / (x - 1) ** 2) + level2(sp.Integer(1) + 0 * f3)) / 2
    turn = sp.limit(sp.simplify(x * (inner + k * legs)), x, 0)
    print("   soft pull =", sp.expand(pull), "; soft turn by 2 =", sp.expand(turn))
    for value in sp.solve(pull**2 - 1, k):
        assert turn.subs(k, value) != 0
        print(f"   k = {value} (same strength for emission and pair): turn = {turn.subs(k, value)}, not zero")


def first_level():
    print("7. CONTROL: two ground strings make the first massive level; the sum over its states must be round")
    u = sp.symbols("u")
    p2 = 2 * (u - delta)
    t = p2**2 - 2 * u * p2 + d * u**2 + 2 * a * (1 - 4 * u) * p2
    t0 = sp.Poly(sp.expand(t.subs(delta, -a)), u)
    c2, c1, c0 = (sp.factor(t0.coeff_monomial(u**k)) for k in (2, 1, 0))
    print("   u^2:", c2, "| u:", c1, "| 1:", c0)
    print("   flat only for", sp.solve([c2, c1], [a, d], dict=True), "(d = directions carrying the partner)")


if __name__ == "__main__":
    weights()
    relatives()
    level_one()
    quarter()
    light()
    flip()
    flip_with_d3x()
    first_level()
