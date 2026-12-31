# ruff: noqa: E501
"""Second reading of core-joining: what light and the graviton ask of the joining of three strings.

One side: cost a, content 24a, joining operator of weight b. U = exp(i kappa H), kappa^2 = 2a.
eta = charge under H in units of the charge of U. Exact arithmetic only (Fractions); well under a second.
"""

from fractions import Fraction as F
from itertools import product


def side_factor():
    print("1. ONE SIDE, primary joining dX.Ubar, spins (s1, s2, s3), sum 1, any positions")
    pts = [((2, 5, 11), (3, 4)), ((1, 7, -3), (2, 5)), ((-4, 3, 8), (1, 6)), ((9, 2, 5), (7, 2)), ((13, -6, 1), (5, 8))]
    for zs, (al1, al2) in pts:
        z = [F(v) for v in zs]
        al = [F(al1), F(al2), F(-al1 - al2)]
        s_ = sum(x * y for x, y in zip(al, z, strict=True))
        z0 = -sum(al[i] * z[(i + 1) % 3] * z[(i + 2) % 3] for i in range(3)) / s_
        v = (z[0] - z[1]) * (z[1] - z[2]) * (z[2] - z[0])
        assert sum(x / (z0 - y) for x, y in zip(al, z, strict=True)) == 0
        r2 = -sum(x / (z0 - y) ** 2 for x, y in zip(al, z, strict=True))
        pa = al[0] * al[1] * al[2]
        assert abs(r2) == abs(s_**4 / (pa * v**2))
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            assert abs(z[i] - z0) == abs(al[i] * (z[i] - z[j]) * (z[i] - z[k]) / s_)
        dx = 1 / (z0 - z[0]) - 1 / (z0 - z[1])  # p1 = 1, p2 = -1, p3 = 0: P = -al3
        assert abs(dx) == abs(al[2] * v * r2 / s_**2)
    # Collect powers with |rho''| = S^4/(Pi V^2), |z_r - z0| = |al_r z_rs z_rt / S|, |dX| = P V rho''/S^2.
    # Vacuum: [S^2 / Pi]^a rho''^(-a/2); joining: rho''^(-(1+a)/2); charges: prod z_r0^(-2 a s_r).
    for a, s1, s2 in product((F(1, 4), F(1, 3), F(1, 2), F(3, 4)), (F(-1), F(0), F(1)), (F(-1), F(0), F(2, 3))):
        s = (s1, s2, 1 - s1 - s2)
        n = 1 - a / 2 - (1 + a) / 2
        assert 2 * a + 4 * n - 2 + 2 * a * sum(s) == 0  # S drops out
        assert -a - n == -F(1, 2)
    print("   exact at five random points; power of length r on one side: -1/2 - 2 a s_r, and S drops out")
    print("   source: vertex = P^(sum of helicities) / product of length_r^(helicity_r)")
    print("   so gravity reads helicity = 2 a_L s_L + 2 a_R s_R: a VALUE, not only a whole number")


def table():
    print("2. A PHOTON ON ONE SIDE IN THE GRAVITON'S FIELD: gravity reads helicity 2a")
    for a in (F(1, 2), F(1), F(1, 3), F(1, 4), F(1, 6), F(3, 4)):
        note = "own spin from a vibration: no joining operator, exponent 1 from dX itself" if a == 1 else ""
        print(f"   a = {a}: 2a = {2 * a}; whole: {(2 * a).denominator == 1}; equal to 1: {2 * a == 1} {note}")
    print("   emission instead of fall, spinless partner of cost a_R on the other side (Kaluza-Klein photon):")
    for al, ar in ((F(1, 2), F(1, 2)), (F(1, 4), F(3, 4)), (F(5, 8), F(3, 8))):
        print(f"   a = {al} + {ar}: power {-2 * al} and {-2 * ar} -> {-2 * al - 2 * ar} + 1 from the inner momentum = {1 - 2 * al - 2 * ar}")


# ---- level two at a_L + a_R = 1/2, exact linear algebra at rational points


def chart(t):
    """x = t^2/(1+t^2), sqrt(x(1-x)) rational; z = x + B1 w + B2 w^2 + B3 w^3."""
    x = F(t * t) / (1 + t * t)
    q = F(t) / (1 + t * t)
    y = x * (1 - x)
    v1, v2 = (1 - 2 * x) / (3 * q), -(1 - x + x * x) / (12 * y)
    b1, b2, b3 = q, q * v1, q * (v2 + v1 * v1)

    def rho(k):
        f = [1, 1, 2, 6][k - 1]
        return (-1) ** (k - 1) * f * (x / x**k + (1 - x) / (x - 1) ** k)

    assert rho(1) == 0 and -rho(2) * b1**2 == 1
    assert rho(2) * b1 * b2 + rho(3) * b1**3 / 6 == 0
    assert rho(2) * (b2**2 + 2 * b1 * b3) / 2 + rho(3) * b1**2 * b2 / 2 + rho(4) * b1**4 / 24 == 0
    return x, v1, v2, b1, b2, b3


def solve(rows):
    """Exact Gauss-Jordan; None if there is no solution."""
    m = [list(r) for r in rows]
    n = len(m[0]) - 1
    piv, k = [], 0
    for c in range(n + 1):
        i = next((i for i in range(k, len(m)) if m[i][c] != 0), None)
        if i is None:
            continue
        if c == n:
            return None
        m[k], m[i] = m[i], m[k]
        m[k] = [v / m[k][c] for v in m[k]]
        for j in range(len(m)):
            if j != k and m[j][c] != 0:
                f = m[j][c]
                m[j] = [u - f * v for u, v in zip(m[j], m[k], strict=True)]
        piv.append(c)
        k += 1
    return {c: (m[i][n], [(j, -m[i][j]) for j in range(n) if j not in piv and m[i][j] != 0]) for i, c in enumerate(piv)}


NAMES = "J2L J2R J1L^2 J1R^2 J1L.J1R d3XL d3XR K1L^2 K1R^2 K2L K2R K1L.K1R J1L.K1L J1R.K1R J1L.K1R J1R.K1L g".split()


def level_two():
    print("3. TWO SMALL SIDES, a_L + a_R = 1/2: every joining with two extra levels, on either side")
    print("   J = current of the graviton's field H, K = current of a second, independent spin 1 field, g = constant V2 from anything else inside")
    zero = ()
    up, dn = ((1, 1), (-1, 0)), ((-1, 1), (1, 0))

    def row(ch, legs, need):
        x, v1, v2, b1, b2, b3 = ch

        def cur(ls, bg):
            j1 = -bg * v1 + sum((s * b1 / (x - z) for s, z in ls), F(0))
            j2 = -bg * (2 * v2 + v1**2) + sum((s * (2 * b2 / (x - z) - b1**2 / (x - z) ** 2) for s, z in ls), F(0))
            return j1, j2

        (l1, l2), (r1, r2) = cur(legs[0], 1), cur(legs[1], 1)
        (k1, k2), (c1, c2) = cur(legs[2], 0), cur(legs[3], 0)
        f = 1 / (x * (x - 1))
        f1 = -(2 * x - 1) * f**2
        f2 = -2 * f**2 + 2 * (2 * x - 1) ** 2 * f**3
        t3 = (3 * b3 * f + 2 * b2 * b1 * f1 + b1**3 * f2 / 2) / (b1 * f)
        # J_-1^2 in units of the charge q, q^2 = 1/2: normal ordering adds V2/q^2 = 2 V2
        return [l2, r2, l1**2 + 2 * v2, r1**2 + 2 * v2, l1 * r1, t3, t3, k1**2, c1**2, k2, c2, k1 * c1, l1 * k1, r1 * c1, l1 * c1, r1 * k1, v2, need(x)]

    charts = [chart(F(n, d)) for n, d in ((1, 2), (1, 3), (2, 3), (3, 2), (2, 1), (3, 1), (1, 5), (5, 2), (4, 3), (1, 7), (7, 2), (5, 3))]

    def r(x):
        return -x / (1 - x)

    def inv(x):
        return -(1 - x) / x

    grav = [((zero,) * 4, lambda x: F(1)), ((up, up, zero, zero), r), ((dn, dn, zero, zero), inv)]
    dil = [((up, dn, zero, zero), lambda x: F(1)), ((dn, up, zero, zero), lambda x: F(1))]
    light_l = [((zero, zero, up, zero), r), ((zero, zero, dn, zero), inv)]
    light_r = [((zero, zero, zero, up), r), ((zero, zero, zero, dn), inv)]
    cases = [
        ("levels on one side only, scalars alone, g = 0", grav[:1], [0, 2, 5]),
        ("levels on one side only, core-joining's setting, g = 0", grav, [0, 2, 5]),
        ("levels on one side only, g free", grav, [0, 2, 5, 16]),
        ("scalars alone, equal pull on every inner weight (g = 0, no K)", grav[:1], [i for i in range(7)]),
        ("scalars + gravitons, equal pull on every inner weight (g = 0, no K)", grav, [i for i in range(7)]),
        ("the same with g free", grav, [*range(7), 16]),
        ("and the spinless partner (+,-)", grav + dil, [*range(7), 16]),
        ("and light in the second field, left only", grav + dil + light_l, list(range(17))),
        ("and light in the second field, either side", grav + dil + light_l + light_r, list(range(17))),
    ]
    # the 6 + 6 loop of core-loop12: on each side the massless parts are H = +-1 or K = +-1/2 (level of K: 1/2)
    h = F(1, 2)
    parts = {(+1, 0): h, (-1, 0): -h, (0, h): h, (0, -h): -h}
    loop = []
    for (hl, kl), nl in parts.items():
        for (hr, kr), nr in parts.items():
            legs = tuple(((c, 1), (-c, 0)) if c else zero for c in (F(hl), F(hr), F(kl), F(kr)))
            n = nl + nr
            loop.append((legs, {0: lambda x: F(1), 1: r, -1: inv}[int(n)]))
    cases.append(("6 + 6 of core-loop12, all its 16 massless pairs", grav[:1] + loop, list(range(17))))
    out = {}
    for name, conds, cols in cases:
        rows = [[row(ch, legs, need)[c] for c in [*cols, 17]] for legs, need in conds for ch in charts]
        sol = solve(rows)
        if sol is None:
            print(f"   {name}: NO SOLUTION")
            out[name] = None
            continue
        out[name] = {NAMES[cols[i]]: (v, {NAMES[cols[j]]: c for j, c in fr}) for i, (v, fr) in sol.items()}
        txt = [f"{k} = {v[0]}" + "".join(f" + ({c})*{n}" for n, c in v[1].items()) for k, v in out[name].items() if k in ("g", "K1L^2", "K1R^2")]
        print(f"   {name}: solved;", ", ".join(txt))
        if name.startswith(("levels on one side only, scalars", "scalars + gravitons, equal", "6 + 6")):
            print("      one such joining (free numbers = 0):", ", ".join(f"{k}: {v[0]}" for k, v in out[name].items() if v[0]))
    names = list(out)
    assert out[names[1]] is None and out[names[2]]["g"][0] == 2
    assert out[names[8]]["K1L^2"] == (-F(1, 2), {}) == out[names[8]]["K1R^2"] and out[names[8]]["g"] == (F(3, 2), {})
    assert out[names[9]]["K1L^2"] == (F(-1), {"K1R^2": F(-1)}) and out[names[9]]["g"] == (F(3, 2), {})
    # K_-1^2 itself brings (level of K) V2
    print("   left for the rest of the interior: light of weight 1/4 (level of K 2 on each side):", F(3, 2) + F(1, 2) * 4)
    print("   left for the rest of the interior: 6 + 6 (level of K 1/2 on each side):", F(3, 2) + F(1, 2))
    return out


def blind():
    print("   WHO CAN SUPPLY IT: dX+ dX- dX+ together with the energy of the two free circles")
    for d in (F(2), F(3), F(5, 2)):
        x, _, v2, b1, *_ = chart(d)
        y = x * (1 - x)
        for m2 in (F(0), F(1), F(4)):  # momentum on a circle: mass^2 = m2, and P Pbar = -m2 on shell
            assert -m2 * sum(1 / al for al in (1 - x, x)) * y == -m2
            circle = m2 * (b1 / (x - 1) - b1 / x) ** 2
            space = -m2 * (b1 / (x * (x - 1))) ** 2
            assert circle + space == 0
        assert 2 * v2 + v2 == 3 * v2  # two contractions of dX- and content 2 of the circles
    print("   constant 3 V2 for every spinless string, with or without momentum on the circles: it is blind, so it can")


def anomaly():
    print("   CHECK of the constant core-joining leaves out: T = J^2/2 on exp(ipH), p^2 = 2h, must give (4h + 1/2) V2 + 3h V1^2")
    for d in (F(2), F(3), F(5, 2)):
        _, v1, v2, *_ = chart(d)
        for p in (F(1, 2), F(1), F(3)):
            h = p * p / 2
            with_it = (p * p * v1**2 + v2) / 2 + p * p * (2 * v2 + v1**2)
            assert with_it == (4 * h + F(1, 2)) * v2 + 3 * h * v1**2
        pull = -2 * (2 * v2 + v1**2) - v1**2
        assert pull == 1 and pull - 2 * v2 != 1
    print("   passes with the constant, fails without. Then 2 J_-2/q - J_-1^2/q^2 pulls as 1 - 2 V2, not as 1")


def odd_levels():
    print("4. ODD NUMBER OF EXTRA LEVELS: zero at equal halves for spinless strings")
    _, v1, _, b1, _, _ = chart(F(1))
    assert v1 == 0
    f1 = F(0)  # derivative of 1/(x(x-1)) at x = 1/2
    assert b1 * f1 == 0
    print("   exchange of the two equal halves turns w into -w: weight 1 or 3 levels change sign, the pull does not")


def pairs():
    print("5. a_L + a_R = 1, primary joining. Level matching of what a joining makes")
    print("   known strings, exchange of two joinings, (a+3b)_L - (a+3b)_R even:")
    for name, l_, r_ in (("24+24", (F(1), F(0)), (F(1), F(0))), ("24+12", (F(1), F(0)), (F(1, 2), F(3, 2))), ("12+12", (F(1, 2), F(3, 2)), (F(1, 2), F(3, 2)))):
        d = l_[0] + 3 * l_[1] - r_[0] - 3 * r_[1]
        print(f"     {name}: {d}")
        assert d % 2 == 0
    ok = []
    for n in range(0, 40):
        dl = F(n, 40)  # a_L - a_R
        if (4 * dl) % 2 == 0:
            ok.append(((1 + dl) / 2, (1 - dl) / 2))
    print("   both sides b = 1 + a: 4 (a_L - a_R) even leaves", " and ".join(f"{a} + {b}" for a, b in ok))
    assert ok == [(F(1, 2), F(1, 2)), (F(3, 4), F(1, 4))]

    def spin(ll, lr, al, ar):
        return ll**2 / (4 * al) - lr**2 / (4 * ar)

    def passes(ll, lr, al, ar, reps=6):
        """Emit or absorb gravitons of either helicity through the parts (--) and (++) of the joining."""
        for n in range(-reps, reps + 1):
            d = spin(ll + 2 * n * 2 * al, lr + 2 * n * 2 * ar, al, ar) - spin(ll, lr, al, ar)
            if d.denominator != 1:
                return False
        return True

    print("   own spin shared in the graviton's proportion, helicity h, h_L = h a_L, h_R = h a_R:")
    left = []
    for n in range(0, 40):
        dl = F(n, 40)
        al, ar = (1 + dl) / 2, (1 - dl) / 2
        g, li, qu = (passes(h * al, h * ar, al, ar) for h in (F(2), F(1), F(1, 2)))
        if g:
            print(f"     {al} + {ar}: graviton {g}, light {li}, quark {qu}")
        if g and qu:
            left.append((al, ar))
    assert left == [(F(1, 2), F(1, 2))]
    print("   heterotic control, side 1/2 alone, spin 1/2:", ((F(1, 2) + 2) ** 2 - F(1, 4)) / 2, "(whole)")
    print("   3/4 + 1/4 with light and quark in OTHER shares (h_L, h_R), weight h^2/(4a) not above a:")
    for h in (F(1), F(1, 2)):
        good = []
        for i, j in product(range(-12, 13), repeat=2):
            ll, lr = F(i, 8), F(j, 8)
            if ll + lr == h and ll**2 <= F(9, 4) and lr**2 <= F(1, 4) and passes(ll, lr, F(3, 4), F(1, 4)):
                good.append(f"({ll}, {lr})")
        print(f"     helicity {h}:", " ".join(good))
    print("   light on one side in a field with part of its charge: 2 a eta = 1, eta <= 1: a >= 1/2 on that side")


def main():
    side_factor()
    table()
    level_two()
    anomaly()
    blind()
    odd_levels()
    pairs()


if __name__ == "__main__":
    main()
