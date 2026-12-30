# ruff: noqa: E501
"""core-places: the sums with D/2 + 1 places, used for D and used again for the charges. Exact, a few seconds.

One place = one factor of the charge matrix c + w + Y (colour, weak force, hypercharge); gravity takes places two at a time.
A field and its antifield are the same field, so they must add the same: hand(anti) x (-1)^places = hand.
Closed string: the sum may be paid by one two-form, K x (anything), K = k3 tr c^2 + k2 tr w^2 + kY Y^2 / 2 - tr R^2 / 2, levels > 0.
Sums here: left-handed minus right-handed.  In D = 4 also written with left-handed fields only (u, d, e, n = antiparticles).
Output: agents/opus-5.5-high/data/core_places.txt
"""

from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path

import sympy as sp

c1, c2, w, y, p = sp.symbols("c1 c2 w y p")
q, u, d, le, e, n, s, t, h = sp.symbols("q u d l e n s t h")
R = sp.Rational
out = []


def say(*a):
    out.append(" ".join(str(x) for x in a))


# (hand, name, colour, weak, Y) of the particles
FAMILY = [(1, "Q", 1, 1, R(1, 6)), (1, "L", 0, 1, -R(1, 2)), (-1, "u", 1, 0, R(2, 3)), (-1, "d", 1, 0, -R(1, 3)), (-1, "e", 0, 0, -R(1))]


def states(f):
    _, _, c, v, Y = f
    return [a + b + Y * y for a in ([c1, c2, -c1 - c2] if c else [0]) for b in ([w, -w] if v else [0])]


def polynomial(places, gravity=True):
    """Sum over the family of [charge^places / places!] with one and only one power of p = tr R^2 kept."""
    P = 0
    for f in FAMILY:
        for x in states(f):
            P += f[0] * x**places / factorial(places)
            if gravity:
                P -= f[0] * p * x ** (places - 2) / factorial(places - 2) / 48
    return sp.expand(P)


def fillings(m):
    """Ways to fill m places that can be non-zero: colour 2, 3, 4..., weak 2, 4..., gravity 2, 4..., Y any."""
    r = []
    for c, v, g in product(range(m + 1), repeat=3):
        Y = m - c - v - g
        if Y >= 0 and c != 1 and v % 2 == 0 and g % 2 == 0 and (c or v or Y):
            r.append("C" * c + "W" * v + "G" * g + "Y" * Y)
    return r


def part(m, c, v, Y):
    """Coefficient of tr C^c tr W^v Y^Y: the net sum of Y^Y over fields that have what is asked."""
    return sum(f[0] * (1 if c else (3 if f[2] else 1)) * (1 if v else (2 if f[3] else 1)) * f[4] ** Y for f in FAMILY if (f[2] or not c) and (f[3] or not v))


def payer(places):
    """Levels > 0 for which K divides the polynomial (to first order in p); None if there are none.

    Gauge part first: K = 0 is used to remove y^2, what is left must vanish and gives 2 k3/kY = a3, 2 k2/kY = a2.  Then the p-part is linear.
    """
    P = polynomial(places)
    if P == 0:
        return "nothing to pay"
    P0, Pp = P.subs(p, 0), P.coeff(p, 1)
    a3, a2, lam = sp.symbols("a3 a2 lam")
    vs = [c1, c2, w, y]
    K0 = y**2 + 2 * a3 * (c1**2 + c1 * c2 + c2**2) + 2 * a2 * w**2
    rest = sp.rem(sp.Poly(P0, y), sp.Poly(K0, y))
    eqs = {sp.factor(g) for co in rest.all_coeffs() for g in sp.Poly(co, c1, c2, w).coeffs() if g != 0}
    good = []
    for z in sp.solve(list(eqs), [a3, a2], dict=True) if eqs else []:
        if not (z.get(a3, 0) > 0 and z.get(a2, 0) > 0):
            continue
        K1 = K0.subs(z)
        X = sp.cancel(P0 / K1)
        un, X1 = [], 0
        for ex in product(range(places - 3), repeat=4):
            if sum(ex) == places - 4:
                un.append(sp.Symbol(f"b{len(un)}"))
                X1 += un[-1] * sp.prod(v**i for v, i in zip(vs, ex, strict=True))
        lin = sp.Poly(sp.expand(K1 * X1 - lam * X / 2 - Pp), *vs).coeffs()
        r = sp.solve(lin, [*un, lam], dict=True)
        if r and r[0][lam] > 0:
            good.append(f"k3 = {z[a3] / r[0][lam]}, k2 = {z[a2] / r[0][lam]}, kY = {2 / r[0][lam]}")
    return good or f"none (must vanish, a3 = 2 k3/kY, a2 = 2 k2/kY: {sorted(map(str, eqs), key=len)[:2]})"


def table():
    say("## 1. Table of places, one observed family, left minus right")
    for D in (2, 4, 6, 8, 10):
        m = D // 2 + 1
        flips = m % 2 == 1
        # independent check: conjugation flips D/2 - 1 of the spin signs
        assert flips == ((D // 2 - 1) % 2 == 1)
        bad = {}
        for f in fillings(m):
            if "G" in f:
                continue
            x = part(m, f.count("C"), f.count("W"), f.count("Y"))
            if x:
                bad[f] = str(x)
        say(f"D = {D}: {m} places, antiparticle changes hand: {flips}; fillings {len(fillings(m))}; not zero: {bad or 'none'}")
        say("    levels that let one two-form pay everything:", payer(m))
    say("fillings of three places:", fillings(3))
    say("smallest number of places with colour AND weak force in one sum: 2 + 2 = 4 (D = 6); smallest ODD number: 3 + 2 = 5 (D = 8)")


def any_charges():
    say("\n## 2. The two sums that no choice of charges repairs")
    say("D = 2, weak.weak: 3 (Q) + 1 (L) = 4; colour.colour: 2 - 1 - 1 = 0, so a payer (it pays both in proportion to the levels) pays nothing")
    say("D = 8, colour^3 weak^2: 1 (Q only); colour^3 gravity^2 and colour^5: 2 - 1 - 1 = 0, so the payer pays nothing")


def charges():
    say("\n## 3. Three places, one of them for Y: the charges (left-handed fields)")
    ccy, wwy = 2 * q + u + d, 3 * q + le
    ggy = 6 * q + 3 * u + 3 * d + 2 * le + e
    yyy = 6 * q**3 + 3 * u**3 + 3 * d**3 + 2 * le**3 + e**3
    b = {u: -q + t, d: -q - t, le: -3 * q}
    assert sp.expand(ccy.subs(b)) == 0 == sp.expand(wwy.subs(b))
    E = sp.solve(ggy.subs(b), e)[0]
    say("colour.colour.Y, weak.weak.Y, gravity.gravity.Y give u + d = -2q, l = -3q, e =", E)
    cub = sp.factor(yyy.subs(b).subs(e, E))
    say("Y.Y.Y becomes", cub, "= 0  ->  t = +-3q (u, d = 2q, -4q or exchanged) or q = 0 (u = -d, the rest 0)")
    assert sp.expand(cub - 18 * q * (9 * q**2 - t**2)) == 0
    z = sp.factor(yyy.subs(b))
    say("without gravity:", z, "= 0")
    v, x = sp.symbols("v x")
    f = sp.factor(sp.together(yyy.subs(b).subs(q, 1).subs({e: 6 / (v + x), t: 3 * (v - x) / (v + x)})))
    say("   with q = 1, e = 6/(v+x), t = 3(v-x)/(v+x):", f, "= 0  ->  v^3 + x^3 = 1, rational only v or x = 0 (Fermat, Euler): gravity not needed if charges are fractions")
    assert sp.simplify(f * (v + x) ** 3 + 216 * (v**3 + x**3 - 1)) == 0 or sp.simplify(f * (v + x) ** 3 - 216 * (1 - v**3 - x**3)) == 0
    bb = {**b, e: 3 * q + s, n: 3 * q - s}
    assert sp.expand((ggy + n).subs(bb)) == 0
    say("with a right neutrino (e, n = 3q +- s):", sp.factor((yyy + n**3).subs(bb)), "= 0  ->  s = +-t: one free number, Y + a (B - L)")
    BL = {q: R(1, 3), u: -R(1, 3), d: -R(1, 3), le: -1, e: 1, n: 1}
    Yv = {q: R(1, 6), u: -R(2, 3), d: R(1, 3), le: -R(1, 2), e: 1, n: 0}
    a = sp.Symbol("a")
    mix = {k: Yv[k] + a * BL[k] for k in Yv}
    assert all(sp.expand(g.subs(mix, simultaneous=True)) == 0 for g in (ccy, wwy, ggy + n, yyy + n**3))
    say("   checked for every a")
    say("equations left out one by one (no right neutrino, q = 1, real charges, near the observed solution):")
    eqs = {"CCY": ccy, "WWY": wwy, "GGY": ggy, "YYY": yyy}
    at = {q: 1, u: -4, d: 2, le: -3, e: 6}
    assert all(g.subs(at) == 0 for g in eqs.values())
    full = sp.Matrix([[sp.diff(g, z).subs(at) for z in (u, d, le, e)] for g in eqs.values()])
    say("   all four: rank", full.rank(), "of 4 unknowns, isolated")
    for i, name in enumerate(eqs):
        rk = full.extract([j for j in range(4) if j != i], range(4)).rank()
        say(f"   without {name}: rank {rk}, a continuous family of real charges")
        assert rk == 3


def photon():
    say("\n## 4. The common factor: photon = T3 + Y, and what each sum says")
    say("left up, down, neutrino, electron: q + 1/2, q - 1/2, l + 1/2, l - 1/2")
    pr, ne, el, nu = 3 * q + R(1, 2), 3 * q - R(1, 2), le - R(1, 2), le + R(1, 2)
    say("proton + electron =", sp.expand(pr + el), "= the weak.weak.Y sum: hydrogen is neutral with that sum alone")
    say("neutron + neutrino =", sp.expand(ne + nu), "= the same sum")
    m = {u: -q - R(1, 2), d: -q + R(1, 2), le: -3 * q, e: 3 * q + R(1, 2)}
    say("if every charged particle has a partner of the other hand: colour.colour.Y =", sp.expand((2 * q + u + d).subs(m)))
    G = sp.factor((6 * q + 3 * u + 3 * d + 2 * le + e).subs(m))
    C = sp.factor((6 * q**3 + 3 * u**3 + 3 * d**3 + 2 * le**3 + e**3).subs(m))
    N = sp.expand(nu.subs(m))
    assert sp.expand(G - N) == 0 and sp.expand(C - N**3) == 0
    say("   gravity.gravity.Y =", G, "= charge of the neutrino;  Y.Y.Y =", C, "= the same, cubed.  Both say: neutral neutrino, q = 1/6")
    A = {k: v.subs(q, R(1, 6)) for k, v in m.items()}
    say("   q = 1/6, then", A)


def completion():
    say("\n## 5. One quark Q = (3, 2) with Y = q not 0: the fewest companions")
    good = []
    for a, b, c in product(range(5), range(4), range(4)):
        # a antitriplets, b doublets, c singlets; colour^3: a = 2.  weak^2 Y: 3q + sum l = 0 needs b >= 1.  gravity: 2 sum l + sum e = 0 needs c >= 1
        if a == 2 and b >= 1 and c >= 1 and (3 + b) % 2 == 0:
            good.append((a + b + c, a, b, c))
    say("pieces besides Q (total, antitriplets, doublets, singlets):", sorted(good)[:3])
    say("with (3bar, 2) of charge q' instead: colour^2 Y gives q' = -q, the mirror: no hand")


def doublets():
    say("\n## 6. Weak doublets must be even in number (Witten): the examples of core-family section 4")
    for nm, Q, L in (("1/2: two quark families + quark multiplet -1/3", 3, 0), ("1/3: quark family + quark multiplet -1/6", 2, 0), ("1/4: quark multiplet -1/12 + lepton multiplet 1/4", 1, 1), ("1/6: quark multiplet 0 alone", 1, 0)):
        N = 3 * Q + L
        say(f"   {nm}: {N} doublets,", "even" if N % 2 == 0 else "ODD: not consistent as written; doubled it is")
    say("   halves: 3 (n_Q + z) + n_L with n_L = n_Q - 2z is 4 n_Q + z: z must be even")


def heavy_force():
    say("\n## 7. A force that the two-form pays (its boson is heavy) is not fixed")
    x = {q: 0, u: 1, d: 1, le: 2, e: 14}
    a3, a2 = (2 * q + u + d).subs(x) / 2, (3 * q + le).subs(x) / 2
    g = (6 * q + 3 * u + 3 * d + 2 * le + e).subs(x) / 24
    cu = (6 * q**3 + 3 * u**3 + 3 * d**3 + 2 * le**3 + e**3).subs(x)
    k = R(cu, 3)
    wt = max(R(1, 3) + R(1, 4), R(1, 3) + 1 / k, R(1, 4) + 4 / k, R(196) / k)
    say(f"   charges (Q, u, d, L, e) = 0, 1, 1, 2, 14: colour {a3}, weak {a2}, gravity {g}, level {k}, largest cost {wt} < 1: allowed")
    assert a3 == a2 == g == 1 and wt < 1


def cost():
    say("\n## 8. Cost of each piece at levels (1, 1, 5/3), limit 1")
    k = F(5, 3)
    for nm, c, v, Y in (("Q", 1, 1, F(1, 6)), ("u", 1, 0, F(2, 3)), ("d", 1, 0, F(1, 3)), ("L", 0, 1, F(1, 2)), ("e", 0, 0, F(1))):
        say("  ", nm, F(c, 3) + F(v, 4) + Y * Y / k)


if __name__ == "__main__":
    for f in (table, any_charges, charges, photon, completion, doublets, heavy_force, cost):
        f()
    txt = "\n".join(out) + "\n"
    print(txt)
    o = Path(__file__).resolve().parents[1] / "data" / "core_places.txt"
    o.parent.mkdir(exist_ok=True)
    o.write_text(txt)
