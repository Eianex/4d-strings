# ruff: noqa: E501
"""core-partner: what gravity asks of the joining of strings, checked exactly.

One side: cost a, content c, own spin current J of level k, neutral current A of level kappa.
String 1 at z = 1 (length 1 - x), string 2 at z = 0 (length x), joining at z = x, y = x (1 - x).
"""

from fractions import Fraction as F
from itertools import product

import sympy as sp

x, e, z = sp.symbols("x e z")
Y = x * (1 - x)
R = sp.Rational


# ---------------------------------------------------------------- 1. short graviton: the geometry
def geometry():
    print("1. A SHORT GRAVITON, first order in its length e: where the 1/n of the push comes from")
    w0 = sp.series(z * sp.exp(e / (1 - e) * sp.log(1 - z)), e, 0, 2).removeO()
    t = sp.symbols("t")
    # map at infinity, inverse coordinate t = 1/z: 1/w = t exp(-e log(1 - t))
    w1 = sp.series(t * sp.exp(-e * sp.log(1 - t)), e, 0, 2).removeO()
    c0 = [sp.series(w0.coeff(e, 1), z, 0, 6).removeO().coeff(z, n + 1) for n in range(1, 5)]
    c1 = [sp.series(w1.coeff(e, 1), t, 0, 6).removeO().coeff(t, n + 1) for n in range(1, 5)]
    assert c0 == [-R(1, n) for n in range(1, 5)] and c1 == [R(1, n) for n in range(1, 5)]
    print("   incoming string: change of coordinate -z^(n+1)/n; outgoing: +t^(n+1)/n, n = 1..4: the operators L_n/n")
    print("   with dX+ at the joining this is the sum of (1/n) alpha_-n L_n, for any content and any cost")


# ---------------------------------------------------------------- 2. closure on heavy strings
class Fock:
    """Free bosons, orthonormal; a state is {tuple of (boson, mode) sorted: coefficient}; momenta mom[boson]."""

    def __init__(self, bosons, mom):
        self.d, self.mom = bosons, mom

    def osc(self, i, m, v):
        """a^i_m acting on v; [a_m, a_-m] = m."""
        out = {}
        for s, c in v.items():
            if m == 0:
                r, f = s, self.mom.get(i, 0)
            elif m < 0:
                r, f = tuple(sorted((*s, (i, -m)))), 1
            else:
                f = m * s.count((i, m))
                if not f:
                    continue
                r = list(s)
                r.remove((i, m))
                r = tuple(r)
            if f:
                out[r] = out.get(r, 0) + c * f
        return out

    def lm(self, m, v, top):
        """L_m, normal ordered, m not zero."""
        out = {}
        for i in range(self.d):
            for r in range(-top, top + 1):
                p, q = sorted((r, m - r))
                if abs(q) > top or abs(p) > top:
                    continue
                add(out, self.osc(i, p, self.osc(i, q, v)), R(1, 2))
        return out


def add(a, b, f=1):
    for s, c in b.items():
        a[s] = a.get(s, 0) + f * c


def dot(a, b):
    tot = 0
    for s, c in a.items():
        if s in b:
            n = 1
            for q in set(s):
                n *= sp.factorial(s.count(q)) * q[1] ** s.count(q)
            tot += c * b[s] * n
    return tot


def closure_formula():
    """The n-dependence, term by term, from commutators; checked by the direct Fock computation below."""
    c, a, k, kap, n, b = sp.symbols("c a k kappa n b")
    pairs = -2 * n**2 * (n - 1)
    lnorm = c / 12 * (n**3 - n) + 2 * n * b
    cur = (k + kap) * n**3
    mass = 2 * n * (n + b - a)
    tot = sp.expand(pairs + lnorm + cur - mass)
    assert sp.expand(tot - ((c / 12 + k + kap - 2) * n**3 - (c / 12 - 2 * a) * n)) == 0
    return tot


def fock_check():
    """||L_-n u||^2 + level n^3 + pair terms by brute force on oscillators."""
    print("2. HEAVY STRINGS: two states alpha^1_-n u and alpha^2_-n u, closure of the pushes")
    closure_formula()
    for c in (4, 6, 12):
        f = Fock(c, {})
        for n in (1, 2, 3):
            # E-part: <1| [E1, E2] |2> with E^i = sum_{m>0} (1/m)(alpha^i_-m L_m - L_-m alpha^i_m)
            def ee(i, v, f=f, n=n):
                out = {}
                for m in range(1, n + 2):
                    add(out, f.osc(i, -m, f.lm(m, v, n + 1)), R(1, m))
                    add(out, f.lm(-m, f.osc(i, m, v), n + 1), -R(1, m))
                return out

            one, two = {((0, n),): 1}, {((1, n),): 1}
            val = dot(one, ee(0, ee(1, two))) - dot(one, ee(1, ee(0, two)))
            # rotation: [E1, E2] must be -(2 (L0 - a)) x generator; compare with the formula at k = kappa = b = 0
            want = {s * (R(c, 12) * (n**3 - n) - 2 * n**2 * (n - 1)) for s in (1, -1)}
            assert val in want, (c, n, val, want)
    print("   geometric part on oscillators, contents 4, 6, 12 and n = 1, 2, 3: (c/12)(n^3 - n) - 2 n^2 (n - 1), exact")
    for k in (F(1, 2), F(3, 2), F(5, 2)):
        for n in (1, 2, 3):
            f = Fock(3, {})
            rk = sp.sqrt(R(k.numerator, k.denominator))

            def jj(i, v, f=f, n=n, rk=rk):
                out = {}
                j, sg = (1, 1) if i == 0 else (0, -1)
                for m in range(1, n + 2):
                    add(out, f.osc(j, -m, f.osc(2, m, v)), sg * rk)
                    add(out, f.osc(2, -m, f.osc(j, m, v)), sg * rk)
                return out

            one, two = {((0, n),): 1}, {((1, n),): 1}
            val = dot(one, jj(0, jj(1, two))) - dot(one, jj(1, jj(0, two)))
            assert abs(val) == R(k.numerator, k.denominator) * n**3, (k, n, val)
    print("   own spin part: level x n^3, exact")
    print("   sum: (c/12 + k + kappa - 2) n^3 - (c/12 - 2a) n = 0 for all n, so c = 24 a and 2a + k + kappa = 2")
    print("   pieces of the push without alpha, of one side or of both at once, do not enter these two states")


def sides():
    print("   side by side: least own spin level for the graviton half against the level allowed, 2 - 2a")
    rows = [("24", F(1), None), ("12", F(1, 2), F(1)), ("18 (with 6)", F(3, 4), F(3, 2)), ("6 (with 18)", F(1, 4), F(1, 2)),
            ("6 (with 6), core-loop12", F(1, 4), F(5, 2)), ("8, cost 1/3, R14881", F(1, 3), F(2))]
    ok = []
    for name, a, k in rows:
        lim = 2 - 2 * a
        if k is None:
            print(f"     {name}: no own spin, 2a = {2 * a}: passes")
            ok.append(name)
            continue
        good = k <= lim
        print(f"     {name}: has {k}, allowed {lim}: {'passes' if good else 'FALLS'}")
        if good:
            ok.append(name)
    assert ok == ["24", "12", "6 (with 18)"]
    # any pair: own spin of one half at most sqrt(2 a k) <= 2 sqrt(a (1 - a)) <= 1, so 2 = 1 + 1
    best = [(i, j) for i, j in product(range(1, 40), repeat=2) if F(i, 40) * (1 - F(i, 40)) >= F(1, 4) and F(j, 40) * (1 - F(j, 40)) >= F(1, 4)]
    assert best == [(20, 20)]
    print("   both below 1: spin of a half <= 2 sqrt(a(1-a)) <= 1, so 2 = 1 + 1 only at 1/2 + 1/2")


# ---------------------------------------------------------------- 3. the collision of core-onecharge
def mode(e1, e2, eo):
    """Unit mode of the graviton's field on the outgoing string, charges at 1, 0 and at the joining."""
    return sp.expand(e1 * x - e2 * (1 - x) + eo * (2 * x - 1))


def collision():
    print("3. HOSTILE READING OF core-onecharge: norms, own program, sum over all states of the first level")

    def half(a, e1, e2, eo, mom, rem=0):
        """One side: pole factor squared times the norm of its first level (mom: a dX sits here)."""
        fac = (1 - x) ** (4 * a * e1 * eo) * x ** (4 * a * e2 * eo)
        if not mom:
            return fac  # weight already one above the lowest: nothing to excite
        return fac * (Y + 2 * a * mode(e1, e2, eo) ** 2 + 2 * rem * (2 * x - 1) ** 2) / Y

    for al in (R(1, 2), R(3, 4)):
        ar = 1 - al
        g = Y**4 * half(al, 1, -1, -1, 1) * half(ar, 1, -1, -1, 1)
        a_part = sp.factor(sp.simplify(g + g.subs(x, 1 - x)))
        nb, nc = sp.symbols("n_R n_L")
        b = Y**4 * half(al, 1, -1, 1, 1) * half(ar, 1, -1, 1, 0) * nb
        c = Y**4 * half(al, 1, -1, 1, 0) * half(ar, 1, -1, 1, 1) * nc
        if al != ar:
            # the piece without dX has own spin 1 - (graviton half); only the total spin 1 enters: ((1-x)/x)^2
            b = Y**3 * ((1 - x) / x) ** 2 * (Y + 2 * al * mode(1, -1, 1) ** 2) * nb
            c = Y**3 * ((1 - x) / x) ** 2 * (Y + 2 * ar * mode(1, -1, 1) ** 2) * nc
            n0 = sp.symbols("n_0")
            tot = sp.expand(sp.simplify(a_part + b + b.subs(x, 1 - x) + c + c.subs(x, 1 - x) + n0 * Y**4 - 1))
            sol = sp.solve(sp.Poly(tot, x).coeffs(), [nb, nc, n0], dict=True)
            print(f"   costs {al} + {ar}, graviton(+2) + graviton(-2): {sol}")
            assert sol == [{nb: 6, nc: 10, n0: sol[0][n0]}] and sol[0][n0] >= 0
        else:
            one = sp.simplify(Y**2 * half(al, 1, -1, -1, 1))
            m = sp.symbols("m")
            tot = sp.expand(sp.simplify(one + one.subs(x, 1 - x) + m * Y**2 - 1))
            sol = sp.solve(sp.Poly(tot, x).coeffs(), m, dict=True)
            print(f"   costs 1/2, one side alone: norm of the inner piece {sol}")
            assert sol == [{m: 6}]
    al, ar = R(3, 4), R(1, 4)
    pull = sp.simplify(Y**4 * half(al, 1, -1, -1, 1) * half(ar, 1, 1, -1, 1))
    piece = sp.simplify(Y**4 * half(al, 1, -1, 1, 1) * half(ar, 1, 1, -1, 0))
    print("   graviton(+2) + W(-1): pull", sp.factor(pull), "; piece n_R x", sp.factor(piece))
    assert (pull.subs(x, 1), pull.subs(x, 0), piece.subs(x, 0), piece.subs(x, 1)) == (1, 0, 1, 0)
    print("   ends must be equal: n_R = 1, against 6. Confirmed, if W is a string of the theory")
    pull = sp.simplify(Y**2 * half(R(1, 2), 1, -1, -1, 1))
    tot = sp.expand(sp.simplify(pull + pull.subs(x, 1 - x) + 6 * Y**2))
    other = sp.simplify(Y**2 * half(R(1, 2), 1, 1, -1, 1))
    assert tot == 1 and other == 1
    print("   control 12 + 12, graviton + W(0): left sum", tot, ", right", other, ": no contradiction")


def controls():
    """Side of 24, nothing at the joining: massless alpha^e1 at 1 and alpha^e2 at 0 into the first level."""
    c = sp.symbols("c")
    r = sp.sqrt(Y)  # |p+| = |p-|, p+ p- = y
    z1, z2, b1, b2 = x, -(1 - x), -x / (1 - x), (1 - x) / x

    def total(e2):
        # constant parts of the two vertices after the change of coordinates
        a1, a2 = b1 * r - r, -b2 * r - r
        contr = 1 if e2 == "-" else 0
        f = [sp.Integer(0)] * 6  # a+a+, a+a-, a-a-, a+_-2, a-_-2, number
        c0 = contr + a1 * a2
        # exponential: linear p (z1 - z2) = p, quadratic p (z1^2 - z2^2)/2
        lin, qua = r * (z1 - z2), r * (z1**2 - z2**2) / 2
        f[0] += c0 * lin**2 / 2
        f[1] += c0 * lin**2
        f[2] += c0 * lin**2 / 2
        f[3] += c0 * qua
        f[4] += c0 * qua
        # first vertex creates alpha^+: a+_-1 + z1 a+_-2, times a2; second creates alpha^e2, times a1
        f[0] += a2 * lin
        f[1] += a2 * lin
        f[3] += a2 * z1
        if e2 == "-":
            f[1] += a1 * lin + 1
            f[2] += a1 * lin
            f[4] += a1 * z2
        else:
            f[0] += a1 * lin + 1
            f[1] += a1 * lin
            f[3] += a1 * z2
        # outgoing coordinate, second order: -(y/2) L_-2 on the lowest state; L_-2 = a+a- + (1/2) sum over c - 2 others
        f[1] += -Y / 2 * c0
        others = (c - 2) * (Y / 4 * c0) ** 2 * 2
        s = 2 * f[0] ** 2 + f[1] ** 2 + 2 * f[2] ** 2 + 2 * f[3] ** 2 + 2 * f[4] ** 2 + others
        return sp.factor(sp.simplify(s)), sp.factor(sp.simplify(2 * f[0] ** 2)), sp.factor(sp.simplify(2 * f[2] ** 2))

    for e2 in ("-", "+"):
        tot, up, down = total(e2)
        num = sp.Poly(sp.expand(sp.numer(sp.together(tot - tot.subs(x, R(1, 3))))), x)
        sol = sp.solve([q for q in num.coeffs() if q != 0], c, dict=True)
        val = sp.simplify(tot.subs(c, 24))
        print(f"   control, side of 24, polarisations + and {e2}: independent of x only for content {sol}; sum there {val}; ends {up}, {down}")
        assert sol == [{c: 24}] and not val.has(x)
    print("   so 24 + 24 and 24 + 12 pass (24 above, 12 as computed), and a wrong content is seen")


# ---------------------------------------------------------------- 4. exchange of two joinings
def exchange():
    print("4. EXCHANGE OF TWO JOININGS: power of the distance d between them, per side: h' - 3b - a")
    zp, zm, s = sp.symbols("zp zm s")
    f = (z - zp) * (z - zm)
    assert sp.expand(sp.diff(f, z).subs(z, zp) + sp.diff(f, z).subs(z, zm)) == 0
    assert sp.expand(sp.diff(f, z).subs(z, zp) - (zp - zm)) == 0
    del s
    print("   rho'' at the two points is +d and -d times a smooth factor; each vertex has rho''^(-(a+b)/2), O O has d^(h'-2b)")
    cases = {"24 + 24": (F(1), F(0), F(1), F(0)), "24 + 12": (F(1), F(0), F(1, 2), F(3, 2)), "12 + 12": (F(1, 2), F(3, 2)) * 2,
             "18 + 6": (F(3, 4), F(7, 4), F(1, 4), F(5, 4)), "6 + 6, levels 1 + 1": (F(1, 4), F(9, 4)) * 2,
             "6 + 6, levels 2 + 0": (F(1, 4), F(13, 4), F(1, 4), F(5, 4)), "15 + 9": (F(5, 8), F(13, 8), F(3, 8), F(11, 8))}
    for name, (al, bl, ar, br) in cases.items():
        v = al + 3 * bl - ar - 3 * br
        assert bl + br == 6 - 3 * (al + ar)
        print(f"     {name}: {v}, even: {v % 2 == 0}")
    assert all((c[0] + 3 * c[1] - c[2] - 3 * c[3]) % 2 == 0 for n, c in cases.items() if n != "15 + 9")


# ---------------------------------------------------------------- 5. an 18 + 6 loop with one graviton
def poly_mul(a, b, top):
    out = {}
    for (w, s), c in a.items():
        for (v, t), d in b.items():
            if w + v <= top:
                out[w + v, s + t] = out.get((w + v, s + t), 0) + c * d
    return out


def osc(count, hel, top):
    """Oscillators: count neutral bosons and, if hel, one pair of helicity +1 and -1."""
    out = {(F(0), F(0)): 1}
    spins = [F(0)] * count + ([F(1), F(-1)] if hel else [])
    for n in range(1, int(top) + 1):
        for s in spins:
            geo = {(F(n * j), s * j): 1 for j in range(int(top) // n + 1)}
            out = poly_mul(out, geo, top)
    return out


def loop18(levels=3):
    print("5. THE 18 + 6 LOOP OF core-loop12 READ WITH GRAVITON (3/2, 1/2)")
    top = F(levels) + 1
    rng = range(-7, 8)
    a2 = [{}, {}]
    for m, n in product(rng, repeat=2):
        for i, sh in ((0, F(0)), (1, F(1, 3))):
            w = (m + sh) ** 2 + (m + sh) * (n + sh) + (n + sh) ** 2
            if w <= top:
                a2[i][w, F(0)] = a2[i].get((w, F(0)), 0) + 1

    def scale(p, f):
        return {k: v * f for k, v in p.items()}

    def plus(p, q):
        out = dict(p)
        for k, v in q.items():
            out[k] = out.get(k, 0) + v
        return out

    a, c = a2
    a_a, c_c = poly_mul(a, a, top), poly_mul(c, c, top)
    e6 = [plus(poly_mul(a_a, a, top), scale(poly_mul(c_c, c, top), 2)), scale(poly_mul(a, c_c, top), 3)]
    assert e6[0][F(1), F(0)] == 72 and e6[1][F(2, 3), F(0)] == 27

    def e7(odd, spin):
        out = {}
        for q in range(-7, 8):
            if q % 2 != odd:
                continue
            u = {(F(q * q, 12), F(q, 2) if spin else F(0)): 1}
            out = plus(out, poly_mul(u, e6[0 if q % 3 == 0 else 1], top))
        return out

    def su2(odd, spin):
        out = {}
        for m in range(-5, 6):
            if m % 2 == odd and F(m * m, 4) <= top:
                key = F(m * m, 4), F(m, 2) if spin else F(0)
                out[key] = out.get(key, 0) + 1
        return out

    assert sum(v for (w, _), v in e7(1, True).items() if w == F(3, 4)) == 56
    assert sum(v for (w, _), v in e7(0, True).items() if w == 1) == 126
    lo, ro = osc(14 + 2, True, top), osc(2 + 2, True, top)

    def sides_(rep_a, rep_b):
        left = poly_mul(poly_mul(e7(rep_a, True), e7(rep_b, False), top), lo, top)
        right = poly_mul(poly_mul(su2(rep_a, True), su2(rep_b, False), top), ro, top)
        return left, right

    (l1, r1), (l2, r2) = sides_(1, 0), sides_(0, 1)

    def spectrum(n, pairs):
        out = {}
        for left, right in pairs:
            for (w, s), v in left.items():
                if w == F(3, 4) + n:
                    for (u, t), d in right.items():
                        if u == F(1, 4) + n:
                            out[s + t] = out.get(s + t, 0) + v * d
        return out

    for n in range(levels):
        bos, fer = spectrum(n, [(l1, r1), (l2, r2)]), spectrum(n, [(l1, r2), (l2, r1)])
        assert sum(bos.values()) == sum(fer.values())
        for name, sp_ in (("bosons", bos), ("fermions", fer)):
            hs = sorted(h for h in sp_ if h >= 0)
            assert all(sp_[h] == sp_[-h] for h in hs)
            mult = {str(h): sp_[h] - sp_.get(h + 1, 0) for h in reversed(hs)}
            if n == 0:
                print(f"   massless {name}: helicity: number", {str(h): sp_[h] for h in reversed(hs)})
            else:
                assert min(mult.values()) >= 0
                print(f"   level {n}, {name}: complete spin groups:", mult)
    m0 = spectrum(0, [(l1, r1), (l2, r2)])
    assert m0[F(2)] == 1 and m0[F(1)] == 28 and m0[F(0)] == 54 + 112
    print("   ONE graviton. Reading: N = 2 gravity with 27 vector groups and 28 matter groups")
    light = {}
    for (w, s), v in l1.items():
        for (u, t), d in r1.items():
            if w == F(3, 4) and u == F(1, 4) and s + t == 1:
                light[str(s), str(t)] = light.get((str(s), str(t)), 0) + v * d
    print("   how its 28 kinds of light share their spin (18 side, 6 side):", light)


def sharing():
    print("6. SPIN SHARING OF LIGHT IN 18 + 6")
    for u, v in ((F(1, 2), F(1, 2)), (F(1), F(0)), (F(3, 2), F(-1, 2)), (F(0), F(1))):
        eta = u / F(3, 2), v / F(1, 2)
        weight = u * u / 3, v * v
        ok = weight[0] <= F(3, 4) and weight[1] <= F(1, 4) and (2 * (u - v)).denominator == 1
        print(f"   ({u}, {v}): gravity reads {F(3, 2) * eta[0] + F(1, 2) * eta[1]}; read as 1 + 1 per half: {eta[0] + eta[1]}; fits: {ok}")


if __name__ == "__main__":
    geometry()
    fock_check()
    sides()
    collision()
    controls()
    exchange()
    loop18()
    sharing()
