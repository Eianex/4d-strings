"""core-four66: collisions of four strings with the 6 + 6 spectrum of core-loop12.

Exact arithmetic (fractions, integer q-series); a few seconds. Masses: M^2 = 4 (N + p^2/2) / alpha'.
Characters are Laurent polynomials in w, stored as {2 * J3: count}; "signed" means that states of
half whole spin count -1.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial

import sympy as sp
from core_loop12 import add, groups, level, mul, oscillator, side_of_six, tensor

X = sp.symbols("x")
LEV = 5


def signed(p):
    return {s: (-1) ** s * c for s, c in p.items() if c}


def divide(p):
    """Divide a symmetric signed character by 2 - w - 1/w (one N = 1 pair of supercharges)."""
    p = defaultdict(int, p)
    q = {}
    for s in range(max(k for k, c in p.items() if c), -99, -1):
        if not p[s]:
            continue
        q[s - 1] = c = -p[s]
        if s - 2 < -90:
            raise ValueError("not divisible")
        p[s] = 0
        p[s - 1] -= 2 * c
        p[s - 2] += c
    return q


def multiplets(p, times=1):
    """Number of supermultiplets by 2 * j of the spin j they are built on; negative = missing."""
    for _ in range(times):
        p = divide(p)
    return {j: (-1) ** j * n for j, n in groups(defaultdict(int, p)).items()}


def names(p):
    return {str(F(j, 2)): int(k) for j, k in sorted(p.items())}


def by_spin(p):
    return names(groups(defaultdict(int, p)))


def shortest_momentum():
    """Minkowski: a unimodular lattice in 4 dimensions has a vector of norm <= sqrt(32)/pi < 2."""
    return float(sp.sqrt(32) / sp.pi)


# ---------- sides ----------
def side_of_twelve():
    """8 positions (2 of space) and 8 fermions, signed, integer levels from 0."""
    r = {(0, 2): 1, (0, 0): 6, (0, -2): 1, (0, 1): -4, (0, -1): -4}
    for s in (2, -2) + (0,) * 6:
        r = mul(r, oscillator(s))
    for n in range(1, LEV + 1):
        for s in (1, -1):
            for _ in range(4):
                r = mul(r, {(0, 0): 1, (n, s): -1})
    return r


def side_of_24():
    """24 positions (2 of space); level counted so that the graviton has 0."""
    r = {(0, 0): 1}
    for s in (2, -2) + (0,) * 22:
        r = mul(r, oscillator(s))
    return {(n - 1, s): c for (n, s), c in r.items() if n <= LEV + 1}


def sides():
    b, f = side_of_six()
    six = {k: (-1) ** k[1] * c for k, c in add(b, f).items()}
    return {6: six, 12: side_of_twelve(), 24: side_of_24()}


# ---------- gravitino on the lightest string with momentum on a circle ----------
def three_quarters():
    """Q2 Q1^+ |2,2> is a unit vector v of J3 = 1; share of it with spin 2 and with spin 1.

    Fock space: spin 3/2 times the four states of two fermion modes c1^+ (raises J3), c2^+ (lowers).
    """
    # |2,2> = c1^+ |3/2>; v = c2^+ |3/2> up to phase; J- |2,2> = c2^+|3/2> + sqrt3 c1^+|1/2>.
    jm = {("2", F(3, 2)): 1, ("1", F(1, 2)): sp.sqrt(3)}
    norm = sum(c * c for c in jm.values())
    assert norm == 4  # j (j + 1) - m (m - 1) for j = m = 2
    share = sp.Rational(jm["2", F(3, 2)] ** 2, norm)
    return share, 1 - share


# ---------- four gravitons ----------
def wick_factor(lam, lamt):
    """Open bosonic gluons (- - + +) over the superstring ones, at exact rational momenta."""
    def an(a, b):
        return a[0] * b[1] - a[1] * b[0]

    def dot(a, b):
        return an(a[0], b[0]) * an(a[1], b[1])

    k = list(zip(lam, lamt, strict=True))
    eps = []
    for i in range(4):
        if i < 2:
            m = lamt[3]
            c = 1 / an(lamt[i], m)
            eps.append(((lam[i][0] * c, lam[i][1] * c), m))
        else:
            m = lam[0]
            c = 1 / an(m, lam[i])
            eps.append((m, (lamt[i][0] * c, lamt[i][1] * c)))
    s12, s23 = dot(k[0], k[1]), dot(k[1], k[2])
    # integrand: polynomials in z^a (1-z)^b, string 1 at 0, 2 at z, 3 at 1, 4 at infinity
    diff = {(0, 1): (-1, 1, 0), (0, 2): (-1, 0, 0), (1, 2): (-1, 0, 1)}

    def inv(i, j, n):
        sg, a, b = diff[min(i, j), max(i, j)]
        return (-n * a, -n * b), F(sg if i < j else -sg) ** n

    one = []
    for i in range(3):
        t = defaultdict(F)
        for j in range(3):
            if j != i:
                e, c = inv(i, j, 1)
                t[e] += c * dot(eps[i], k[j])
        one.append(t)
    one.append(defaultdict(F, {(1, 0): dot(eps[3], k[1]), (0, 0): dot(eps[3], k[2])}))

    def two(i, j):
        if j == 3:
            return {(0, 0): dot(eps[i], eps[3])}
        e, c = inv(i, j, 2)
        return {e: c * dot(eps[i], eps[j])}

    def prod(*ps):
        r = {(0, 0): F(1)}
        for p in ps:
            q = defaultdict(F)
            for (a, b), c in r.items():
                for (d, e), g in p.items():
                    q[a + d, b + e] += c * g
            r = q
        return r

    total = defaultdict(F)
    terms = [prod(*one)]
    for i, j in combinations(range(4), 2):
        m, n = (x for x in range(4) if x not in (i, j))
        terms.append(prod(two(i, j), one[m], one[n]))
        if i == 0:
            terms.append(prod(two(i, j), two(m, n)))
    for t in terms:
        for e, c in t.items():
            total[e] += c

    def shift(x, n):  # Gamma(x + n) / Gamma(x)
        r = F(1)
        for i in range(n):
            r *= x + i
        for i in range(-n):
            r /= x - 1 - i
        return r

    amp = sum(c * shift(s12, a + 1) * shift(s23, b + 1) / shift(s12 + s23, a + b + 2)
              for (a, b), c in total.items())
    sup = (an(lam[0], lam[1]) * an(lamt[2], lamt[3])) ** 2 / (s12 + s23)
    return -s12, -s23, s12 + s23, amp / sup


def momenta(a, b, c, d, e):
    """Rational spinors with total momentum zero."""
    lam = [(F(1), F(a)), (F(1), F(b)), (F(1), F(c)), (F(1), F(d))]
    l3, l4 = (F(e), F(1)), (F(2), F(e + 1))
    def an(x, y):
        return x[0] * y[1] - x[1] * y[0]
    m = an(lam[0], lam[1])
    t1 = tuple(-(an(lam[2], lam[1]) * l3[i] + an(lam[3], lam[1]) * l4[i]) / m for i in (0, 1))
    t2 = tuple(-(an(lam[0], lam[2]) * l3[i] + an(lam[0], lam[3]) * l4[i]) / m for i in (0, 1))
    return lam, [t1, t2, l3, l4]


def spins(n, power, same):
    """Norms by spin of the residue at level n. power = number of sides of 24.

    same: two gravitons of equal helicity (Legendre); else opposite (d^J_44).
    """
    t, u = -sp.Rational(n) * (1 - X) / 2, -sp.Rational(n) * (1 + X) / 2
    r = sp.Integer(1)
    for i in range(1, n):
        r *= (t + i) ** 2
    r = r / factorial(n) ** 2 * n**4
    r *= (1 - t * u / (1 + n) if same else 1 - n * u / (1 + t)) ** power
    r = sp.Poly(sp.cancel(sp.together(r)), X)
    out, off = {}, 0 if same else 4
    while not r.is_zero:
        d = r.degree()
        q = sp.Poly(sp.expand(sp.jacobi(d, 0, 0 if same else 8, X)), X)
        c = r.LC() / q.LC()
        out[d + off] = c
        r = r - q * c
    return dict(sorted(out.items()))


def room(a, b, n):
    """Neutral strings at level (n, n) by whole spin."""
    c = tensor(level(a, n), level(b, n))
    return {j // 2: k for j, k in sorted(groups(defaultdict(int, c)).items()) if j % 2 == 0}


def main():
    sd = sides()
    six = sd[6]
    print("1. 6 + 6: strings by spin at the first levels, no momentum on the circles")
    for n in range(4):
        c = {j: int(abs(k)) for j, k in tensor(level(six, n), level(six, n)).items() if k}
        what, txt = ("2 x helicity", dict(sorted(c.items()))) if n == 0 else ("spin", by_spin(c))
        print(f"   level {n}: {sum(c.values())} strings; {what}: {txt}")

    print("\n2. FOUR GRAVITONS")
    for a in ((0, 1, 3, 7, 2), (2, 5, -1, 4, 3), (1, -3, 6, 2, 5)):
        s, t, u, f = wick_factor(*momenta(*a))
        assert s + t + u == 0
        assert f in (1 - t * u / (1 + s), -(1 - t * u / (1 + s))), (f, s, t, u)
    print("   a side of 24 multiplies the side of 12 by 1 - tu/(1+s): checked at 3 exact points")
    for name, pw, pair in (("24 + 24", 2, (24, 24)), ("24 + 12", 1, (24, 12)),
                           ("12 + 12", 0, (12, 12)),
                           ("6 + 6 with the collision of 12 + 12", 0, (6, 6))):
        print("  ", name)
        for n in range(1, 9 if pair == (6, 6) else 5):
            eq, op = spins(n, pw, True), spins(n, pw, False)
            have = room(sd[pair[0]], sd[pair[1]], n)
            assert all(c > 0 for c in [*eq.values(), *op.values()])
            # with a massless spin 3/2, (++++) = (+++-) = 0: ++, -- and +- use different strings
            need = {j: 1 if pw == 2 else 2 * (j in eq) + (j in op) for j in {*eq, *op}}
            ok = all(have.get(j, 0) >= k for j, k in need.items())
            if n < 3:
                print(f"     level {n}: equal {({j: str(c) for j, c in eq.items()})},"
                      f" opposite {({j: str(c) for j, c in op.items()})}; strings {have}")
            print(f"     level {n}: norms positive, strings enough: {ok}")

    print("\n3. ONE GRAVITINO: N = 1 multiplets by the spin they are built on (negative = missing)")
    ground = level(six, 0)
    pair = tensor(ground, ground)
    print("   6 + 6, lightest with circle momentum: spins",
          by_spin({j: abs(k) for j, k in pair.items()}))
    print("   shortest p_L^2 + p_R^2 on any two circles, at most:", shortest_momentum())
    print("   share of spin 2 and of spin 1 asked by the collision:", *three_quarters())
    for a, b in ((6, 6), (24, 12), (12, 12)):
        for n in range(4):
            for m in range(n + 1):
                r = names(multiplets(tensor(level(sd[a], n), level(sd[b], m))))
                ok = "ok" if min(r.values()) >= 0 else "FAILS"
                print(f"   {a} + {b}, levels ({n}, {m}):", ok,
                      r if a == 6 and n < 2 else "")
    print("\n4. TWO GRAVITINOS, no momentum on the circles: complete N = 2 multiplets")
    for a, b in ((6, 6), (12, 12), (24, 12)):
        for n in range(1, 4):
            r = names(multiplets(tensor(level(sd[a], n), level(sd[b], n)), 2))
            ok = "ok" if min(r.values()) >= 0 else "FAILS"
            print(f"   {a} + {b}, level {n}:", ok, r if a == 6 else "")
    print("\n5. own spin b/sqrt2 of the second circle: massless helicities b/2 + b/2 and 1 + b/2")
    for b in (0, 1, 2, 3):
        print(f"   b = {b}: {F(b)} (boson), {1 + F(b, 2)} (fermion)")


if __name__ == "__main__":
    main()
