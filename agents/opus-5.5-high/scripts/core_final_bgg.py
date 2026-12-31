"""Two-index state from two equal forces, D = 8: does the joining fix the antisymmetric part?

Exact arithmetic over the Gaussian rationals. Light-cone gauge, a.b = a_T.b_T - a+ b- - a- b+.
1. Covariant vertex quadratic in momenta, one structure for each symmetry of zeta:
   sym:  (e1.e2)(p1 z p1) + (e1.p2)(e2 z p1) - (e2.p1)(e1 z p1);  antisym: the last two terms.
   Checked: gauge invariance in every leg.
2. Short force (p+ = eps), long force of polarisation v, matrix M over the two indices g, v.
   The joining gives one of the two entries only (which one: the side of the force). The
   symmetric structure alone gives both equal (Astra's control: gravity + forces + free B).
3. Short graviton: the same symmetric structure gives (e.p)^2, so its number is the pull N.
"""
from fractions import Fraction as F


class C:
    """Gaussian rational."""

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, o):
        return C(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return C(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        return C(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, r):
        return C(self.a / r, self.b / r)

    def __eq__(self, o):
        return (self.a, self.b) == (o.a, o.b)

    def __repr__(self):
        return f"{self.a}+{self.b}i"


ZERO, one, im, half = C(0), C(1), C(0, 1), C(F(1, 2))


def tsum(v):
    s = ZERO
    for x in v:
        s = s + x
    return s


def dot(a, b):  # (plus, minus, transverse)
    return tsum(x * y for x, y in zip(a[2], b[2], strict=True)) - a[0] * b[1] - a[1] * b[0]


def neg(a):
    return (ZERO - a[0], ZERO - a[1], [ZERO - x for x in a[2]])


def mom(plus, t):  # massless momentum
    sq = tsum(x * x for x in t)
    return (C(plus), sq / (2 * F(plus)), t)


def pol(t, p):  # physical polarisation with e+ = 0
    return (ZERO, tsum(x * y for x, y in zip(t, p[2], strict=True)) / p[0].a, t)


def vertex(e1, e2, a, b, p1, p2, sign):
    """zeta = a b + sign * b a; one covariant structure for each sign."""
    def z(x, y):
        s = dot(x, a) * dot(b, y)
        r = dot(x, b) * dot(a, y)
        return s + r if sign > 0 else s - r
    out = dot(e1, p2) * z(e2, p1) - dot(e2, p1) * z(e1, p1)
    return out + dot(e1, e2) * z(p1, p1) if sign > 0 else out


def vec(**k):
    names = "abcdef"
    return [k.get(n, ZERO) for n in names]


# null pairs: e = (a + i b)/.., g = (c + i d); v = unit vector f
e = vec(a=one, b=im)
ebar = vec(a=half, b=ZERO - half * im)      # e.ebar = 1
g = vec(c=one, d=im)
gbar = vec(c=half, d=ZERO - half * im)      # g.gbar = 1
v = vec(f=one)
zz = C(F(3, 7))
pT = [zz * x + y for x, y in zip(ebar, g, strict=True)]  # p^2 = 0, e.p = z, gbar.p = 1, v.p = 0
zero = vec()

eps = F(1, 5)
p1, p2 = mom(1, pT), mom(eps, zero)
p3 = mom(1 + eps, pT)
assert dot(p1, p1) == ZERO and dot(p1, p2) == ZERO and dot(p3, p3) == ZERO

e1, e2 = pol(v, p1), pol(e, p2)
G, V = pol(gbar, p3), pol(v, p3)

# 1. gauge invariance
lam = (C(2), C(3), [C(k, k * k) for k in range(1, 7)])
lt = tsum(x * y for x, y in zip(lam[2], p3[2], strict=True))
lam = (lam[0], (lt - lam[0] * p3[1]) / p3[0].a, lam[2])
assert dot(lam, p3) == ZERO
r1 = pol([C(1, 2), C(0, 1), C(3), C(1), C(2), C(5)], p1)
r2 = pol([C(2), C(1), C(1, 1), C(4), C(0, 3), C(1)], p2)
for s in (1, -1):
    assert vertex(p1, r2, G, V, p1, p2, s) == ZERO
    assert vertex(r1, p2, G, V, p1, p2, s) == ZERO
    assert vertex(r1, r2, p3, lam, p1, p2, s) == ZERO
print("gauge invariance: ok, both structures")

# 2. short force
sym, anti = vertex(e1, e2, G, V, p1, p2, 1), vertex(e1, e2, G, V, p1, p2, -1)
scale = zz * C(eps / (1 + eps))
print("short force: sym", sym, " antisym", anti, " z eps/(1+eps)", scale)
gv, vg = (sym + anti) * half, (sym - anti) * half
print("equal numbers, up to a sign: one entry", vg, " the other", gv)
assert {repr(gv), repr(vg)} == {repr(ZERO), repr(ZERO - scale)}
print("symmetric structure alone: both entries", sym * half, "(excluded by the joining)")
assert not sym * half == ZERO

# 3. short graviton: legs 1 and 2 long, leg 3 short
q = mom(eps, zero)
k1 = mom(1, pT)
k2 = neg(mom(1 + eps, pT))
h = pol(e, q)
val = vertex(pol(v, k1), pol(v, mom(1 + eps, pT)), h, h, k1, k2, 1)
print("short graviton:", val, " 2 z^2 =", C(2) * zz * zz)
assert val == C(2) * zz * zz
