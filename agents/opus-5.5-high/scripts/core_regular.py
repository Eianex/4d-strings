"""Controls for core-regular: the three-string coupling when a massless string goes soft.

1. Bosonic side, first massive level: Wick sum against the hand formula, gauge, common limit.
2. Superstring side, massive three-form: the same.
3. Group part: vectors fixed by the subgroup that keeps p and q have boost weight >= 0.
Exact Gaussian rationals; mostly plus; p = (M, 0, ...), q null, p.q = 0. Agent: opus-5.5-high
"""
import itertools
import random
from fractions import Fraction as F

import sympy as sp

random.seed(15860)


class G:
    """Gaussian rational."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, o):
        o = g(o)
        return G(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return G(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-g(o))

    def __mul__(self, o):
        o = g(o)
        return G(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def __eq__(self, o):
        o = g(o)
        return self.a == o.a and self.b == o.b

    def size(self):
        return float(abs(self.a) + abs(self.b))

    def __repr__(self):
        return f"{self.a}+{self.b}i"


def g(x):
    return x if isinstance(x, G) else G(x)


def dot(u, v):
    return sum((u[i] * v[i] for i in range(1, len(u))), G()) - u[0] * v[0]


def rnd():
    return G(random.randint(-4, 4), random.randint(-4, 4))


def soft(D, M):
    """p, null q with p.q = 0, and e with e.q = e.e = 0, e.p not 0: a fixed triple moved by two
    random complex reflections of space, which keep p, plus a random shift e -> e + c q."""
    q = [G(1), G(0, 1)] + [G()] * (D - 3)
    w = [G(), G(), G(1)] + [G()] * (D - 4)
    for _ in range(2):
        while True:
            v = [rnd() for _ in range(D - 1)]
            n = flat(v, v)
            if not n == 0:
                break
        inv = G(n.a, -n.b) * G(1 / (n.a * n.a + n.b * n.b))
        q, w = [[x - 2 * flat(v, u) * inv * y for x, y in zip(u, v, strict=True)] for u in (q, w)]
    c = rnd()
    e = [G(1)] + [x + c * y for x, y in zip(w, q, strict=True)]
    p, q = [g(M)] + [G()] * (D - 1), [G()] + q
    assert dot(q, q) == 0 and dot(p, q) == 0 and dot(e, q) == 0 and dot(e, e) == 0
    return p, q, e


def flat(u, v):
    return sum((x * y for x, y in zip(u, v, strict=True)), G())


def carry(v, p, q):
    """Lorentz map p -> p + q on v orthogonal to p. Exact polynomial in q: (2p + q)^2 = 4 p^2."""
    c = dot(q, v) * G(F(1) / (2 * dot(p, p).a))
    return [v[i] - c * (G(2) * p[i] + q[i]) for i in range(len(v))]


# ---------- 1. bosonic side: states a.A-1 b.A-1 |p>, products of two vectors orthogonal to p
def wick(z1, z2, e, p, q):
    """<z2| (e.p + e.a + e.a+) |z1> with a -> a + q in the bra and a+ -> a+ - q in the ket."""
    total = dot(e, p) * pairs(z2, z1, q)
    for i in (0, 1):  # e.a removes one quantum of the ket
        total = total + dot(e, z1[i]) * pairs(z2, [z1[1 - i]], q)
        total = total + dot(e, z2[i]) * pairs([z2[1 - i]], z1, q)
    return total


def pairs(bra, ket, q):
    total = G()
    n, m = len(bra), len(ket)
    for k in range(min(n, m) + 1):
        for A in itertools.combinations(range(n), k):
            for B in itertools.permutations(range(m), k):
                t = G(1)
                for x, y in zip(A, B, strict=True):
                    t = t * dot(bra[x], ket[y])
                for x in set(range(n)) - set(A):
                    t = t * dot(q, bra[x])
                for y in set(range(m)) - set(B):
                    t = t * (-dot(q, ket[y]))
                total = total + t
    return total


def hand(z1, z2, e, p, q):
    """Hand formula, with zeta = (a b + b a)/2."""
    def s(z, u, v):
        return (dot(z[0], u) * dot(z[1], v) + dot(z[0], v) * dot(z[1], u)) * G(F(1, 2))

    def s2(u, x, y, v):  # u.x.y.v
        return sum((dot(u, x[i]) * dot(x[1 - i], y[j]) * dot(y[1 - j], v)
                    for i in (0, 1) for j in (0, 1)), G()) * G(F(1, 4))

    tr = dot(z1[0], z2[0]) * dot(z1[1], z2[1]) + dot(z1[0], z2[1]) * dot(z1[1], z2[0])
    tr = tr * G(F(1, 2))
    lead = 2 * tr - 4 * s2(q, z2, z1, q) + s(z1, q, q) * s(z2, q, q)
    return (dot(e, p) * lead + 4 * s2(e, z1, z2, q) - 4 * s2(e, z2, z1, q)
            - 2 * s(z2, q, q) * s(z1, e, q) + 2 * s(z2, e, q) * s(z1, q, q)), 2 * tr


# ---------- 2. superstring side: three-form a^b^c of psi_-1/2
def det(m):
    if not m:
        return G(1)
    return sum((G((-1) ** j) * m[0][j] * det([r[:j] + r[j + 1:] for r in m[1:]])
                for j in range(len(m))), G())


def form(z1, z2, e, p, q):
    base = det([[dot(x, y) for y in z1] for x in z2])
    spin = G()
    for i in range(3):  # (e.psi+)(q.psi) - (q.psi+)(e.psi) acting on one leg of the ket
        for u, v, s in ((e, q, 1), (q, e, -1)):
            z = list(z1)
            z[i] = [c * dot(v, z1[i]) for c in u]
            spin = spin + G(s) * det([[dot(x, y) for y in z] for x in z2])
    return dot(e, p) * base + spin, base


def scale(q, t):
    return [c * G(t) for c in q]


def side(D, n, f, M=1):
    """Common leading term along several directions; the defect must fall like the momentum."""
    rest = [[[G()] + [rnd() for _ in range(D - 1)] for _ in range(n)] for _ in range(2)]
    bad_gauge = bad_lim = bad_wick = 0
    worst = 0.0
    for _ in range(6):
        p, q, e = soft(D, M)
        z2 = [carry(v, p, q) for v in rest[1]]
        assert all(dot(v, [x + y for x, y in zip(p, q, strict=True)]) == 0 for v in z2)
        bad_gauge += not f(rest[0], z2, q, p, q)[0] == 0
        if n == 2:
            bad_wick += not f(rest[0], z2, e, p, q)[0] == wick(rest[0], z2, e, p, q)
        # polynomial in the size t of q: exact interpolation, value at t = 0
        N = 8
        ts = [F(k) for k in range(1, N + 2)]
        vals = []
        for t in ts:
            qt = scale(q, t)
            vals.append(f(rest[0], [carry(v, p, qt) for v in rest[1]], e, p, qt)[0])

        def lagr(x, ts=ts, vals=vals):
            out = G()
            for i, ti in enumerate(ts):
                w = F(1)
                for j, tj in enumerate(ts):
                    if j != i:
                        w *= (x - tj) / (ti - tj)
                out = out + vals[i] * G(w)
            return out
        t = F(1, 7)
        qt = scale(q, t)
        exact = f(rest[0], [carry(v, p, qt) for v in rest[1]], e, p, qt)[0]
        assert lagr(t) == exact  # it is a polynomial of degree <= 8
        lead = dot(e, p) * f(rest[0], rest[1], e, p, [G()] * D)[1]
        bad_lim += not lagr(F(0)) == lead
        worst = max(worst, lead.size())
    return bad_wick, bad_gauge, bad_lim, worst


# ---------- 3. the group part
def weights(n, k):
    """Boost weights of the vectors of (C^n)^(x k) killed by the translations that keep q."""
    # light-like basis: index 0 = q, 1 = its partner, others transverse; metric q.partner = 1
    def act(col):
        """Matrix of a one-index map on k indices, as dict."""
        rows = {}
        for idx in itertools.product(range(n), repeat=k):
            for pos in range(k):
                for new, c in col.get(idx[pos], []):
                    j = idx[:pos] + (new,) + idx[pos + 1:]
                    rows[(j, idx)] = rows.get((j, idx), 0) + c
        return rows

    idxs = list(itertools.product(range(n), repeat=k))
    res = {}
    for w in range(-k, k + 1):
        sub = [i for i in idxs if i.count(0) - i.count(1) == w]
        up = [i for i in idxs if i.count(0) - i.count(1) == w + 1]
        if not sub:
            continue
        pos_s, pos_u = {i: a for a, i in enumerate(sub)}, {i: a for a, i in enumerate(up)}
        mat = sp.zeros(max(1, len(up) * (n - 2)), len(sub))
        for m in range(2, n):  # e_m -> q, partner -> -e_m
            for (j, i), c in act({m: [(0, 1)], 1: [(m, -1)]}).items():
                if i in pos_s:
                    mat[(m - 2) * len(up) + pos_u[j], pos_s[i]] += c
        dm = sp.polys.matrices.DomainMatrix.from_Matrix(mat).to_field()
        res[w] = (len(sub), len(sub) - dm.rank())
    return res


if __name__ == "__main__":
    print("1. bosonic side, first massive level; 6 complex directions of q each")
    for D in (4, 5, 6, 10):
        w, ga, li, big = side(D, 2, hand)
        print(f"   D={D}: Wick differs {w}, not gauge invariant {ga}, other limit {li}; "
              f"largest limit {big:.3g}", flush=True)
    print("2. superstring side, massive three-form; 6 complex directions of q each")
    for D in (4, 5, 6, 10):
        _, ga, li, big = side(D, 3, form)
        print(f"   D={D}: not gauge invariant {ga}, other limit {li}; largest limit {big:.3g}",
              flush=True)
    print("3. vectors fixed by the translations that keep p and q, by boost weight: (all, fixed)")
    for n, k in ((3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2), (5, 3)):
        r = weights(n, k)
        neg = sum(v[1] for w, v in r.items() if w < 0)
        print(f"   D={n + 1}, {k} indices: {r}; fixed with negative weight: {neg}", flush=True)
