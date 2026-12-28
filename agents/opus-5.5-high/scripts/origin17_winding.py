"""origin-17: what is left of string winding on spaces that give chiral matter.

For a symmetric toroidal orbifold with abelian point group (lattice L, elements g with shifts):
* classes(): additive charges of a string (abelianised space group) and the abelianised fundamental
  group of the space (space group modulo the elements that fix a point, arXiv:1209.3906 sec. 5.1.3);
* opening(): which planes can grow one after another if a wound string must cut itself on its own
  rotated image, counted as conditions against the three parameters (sigma1, sigma2, t);
* lengths(): shortest string of each class that cannot unwind, as the planes grow;
* rates(): size of that self-cut against the meeting of two different strings.
Nothing here assumes a number of space-time dimensions.
"""

import itertools
from fractions import Fraction as F
from math import exp, log, pi, sin, sqrt

from sympy import ZZ, Matrix
from sympy.matrices.normalforms import smith_normal_form

HEX = ((0, -1), (1, 1))  # turn by 60 degrees in the basis (1, w), w = e^{i pi/3}
SQR = ((0, -1), (1, 0))


def mul(a, b):
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0])))
        for i in range(len(a))
    )


def power(a, n):
    out = tuple(tuple(int(i == j) for j in range(len(a))) for i in range(len(a)))
    for _ in range(n):
        out = mul(out, a)
    return out


def plane(turn):
    """2 x 2 integer matrix of a turn given as a fraction of 2 pi."""
    turn = F(turn) % 1
    if (turn * 6).denominator == 1:
        return power(HEX, int(turn * 6))
    return power(SQR, int(turn * 4))


def rot(turns):
    n = 2 * len(turns)
    m = [[0] * n for _ in range(n)]
    for i, t in enumerate(turns):
        p = plane(t)
        for a in range(2):
            for b in range(2):
                m[2 * i + a][2 * i + b] = p[a][b]
    return Matrix(m)


def order(t):
    n = 1
    while any((F(x) * n) % 1 for x in t):
        n += 1
    return n


def group(gens):
    """All elements as (exponents, turns, shift) with the shift of the ordered product."""
    dim = 2 * len(gens[0][0])
    out = []
    for ks in itertools.product(*[range(order(t)) for t, _ in gens]):
        m, v = Matrix.eye(dim), Matrix.zeros(dim, 1)
        for (t, s), k in zip(gens, ks, strict=False):
            for _ in range(k):
                v = v + m * Matrix(s)
                m = m * rot(t)
        turns = tuple(
            sum(F(t[i]) * k for (t, _), k in zip(gens, ks, strict=False)) % 1
            for i in range(len(gens[0][0]))
        )
        out.append((ks, turns, v))
    return out


def invariants(rows, n):
    """Z^n / rows as (free rank, torsion orders)."""
    rows = [r for r in rows if any(r)]
    if not rows:
        return n, []
    d = smith_normal_form(Matrix(rows), domain=ZZ)
    diag = [abs(d[i, i]) for i in range(min(d.shape)) if d[i, i] != 0]
    return n - len(diag), sorted(int(x) for x in diag if x != 1)


def relations(gens, extra=()):
    """Lattice basis, relations of the string charges, further relations of the fundamental group.

    `gens`: list of (turns, shift); `extra`: fractional translations added to the lattice Z^2n."""
    dim, ng = 2 * len(gens[0][0]), len(gens)
    basis = Matrix.eye(dim)
    for e in extra:
        den = 1
        for x in e:
            den = max(den, F(x).denominator)
        big = Matrix([list(basis.row(i)) for i in range(dim)] + [list(e)]) * den
        # row lattice basis by integer elimination
        rows, piv = [list(map(int, big.row(i))) for i in range(big.rows)], 0
        for c in range(dim):
            while True:
                nz = [r for r in range(piv, len(rows)) if rows[r][c]]
                if len(nz) <= 1:
                    break
                p = min(nz, key=lambda r: abs(rows[r][c]))
                for r in nz:
                    if r != p:
                        q = rows[r][c] // rows[p][c]
                        rows[r] = [x - q * y for x, y in zip(rows[r], rows[p], strict=False)]
            if nz:
                rows[piv], rows[nz[0]] = rows[nz[0]], rows[piv]
                piv += 1
        basis = Matrix(rows[:dim]) / den
    inv = basis.inv()

    def co(v):  # coordinates of a translation in the lattice basis
        c = list(Matrix(v).T * inv)
        assert all(F(int(x.p), int(x.q)).denominator == 1 for x in c), "not a lattice vector"
        return [int(x) for x in c]

    lat = [basis.row(i).T for i in range(dim)]
    rel = []
    for t, _ in gens:
        rel += [co(v - rot(t) * v) + [0] * ng for v in lat]
    for a, (t, s) in enumerate(gens):
        m, v = Matrix.eye(dim), Matrix.zeros(dim, 1)
        for _ in range(order(t)):
            v, m = v + m * Matrix(s), m * rot(t)
        rel.append([-x for x in co(v)] + [order(t) * int(a == b) for b in range(ng)])
    for (t, s), (u, r) in itertools.combinations(gens, 2):
        rel.append(co(Matrix(s) + rot(t) * Matrix(r) - Matrix(r) - rot(u) * Matrix(s)) + [0] * ng)

    fixed = []
    for ks, turns, v in group(gens):
        still = [2 * i + a for i, t in enumerate(turns) if t == 0 for a in (0, 1)]
        if len(still) == dim:
            continue
        for lam in itertools.product((-1, 0, 1), repeat=dim):
            w = sum((c * b for c, b in zip(lam, lat, strict=False)), Matrix.zeros(dim, 1))
            if all(v[i] + w[i] == 0 for i in still):
                fixed.append(list(lam) + list(ks))
    return lat, rel, reduce_rows(fixed)


def classes(gens, extra=()):
    """(charges of a string, fundamental group), both abelianised."""
    lat, rel, fixed = relations(gens, extra)
    n = len(lat) + len(gens)
    return invariants(rel, n), invariants(rel + fixed, n)


def lengths(gens, extra, modulus, sizes):
    """Shortest string in any non-trivial class of the fundamental group modulo `modulus`,
    for each list of plane sizes. Class (g, v) is stretched only along the planes g leaves still."""
    lat, rel, fixed = relations(gens, extra)
    n, rows = len(lat) + len(gens), [r for r in rel + fixed if any(r)]
    chars = [
        c
        for c in itertools.product(range(modulus), repeat=n)
        if any(c)
        and all(sum(a * b for a, b in zip(c, r, strict=False)) % modulus == 0 for r in rows)
    ]
    lam = [
        (x, sum((c * b for c, b in zip(x, lat, strict=False)), Matrix.zeros(len(lat), 1)))
        for x in itertools.product((-1, 0, 1), repeat=len(lat))
    ]
    out = [[] for _ in sizes]
    for ks, turns, v in group(gens):
        hexa = [any((F(t[j]) * 3) % 1 for t, _ in gens) is False for j in range(len(turns))]
        for x, w in lam:
            if not any(
                sum(a * b for a, b in zip(c, (*x, *ks), strict=False)) % modulus for c in chars
            ):
                continue
            z = v + w
            sq = [
                0
                if t
                else z[2 * j] ** 2 + z[2 * j + 1] ** 2 + (z[2 * j] * z[2 * j + 1] if hexa[j] else 0)
                for j, t in enumerate(turns)
            ]
            for o, size in zip(out, sizes, strict=False):
                o.append(sqrt(sum(float(q) * r * r for q, r in zip(sq, size, strict=False))))
    return len(chars), [min(o) if o else None for o in out]


def reduce_rows(rows):
    """Small integer basis of the span of many rows."""
    basis = []
    for r in rows:
        r = list(r)
        for i, b in sorted(basis, key=lambda x: x[0]):
            while r[i]:
                q = r[i] // b[i]
                r = [x - q * y for x, y in zip(r, b, strict=False)]
                if r[i]:
                    r, b[:] = b[:], r
        lead = next((i for i, x in enumerate(r) if x), None)
        if lead is not None:
            basis.append((lead, r))
    return [b for _, b in basis]


def opening(gens):
    """Longest chains of planes that can grow one after another through self-cutting."""
    els = [t for _, t, _ in group(gens) if any(t)]
    n, best, chains = len(els[0]), 0, []

    def grow(done):
        nonlocal best, chains
        nxt = [
            j
            for j in range(n)
            if j not in done and any(t[j] and not any(t[i] for i in done) for t in els)
        ]
        if not nxt:
            if len(done) > best:
                best, chains = len(done), []
            if len(done) == best:
                chains.append(done)
        for j in nxt:
            grow((*done, j))

    grow(())
    return best, chains


def images_cross(turn, s=(1, 0)):
    """Crossings, per unit cell, of a straight string s with its turned image; 0 if parallel."""
    p = plane(turn)
    m = (p[0][0] * s[0] + p[0][1] * s[1], p[1][0] * s[0] + p[1][1] * s[1])
    return abs(s[0] * m[1] - s[1] * m[0])


def reconnection(theta):
    """v * P / g_s^2-like factor of arXiv:hep-th/0405229 eq. for f(theta, v) as v -> 0."""
    from math import cos

    return (1 - cos(theta)) ** 2 / (8 * sin(theta))


def rates(r, d_perp):
    """Per unit time, in units of g_s^2 and of the string length (alpha' = 1), at size r.

    self: the image is always at the same place in the d_perp unrotated directions, so only the
    quantum width counts; pair: two strings at a typical distance r in d large directions, d - 3 of
    them transverse to both and to the motion (arXiv:0908.0955 eq. 5)."""
    width2 = 4 * log(r * r)
    spread = 4 * pi / width2  # (2 pi)^2 of V_min per pair of directions over pi width^2
    self_cut = reconnection(2 * pi / 3) * min(1, spread) ** (d_perp / 2)
    pair = {
        d: exp(-r * r / width2) * min(1, spread) ** ((d - 3) / 2) if d > 3 else 1.0
        for d in (3, 4, 5, 7, 9)
    }
    return self_cut, pair


t3, t6, h = F(1, 3), F(1, 6), F(1, 2)
O6 = (0,) * 6
FP = (t3, t3)  # fixed point of the turn by 120 degrees, basis (1, w)
MODELS = {
    "circle directions only (T2, no turn)": ([((F(0),), (0, 0))], ()),
    "T2/Z2": ([((h,), (0, 0))], ()),
    "T2/Z3": ([((t3,), (0, 0))], ()),
    "T2/Z4": ([((F(1, 4),), (0, 0))], ()),
    "T2/Z6": ([((t6,), (0, 0))], ()),
    "T4/Z2": ([((h, h), (0,) * 4)], ()),
    "T4/Z3": ([((t3, -t3), (0,) * 4)], ()),
    "T4/Z3 x T2": ([((t3, -t3, F(0)), O6)], ()),
    "T6/Z3": ([((t3, t3, t3), O6)], ()),
    "T6/Z6-II": ([((t6, t3, h), O6)], ()),
    "T6/Z3xZ3": ([((t3, -t3, F(0)), O6), ((F(0), t3, -t3), O6)], ()),
    "T6/Z3xZ3, three free": (
        [((t3, -t3, F(0)), (0, 0, *FP, *FP)), ((F(0), t3, -t3), (*FP, 0, 0, 0, 0))],
        (),
    ),
    "T6/Z2xZ2": ([((h, h, F(0)), O6), ((F(0), h, h), O6)], ()),
    "T6/Z2xZ2, free half shift": ([((h, h, F(0)), O6), ((F(0), h, h), O6)], ((0, h, 0, h, 0, h),)),
    "T6/Z2xZ2, all elements free": (
        [((h, h, F(0)), (0, 0, h, 0, h, 0)), ((F(0), h, h), (h, 0, 0, 0, 0, 0))],
        (),
    ),
}


def show(c):
    free, tor = c
    return " x ".join(([f"Z^{free}"] if free else []) + [f"Z{x}" for x in tor]) or "1"


if __name__ == "__main__":
    for name, (gens, extra) in MODELS.items():
        ch, pi1 = classes(gens, extra)
        op = opening(gens) if any(any(t) for t, _ in gens) else (0, [])
        print(f"{name:32s} charges {show(ch):28s} pi1(ab) {show(pi1):14s}", end=" ")
        print("planes that open", op[0], op[1][:6])
    print(
        "crossings of a string with its image, l = (1,0):",
        {str(t): images_cross(t) for t in (h, t3, F(1, 4), t6)},
    )
    grid = [(1, 1, 1), (100, 1, 1), (100, 100, 1), (100, 100, 100)]
    for name, m in (("T6/Z3xZ3, three free", 3), ("T6/Z2xZ2, free half shift", 2)):
        print(
            name,
            "characters, shortest stable string at sizes",
            grid,
            lengths(*MODELS[name], m, grid),
        )
    for r in (5, 10, 30, 100):
        s, p = rates(r, 3)
        print(r, f"self {s:.2e}", {k: f"{v:.1e}" for k, v in p.items()})
