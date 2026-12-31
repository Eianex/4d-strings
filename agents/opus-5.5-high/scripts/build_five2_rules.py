"""Discrete charges of the published E6 string at level three (task build-five2).

Read from hep-th/9704113, tables III and IV: right-moving charges Q (three SU(3) planes) and H of
each field, and the roots that the picture change adds in each plane.  Deduced here: the group of
characters t.Q + s.H that every term of the superpotential must respect, with
t.root = s_a (mod 1) for every root of plane a and total s_1 + s_2 + s_3.
allowed(): gauge charges plus the exact count of picture changes in each plane.
"""

import functools
from collections import Counter
from fractions import Fraction as Fr

# weights of SU(3) written as (e_i . e1, e_i . e2); a vector v is stored by (v.e1, v.e2)
E = {1: (2, -1), 2: (-1, 2), 3: (-1, -1)}
T = {1: (1, 0), 2: (0, 1), 0: (-1, 1)}  # duals: t_i . e_j = delta_ij, t_0 = t_2 - t_1


def vec(*parts):
    """Each part: (sign * fraction, kind, index)."""
    out = []
    for c, kind, i in parts:
        base = (kind or {0: (0, 0)})[i]
        out += [Fr(c) * x for x in base]
    return tuple(out)


Z = (0, None, 0)
t = lambda s, i: (s, T, i)  # noqa: E731
e = lambda s, i: (Fr(s), E, i)  # noqa: E731
ROOTS = [
    [vec(t(-1, 1), t(1, 0), t(-1, 0)), vec(t(-1, 0), t(1, 1), t(1, 2)), vec(e(1, 2), Z, Z),
     vec(t(-1, 0), t(1, 0), t(-1, 1)), vec(t(-1, 1), t(-1, 2), t(1, 2)),
     vec(t(-1, 0), t(-1, 2), t(-1, 0)), vec(t(-1, 1), t(1, 1), t(-1, 1))],
    [vec(t(1, 0), t(-1, 0), t(1, 0)), vec(t(1, 1), t(1, 2), t(1, 1)), vec(e(1, 3), Z, Z),
     vec(t(1, 1), t(-1, 1), t(1, 0)), vec(t(1, 0), t(1, 2), t(-1, 2)),
     vec(t(1, 1), t(-1, 0), t(-1, 2)), vec(t(1, 0), t(-1, 1), t(1, 1))],
    [vec(Z, e(1, i), Z) for i in (1, 2, 3)] + [vec(Z, Z, e(1, i)) for i in (1, 2, 3)],
]  # fmt: skip
third, sixth, half = Fr(1, 3), Fr(1, 6), Fr(1, 2)


def chi(*i):
    return vec(*[e(-third, k) for k in i])


H3, H6, H2 = (third,) * 3, (sixth, sixth, 2 * third), (half, half, 0)
# name: (E6 kind, U(1)^3, Q, H in the -1 picture)
FIELDS = {
    "Phi": ("78", (0, 0, 0), vec(Z, Z, Z), (0, 0, 1)),
    "U0": ("1", (0, 6, 0), vec(Z, Z, Z), (0, 0, 1)),
    "U++": ("1", (0, -3, 3), vec(Z, Z, Z), (1, 0, 0)),
    "U+-": ("1", (0, -3, -3), vec(Z, Z, Z), (1, 0, 0)),
    "U-+": ("1", (0, -3, 3), vec(Z, Z, Z), (0, 1, 0)),
    "U--": ("1", (0, -3, -3), vec(Z, Z, Z), (0, 1, 0)),
    "x0": ("27", (0, -2, 0), chi(1, 1, 1), H3),
    "x++": ("27", (0, 1, 1), chi(3, 3, 1), H3),
    "x-+": ("27", (0, 1, 1), chi(2, 1, 3), H3),
    "x+-": ("27", (0, 1, -1), chi(3, 1, 2), H3),
    "x--": ("27", (0, 1, -1), chi(2, 2, 1), H3),
    "y+": ("27b", (1, -1, 0), vec(e(-sixth, 1), e(third, 3), e(third, 3)), H6),
    "y-": ("27b", (-1, -1, 0), vec(e(-sixth, 1), e(third, 2), e(third, 2)), H6),
    "D+": ("d", (0, 0, 3), vec(e(half, 1), Z, Z), H2),
    "D-": ("d", (0, 0, -3), vec(e(half, 1), Z, Z), H2),
    "V+": ("1", (3, 3, 0), vec(e(-half, 1), Z, Z), H2),
    "V-": ("1", (-3, 3, 0), vec(e(-half, 1), Z, Z), H2),
}


def pair(a, b):
    """Scalar product of two vectors stored by their products with e1, e2 in each plane."""
    s = 0
    for k in range(0, 6, 2):
        (p, q), (r, u) = a[k : k + 2], b[k : k + 2]
        s += third * (2 * p * r + 2 * q * u + p * u + q * r)
    return s


def characters():
    """All (t, s): t.a_i = s_1 for the six simple roots fixes t; the rest are conditions."""
    simple = ROOTS[0][:6]
    marks = (1, 2, 3, 2, 1, 2)
    assert ROOTS[0][6] == tuple(
        -sum(m * r[k] for m, r in zip(marks, simple, strict=True)) for k in range(6)
    )
    out = []
    # 12 s_1 is an integer; roots of planes 2 and 3 are integer combinations of the simple ones,
    # so t is s_1 (1, ..., 1) on simple roots, modulo integers that change nothing on the lattice
    coef = {}
    for a in (1, 2):
        coef[a] = [solve(simple, r) for r in ROOTS[a]]
    for n in range(12):
        s1 = Fr(n, 12)
        vals = {a: {sum(c) * s1 % 1 for c in coef[a]} for a in (1, 2)}
        if all(len(v) == 1 for v in vals.values()):
            out.append((s1, *(v.pop() for v in vals.values())))
    return simple, out


def solve(basis, v):
    """Coordinates of v in the basis (exact Gauss)."""
    n = len(basis)
    m = [[basis[j][i] for j in range(n)] + [v[i]] for i in range(n)]
    for i in range(n):
        p = next(r for r in range(i, n) if m[r][i] != 0)
        m[i], m[p] = m[p], m[i]
        m[i] = [x / m[i][i] for x in m[i]]
        for r in range(n):
            if r != i and m[r][i] != 0:
                m[r] = [x - m[r][i] * y for x, y in zip(m[r], m[i], strict=True)]
    return [m[i][n] for i in range(n)]


SIMPLE, CHARS = characters()
COORD = {k: solve(SIMPLE, f[2]) for k, f in FIELDS.items()}


ROOT_SIMPLE = [[tuple(int(x) for x in solve(SIMPLE, r)) for r in plane] for plane in ROOTS]
add = lambda a, b: tuple(x + y for x, y in zip(a, b, strict=True))  # noqa: E731


@functools.cache
def reach(plane, n):
    """All sums of n roots of one plane of the picture change."""
    if n == 0:
        return frozenset([(0,) * 6])
    return frozenset(add(v, r) for v in reach(plane, n - 1) for r in ROOT_SIMPLE[plane])


def total(term):
    """term: Counter of names.  Coordinates of the total Q and the total H minus (1, 1, 1)."""
    q = [sum(n * COORD[k][i] for k, n in term.items()) for i in range(6)]
    h = [sum(n * FIELDS[k][3][a] for k, n in term.items()) - 1 for a in range(3)]
    return q, h


def allowed(term, phi=3):
    """Smallest number of extra Phi that lets the term pass, or None.  H of n fields adds up to n,
    so the n - 3 picture changes are all of one sign: H_a - 1 of them in plane a, exactly."""
    g = [sum(n * FIELDS[k][1][a] for k, n in term.items()) for a in range(3)]
    kinds = Counter()
    for k, n in term.items():
        kinds[FIELDS[k][0]] += n
    if any(g) or (kinds["27"] - kinds["27b"]) % 3 or kinds["d"] % 2:
        return None
    for m in range(phi):
        q, h = total(term + Counter({"Phi": m}))
        if any(Fr(x).denominator > 1 for x in q + h) or min(h) < 0:
            continue
        assert all(
            (sum(q) * s[0] + sum(a * b for a, b in zip(h, s, strict=True))) % 1 == 0 for s in CHARS
        ) or not hits(q, h)
        if hits(q, h):
            return m
    return None


def hits(q, h):
    want = tuple(-int(x) for x in q)
    ab = {add(u, v) for u in reach(0, int(h[0])) for v in reach(1, int(h[1]))}
    return any(
        tuple(w - x for w, x in zip(want, c, strict=True)) in ab for c in reach(2, int(h[2]))
    )


def show(names):
    term = Counter(names.split())
    return allowed(term)


if __name__ == "__main__":
    print("characters (s1, s2, s3):", [tuple(str(x) for x in s) for s in CHARS])
    for k in FIELDS:
        print(k, "Q on simple roots", [str(x) for x in COORD[k]])
    terms = """U0 U++ U--|U0 U+- U-+|U0 U++ U+-|x0 x++ x--|x0 x+- x-+|x0 x++ x+-|x0 x-+ x--
y+ y- x++ x--|y+ y- x+- x-+|y+ y- x++ x+-|x++ x++ x++ U--|x++ x++ x++ U+-|x++ x++ x-+ U--
x+- x+- x+- U-+|x-+ x-+ x-+ U+-|x-- x-- x-- U++|x0 x0 x0 U0|x0 x0 x0 U0 D+ D-
y+ y+ y+ V-|y+ y+ y+ V- D+ D-|y- y- y- V+ D+ D-|y- y- y- V+
y- y- y- V+ x0 x++ x--|y- y- y- V+ x0 x++ x-- D+ D-|y- y- y- V+ x0 x++ x+-
y- y- y- V+ x0 x++ x+- D+ D-|x0 x0 x0|x++ x++ x++ U-- U0 D+ D-""".replace("\n", "|").split("|")
    for s in terms:
        print(f"{s:32s} extra Phi: {show(s)}")
