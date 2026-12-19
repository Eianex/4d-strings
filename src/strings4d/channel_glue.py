"""R133: the strong R046 channel as a gluing problem, for every exponent.

Setting as in ``channel_rank`` (R128): a positive lattice M = L* with L even, a grading
k: M -> Z_6 vanishing on L, and the strong channel (lightest weights 1/6, 1/3, 1/2 in the classes
{1, 5}, {2, 4}, {3}; p in class 1 of norm 1/3 and q in class 2 of norm 2/3, orthogonal).
Norms below are |x|^2 = 2 x weight.

Structure theorem (proved in notes/intrinsic-core-principle.md, section 3, and checked here):
P = Z p + Z q is saturated in M. Let M' be the projection of M onto P^perp and N = L cap P^perp.
Then

* N = (M')* and N is even, so M' = N* is the dual of an even lattice of rank r - 2;
* there are zeta_1, zeta_2 in M' (defined mod N) with |zeta_1|^2 odd, |zeta_2|^2 = 1/2 mod 2 and
  (zeta_1, zeta_2) integral, such that
      M = { (a + (zeta_1, m)) p + (b + (zeta_2, m)) q + m : a, b in Z, m in M' },
      L = { 3 i p + (3 j / 2) q - i zeta_1 - j zeta_2 + n : i, j in Z, n in N };
* the grading is k = a + 2 b + lambda(m), lambda: M' -> Z_6, and it vanishes on L iff
      lambda(n) = (zeta_1, n) + 2 (zeta_2, n) mod 6 on N,
      lambda(zeta_1) = 3 + |zeta_1|^2 + 2 (zeta_1, zeta_2) mod 6,
      lambda(zeta_2) = 3 + (zeta_1, zeta_2) + 2 |zeta_2|^2 mod 6.

So |L*/L| = (9/2) det N. Consequences:

* rank 2 is impossible for every exponent (N = 0 would need |zeta_1|^2 odd with zeta_1 = 0);
* rank 3 (M' = Z y, |y|^2 = 1/n, N = Z n y with n even): zeta_i = s_i y needs s_1^2 = n x odd and
  2 s_2^2 = n x (1 mod 4), so the 2-adic valuation of n is even (first) and odd (second): rank 3
  is impossible for every exponent (``rank3_two_adic``);
* rank 4 (N even of rank 2): a search over det N, not over the exponent.

Only the primes 2 and 3 in the rank-4 search (MANDATE section 4): det N is 2,3-smooth.
"""

from __future__ import annotations

import itertools
from math import lcm

import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from strings4d.channel_rank import is_dual_even, short_vectors, strong_channel
from strings4d.intrinsic_core import smooth_23

# ----------------------------------------------------------------- building M from glue data


def glue_gram(n_gram: sp.Matrix, z1: sp.Matrix, z2: sp.Matrix) -> sp.Matrix:
    """Gram matrix of M in the basis (p, q, v_1, ..., v_s), v_l = (z1, y_l) p + (z2, y_l) q + y_l,
    where y_l is the basis of M' = N* dual to the basis of N with Gram ``n_gram`` and z1, z2 are
    integer coordinates of zeta_1, zeta_2 in that dual basis."""
    s = n_gram.shape[0]
    gi = n_gram.inv()                       # Gram of M' in the dual basis
    a = gi * z1                             # (zeta_1, y_l)
    b = gi * z2                             # (zeta_2, y_l)
    g = sp.zeros(2 + s, 2 + s)
    g[0, 0], g[1, 1] = sp.Rational(1, 3), sp.Rational(2, 3)
    for i in range(s):
        g[0, 2 + i] = g[2 + i, 0] = a[i] / 3
        g[1, 2 + i] = g[2 + i, 1] = 2 * b[i] / 3
        for j in range(s):
            g[2 + i, 2 + j] = a[i] * a[j] / 3 + 2 * b[i] * b[j] / 3 + gi[i, j]
    return g


def scaled(g: sp.Matrix) -> tuple[sp.Matrix, int]:
    """(H, e): H = e G integral with e a multiple of 6 (as channel_rank expects)."""
    e = lcm(6, *[int(x.q) for x in g])
    return (e * g).applyfunc(int), e


def glue_conditions(n_gram: sp.Matrix, z1: sp.Matrix, z2: sp.Matrix) -> bool:
    """|zeta_1|^2 odd integer, |zeta_2|^2 in 1/2 + 2Z, (zeta_1, zeta_2) integral."""
    gi = n_gram.inv()
    n1 = (z1.T * gi * z1)[0]
    n2 = (z2.T * gi * z2)[0]
    n12 = (z1.T * gi * z2)[0]
    return n1.q == 1 and n1 % 2 == 1 and (n2 - sp.Rational(1, 2)) % 2 == 0 and n12.q == 1


def label_conditions(n_gram: sp.Matrix, z1: sp.Matrix, z2: sp.Matrix, lam: sp.Matrix) -> bool:
    """The grading k = a + 2b + lambda(m) vanishes on L (module docstring). ``lam`` holds the
    labels lambda(y_l) of the dual basis vectors."""
    s = n_gram.shape[0]
    gi = n_gram.inv()

    def lab(z):  # lambda of an element of M' with integer dual coordinates z
        return (lam.T * z)[0]

    for col in range(s):  # N basis vector e_col has dual coordinates n_gram[:, col]
        nv = n_gram[:, col]
        val = lab(nv) - (z1.T * gi * nv)[0] - 2 * (z2.T * gi * nv)[0]
        if val.q != 1 or val % 6:
            return False
    n1 = (z1.T * gi * z1)[0]
    n2 = (z2.T * gi * z2)[0]
    n12 = (z1.T * gi * z2)[0]
    v1 = 3 + n1 + 2 * n12 - lab(z1)
    v2 = 3 + n12 + 2 * n2 - lab(z2)
    return v1.q == 1 and v1 % 6 == 0 and v2.q == 1 and v2 % 6 == 0


def channel_from_glue(n_gram: sp.Matrix, z1: sp.Matrix, z2: sp.Matrix, lam: sp.Matrix) -> bool:
    """Strong channel for the lattice glued from (N, zeta_1, zeta_2, lambda), checked with
    channel_rank.strong_channel (exact). Also asserts that L = M* is even and that the grading
    (1, 2, lambda) vanishes on L, as the structure theorem says."""
    h, e = scaled(glue_gram(n_gram, z1, z2))
    assert is_dual_even(h, e)
    c = sp.Matrix([1, 2] + list(lam))
    assert all(x.q == 1 for x in sp.Rational(e, 6) * h.inv() * c)
    return strong_channel(h, e, tuple(int(x) for x in c), short_vectors(h, e))


# ----------------------------------------------------------------- discriminant representatives


def discriminant_reps(n_gram: sp.Matrix) -> list[sp.Matrix]:
    """Representatives of N*/N in dual coordinates (N = n_gram Z^s inside Z^s), via Smith form."""
    s = n_gram.shape[0]
    smith, u, v = smith_normal_decomp(n_gram.applyfunc(int), domain=sp.ZZ)
    # smith = u * n_gram * v, so Z^s / n_gram Z^s = Z^s / (u^{-1} smith) Z^s; reps u^{-1} t
    ui = u.inv()
    ds = [abs(int(smith[i, i])) for i in range(s)]
    return [ui * sp.Matrix(t) for t in itertools.product(*[range(d) for d in ds])]


def glue_candidates(n_gram: sp.Matrix):
    """All (zeta_1, zeta_2, lambda) for an even lattice N (Gram ``n_gram``) satisfying the gluing
    and label conditions. lambda runs over (Z/6)^s on the dual basis."""
    s = n_gram.shape[0]
    gi = n_gram.inv()
    reps = discriminant_reps(n_gram)
    r1 = [z for z in reps if ((z.T * gi * z)[0]).q == 1 and (z.T * gi * z)[0] % 2 == 1]
    r2 = [z for z in reps if ((z.T * gi * z)[0] - sp.Rational(1, 2)) % 2 == 0]
    for z1 in r1:
        for z2 in r2:
            if ((z1.T * gi * z2)[0]).q != 1:
                continue
            for lam in itertools.product(range(6), repeat=s):
                lm = sp.Matrix(lam)
                if label_conditions(n_gram, z1, z2, lm):
                    yield z1, z2, lm


# ----------------------------------------------------------------- rank 3: all exponents


def rank3_two_adic(n: int) -> tuple[bool, bool]:
    """(zeta_1 possible, zeta_2 possible) for N = Z(n y): some s_1 with s_1^2 / n an odd integer,
    some s_2 with s_2^2 / n in 1/2 + 2Z (s_i mod n suffices). Never both: v_2(n) = 2 v_2(s_1) is
    even in the first case and v_2(n) = 1 + 2 v_2(s_2) is odd in the second."""
    one = any((s * s) % n == 0 and (s * s // n) % 2 == 1 for s in range(n))
    two = any((2 * s * s) % n == 0 and (2 * s * s // n) % 4 == 1 for s in range(n))
    return one, two


def rank3_search(nmax: int = 48) -> tuple[int, list]:
    """Rank-3 search: N = Z (n y) with n even (N even), zeta_i = s_i y, lambda(y) in Z_6, n <= nmax.
    Returns (admissible glue data examined, channel solutions); ``rank3_two_adic`` shows the
    first number is 0 for every n."""
    seen = 0
    found = []
    for n in range(2, nmax + 1, 2):
        ng = sp.Matrix([[n]])
        for z1, z2, lam in glue_candidates(ng):
            seen += 1
            if channel_from_glue(ng, z1, z2, lam):
                found.append((n, z1, z2, lam))
    return seen, found


# ----------------------------------------------------------------- rank 4: by discriminant


def even_binary_forms(dmax: int, smooth: bool = True):
    """Reduced positive even binary forms [[2a, b], [b, 2c]], |b| <= a <= c, b >= 0 (one per
    isometry class up to orientation), with det = 4ac - b^2 <= dmax (2,3-smooth if ``smooth``)."""
    ok = set(smooth_23(dmax)) if smooth else set(range(1, dmax + 1))
    out = []
    a = 1
    while 3 * a * a <= dmax:  # det >= 4a^2 - a^2 = 3a^2
        for b in range(0, a + 1):
            c = a
            while 4 * a * c - b * b <= dmax:
                d = 4 * a * c - b * b
                if d in ok:
                    out.append(sp.Matrix([[2 * a, b], [b, 2 * c]]))
                c += 1
        a += 1
    return out


def rank4_search_det(dmax: int, smooth: bool = True) -> tuple[int, int, list]:
    """Rank-4 search over even N of rank 2 with det N <= dmax: (forms, glue data examined,
    channel solutions). Covers every L with |L*/L| = (9/2) det N <= (9/2) dmax, any exponent.

    Both orientations of b are covered because b and -b are related by the reflection of one
    basis vector, an isometry; isometric N give isometric M up to relabelling of the glue data."""
    forms = even_binary_forms(dmax, smooth)
    seen = 0
    found = []
    for ng in forms:
        for z1, z2, lam in glue_candidates(ng):
            seen += 1
            if channel_from_glue(ng, z1, z2, lam):
                found.append((ng, z1, z2, lam))
    return len(forms), seen, found


# ----------------------------------------------------------------- positive control (R046)


def glue_data_of(h: sp.Matrix, e: int, c: tuple[int, ...], p: tuple[int, ...],
                 q: tuple[int, ...]):
    """Decompose a channel lattice (H, e, grading c, trio p, q in M-coordinates) into glue data:
    returns (n_gram, zeta_1, zeta_2, lambda) in a basis of N = L cap P^perp, or raises."""
    r = h.shape[0]
    g = h / e
    lb = e * h.inv()                         # columns: a basis of L in M-coordinates
    pv, qv = sp.Matrix(p), sp.Matrix(q)
    a = sp.Matrix([[(lb[:, i].T * g * pv)[0] for i in range(r)],
                   [(lb[:, i].T * g * qv)[0] for i in range(r)]])
    den = lcm(*[int(x.q) for x in a])
    ai = (den * a).applyfunc(int)
    smith, u, v = smith_normal_decomp(ai, domain=sp.ZZ)
    rank = sum(1 for i in range(min(smith.shape)) if smith[i, i] != 0)
    kern = v[:, rank:]                       # integer kernel, saturated
    nb = lb * kern                           # basis of N in M-coordinates
    n_gram = (nb.T * g * nb).applyfunc(sp.nsimplify)
    s = n_gram.shape[0]
    # lift each dual basis vector y_l of M' = N* to x_l in M: (x_l, nb_k) = delta_lk
    w = sp.Matrix([[(nb[:, k].T * g)[0, i] for i in range(r)] for k in range(s)])
    wi = w.applyfunc(int)
    sm, uu, vv = smith_normal_decomp(wi, domain=sp.ZZ)
    xs = []
    for l_ in range(s):
        rhs = uu * sp.Matrix([1 if k == l_ else 0 for k in range(s)])
        y = sp.zeros(r, 1)
        for k in range(s):
            assert rhs[k] % sm[k, k] == 0
            y[k] = rhs[k] / sm[k, k]
        x = vv * y
        assert w * x == sp.Matrix([1 if k == l_ else 0 for k in range(s)])
        xs.append(x)
    t1 = sp.Matrix([3 * (x.T * g * pv)[0] for x in xs])          # (zeta_1, y_l) for this lift
    t2 = sp.Matrix([sp.Rational(3, 2) * (x.T * g * qv)[0] for x in xs])
    z1, z2 = n_gram * t1, n_gram * t2                              # dual coordinates
    assert all(v_.q == 1 for v_ in list(z1) + list(z2))
    lam = sp.Matrix([sum(ci * xi for ci, xi in zip(c, x, strict=True)) % 6 for x in xs])
    return n_gram, z1.applyfunc(int), z2.applyfunc(int), lam
