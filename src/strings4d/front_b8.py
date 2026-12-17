"""Front B-8: why chirality needs the 1/3-plane, what fixes the 2^b, and the 9 states of the
1/2 sector (notes/front-b-8.md, R1270-R1276).

Everything here depends only on the 6 x 6 Gram matrix of the invariant lattice I = Gamma^theta of
the (6A | Z6-II) model (purely left-moving, positive definite; front-b-7, z6ii-chirality). The
shift h of the orbifold element lives in (1/6) I, the g-sector momenta are I* + h, and a coset is
admissible iff 3 h^2 is an integer (the linear spin conditions hold automatically for 6h in I).

Main facts checked here (the general argument is in the note):

* ``disc_invariants``: the Smith invariants of I are all 1, 2, 3 or 6, i.e. 6 I* ⊂ I. This is the
  orbit-sum lemma: for the self-dual Gamma, pi_I(Gamma) = I*, and 6 pi_I(x) = sum_k theta^k x.
* ``shift_space_dim``: the order-p shift classes form the quadratic space V_p = I/(I ∩ p I*) over
  F_p, of dimension 6 - rank_p(I*/I). With D_1^2 = 15552 / det I this gives
  dim V_3 = 1 + 2 v_3(D_1) and dim V_2 = 2 v_2(D_1).
* ``order3_isotropic_classes``: the admissible order-3 classes are the non-zero isotropic vectors
  of V_3. A non-degenerate quadratic space over F_3 of dimension 1 has none, of dimension 3 has 8.
  So an unpaired 1/6 sector needs 3 | D_1 for every lattice, and 3 | D_1 gives 8 candidate cosets.
* ``chirality_from_lattice``: the full survey (massless states per admissible coset) from I alone.
* ``is_scaled_a2_cube``, ``is_scaled_e6_dual``: the chiral classes with D_1 = 3 have I = A2(2)^3,
  the non-chiral classes with D_1 = 1 have I = E6*(6), an index-3 sublattice of A2(2)^3 (the E6
  glue ties the three planes together and absorbs the chiral shift).
* ``su3_cubic_anomaly``: the 9 states of the 1/2 sector have the charges of the three corner
  weights of a 10-bar of each would-be SU(3); with 3 x (3,3,3) the cubic anomaly cancels plane by
  plane, and A(10) = 27 = 3 copies x 9 triplets.

Exact arithmetic (sympy / fractions).
"""

from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.front_b7 import smith_invariants
from strings4d.leech import lll_gram, short_vectors
from strings4d.z6ii_chirality import shifted_vectors

# det(1 - theta) on the coinvariant lattice Gamma_theta: det'(1 - g) * det(1 - theta_R) = 1296 * 12.
DET_ONE_MINUS_THETA = 15552
ORDER = 6

# LLL-reduced Gram matrices of I = Gamma^theta for one plane of each class (computed with
# z6ii_chirality.invariant_basis on the models of front-b-7's slow survey).
I_GRAMS = {
    ("Leech", 1728): [[4, 0, 0, 0, 0, -2], [0, 4, -2, 0, 0, 0], [0, -2, 4, 0, 0, 0],
                      [0, 0, 0, 4, -2, 0], [0, 0, 0, -2, 4, 0], [-2, 0, 0, 0, 0, 4]],
    ("Leech", 15552): [[8, -4, -2, -2, -2, 4], [-4, 8, -2, 4, 4, -2], [-2, -2, 8, 2, 2, -4],
                       [-2, 4, 2, 8, 2, -4], [-2, 4, 2, 2, 8, -4], [4, -2, -4, -4, -4, 8]],
    ("A1^24", (1, 1, 2, 3, 3, 6)): [[2, 0, 0, 0, 1, -1], [0, 2, 0, 0, 1, -1],
                                    [0, 0, 4, 2, 0, 0], [0, 0, 2, 4, 0, 0],
                                    [1, 1, 0, 0, 4, -1], [-1, -1, 0, 0, -1, 4]],
    ("A1^24", (6, 6)): [[8, -4, -2, 2, 2, 2], [-4, 8, 4, 2, 2, 2], [-2, 4, 8, -2, 4, 4],
                        [2, 2, -2, 8, 2, 2], [2, 2, 4, 2, 8, 2], [2, 2, 4, 2, 2, 8]],
    ("A1^24", (1, 3, 6, 6)): [[2, 0, 1, -1, 0, 0], [0, 6, 3, -3, 0, 0], [1, 3, 8, 1, -3, 3],
                              [-1, -3, 1, 8, -3, 3], [0, 0, -3, -3, 6, 0], [0, 0, 3, 3, 0, 6]],
    ("A1^24", (2, 2, 6, 6)): [[4, 2, 0, 0, 0, 0], [2, 4, 0, 0, 0, 0], [0, 0, 4, -2, 0, 0],
                              [0, 0, -2, 4, 0, 0], [0, 0, 0, 0, 4, 2], [0, 0, 0, 0, 2, 4]],
    ("A2^12", (6,)): [[8, 4, 2, 2, -4, -4], [4, 8, -2, 4, -2, -2], [2, -2, 8, -4, 2, 2],
                      [2, 4, -4, 8, -4, -4], [-4, -2, 2, -4, 8, 2], [-4, -2, 2, -4, 2, 8]],
    ("A2^12", (1, 3, 6)): [[2, 1, 0, 0, 0, 0], [1, 2, 0, 0, 0, 0], [0, 0, 6, 3, -3, 3],
                           [0, 0, 3, 6, 0, 0], [0, 0, -3, 0, 6, 0], [0, 0, 3, 0, 0, 6]],
}

# (D_1, D_2, D_3): ground-state degeneracies of the 1/6, 1/3 and 1/2 sectors, from
# front_b7.ground_group on the same planes (slow; recomputed in tests/test_front_b8.py under
# STRINGS4D_SLOW).
DEGENERACIES = {
    ("Leech", 1728): (3, 3, 2),
    ("Leech", 15552): (1, 1, 2),
    ("A1^24", (1, 1, 2, 3, 3, 6)): (6, 3, 4),
    ("A1^24", (6, 6)): (1, 1, 2),
    ("A1^24", (1, 3, 6, 6)): (2, 1, 4),
    ("A1^24", (2, 2, 6, 6)): (3, 3, 2),
    ("A2^12", (6,)): (1, 1, 2),
    ("A2^12", (1, 3, 6)): (4, 1, 8),
}


def gram(key) -> sp.Matrix:
    return sp.Matrix(I_GRAMS[key])


def disc_invariants(g: sp.Matrix) -> list[int]:
    """Non-trivial Smith invariants of I (the cyclic factors of I*/I)."""
    return smith_invariants(g)


def d1_from_lattice(g: sp.Matrix) -> int:
    """D_1 from D_1^2 det I = det(1 - theta | Gamma_theta) = 15552 (Narain-Sarmadi-Vafa)."""
    d = sp.Rational(DET_ONE_MINUS_THETA, abs(g.det()))
    r = sp.sqrt(d)
    assert r.is_integer
    return int(r)


def p_rank(g: sp.Matrix, p: int) -> int:
    """Number of cyclic factors of I*/I of order divisible by p."""
    return sum(1 for x in disc_invariants(g) if x % p == 0)


def shift_space_dim(g: sp.Matrix, p: int) -> int:
    """dim over F_p of V_p = I/(I ∩ p I*): the order-p shift classes (1/p) I mod I*."""
    return g.rows - p_rank(g, p)


def vp(n: int, p: int) -> int:
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def _keys(g: np.ndarray, a: np.ndarray, n: int) -> np.ndarray:
    """h = a/n in I-coordinates; h mod I* is (a G / n) mod 1, returned as (a G) mod n."""
    return (a @ g) % n


def order3_isotropic_classes(g: sp.Matrix) -> int:
    """Number of non-zero classes h = x/3 mod I* (x in I) with 3 h^2 in Z, i.e. x.x = 0 mod 3:
    the non-zero isotropic vectors of V_3 (the admissible shifts of order exactly 3 mod I*)."""
    gi = np.array(g.tolist(), dtype=np.int64)
    a = np.array(list(itertools.product(range(3), repeat=g.rows)), dtype=np.int64)
    quad = np.einsum("ij,ij->i", a @ gi, a)
    keys = {tuple(k) for k, q in zip(_keys(gi, a, 3), quad, strict=True) if q % 3 == 0}
    keys.discard((0,) * g.rows)
    return len(keys)


def admissible_cosets(g: sp.Matrix) -> dict[tuple, tuple[int, ...]]:
    """All admissible shifts h = a/6 (a in (Z/6)^6, coordinates of I), 3 h^2 in Z, up to I*:
    {key: representative a}."""
    gi = np.array(g.tolist(), dtype=np.int64)
    a = np.array(list(itertools.product(range(ORDER), repeat=g.rows)), dtype=np.int64)
    quad = np.einsum("ij,ij->i", a @ gi, a)                 # 36 h^2
    ok = quad % 12 == 0
    out: dict = {}
    for k, row in zip(_keys(gi[:, :], a[ok], ORDER), a[ok], strict=True):
        out.setdefault(tuple(int(x) for x in k), tuple(int(x) for x in row))
    return out


def massless_in_coset(g: sp.Matrix, a) -> tuple[list[tuple], sp.Rational]:
    """g-sector momenta p in I* + h with p^2 = 1/3 (h = a/6), and the minimum norm of the coset."""
    h = sp.Matrix([a]) * g / 6                              # dual-basis coordinates
    vs = shifted_vectors(g.inv(), h, sp.Rational(1, 3))
    states = [tuple(c) for c, nn in vs if nn == sp.Rational(1, 3)]
    mn = min((nn for _, nn in vs), default=None)
    return states, mn


def chirality_from_lattice(g: sp.Matrix) -> dict:
    """{coset key: (massless states, unpaired, order of h mod I*)} for all admissible cosets."""
    out = {}
    for key, a in admissible_cosets(g).items():
        s, _ = massless_in_coset(g, a)
        neg = {tuple(-x for x in v) for v in s}
        order = next(n for n in (1, 2, 3, 6) if all((n * x) % ORDER == 0 for x in key))
        out[key] = (len(s), sum(1 for v in s if v not in neg), order)
    return out


def _vectors(g: sp.Matrix, norm: int) -> list[sp.Matrix]:
    gq = [[Fraction(int(x)) for x in row] for row in g.tolist()]
    t, _ = lll_gram(gq)
    tm = sp.Matrix(t)
    gr = tm * g * tm.T
    vs = short_vectors([[Fraction(int(x)) for x in row] for row in gr.tolist()], norm + 0.5)
    out = []
    for v in vs:
        w = sp.Matrix([v]) * tm
        if any(v) and (w * g * w.T)[0] == norm:
            out.append(w)
    return out


def roots(g: sp.Matrix) -> int:
    """Number of norm-2 vectors of I (untwisted invariant gauge bosons at level 1)."""
    return len(_vectors(g, 2))


def is_scaled_a2_cube(g: sp.Matrix) -> bool:
    """I ≅ A2(2)^3: 18 vectors of norm 4 spanning I (rank 6, det 12^3 = det I)."""
    v = _vectors(g, 4)
    if len(v) != 18 or abs(g.det()) != 12**3:
        return False
    m = sp.Matrix.vstack(*v)
    # the norm-4 vectors split into three mutually orthogonal hexagons (A2(2) root systems)
    gv = m * g * m.T
    comp = []
    for i in range(18):
        for c in comp:
            if gv[i, c[0]] != 0:
                c.append(i)
                break
        else:
            comp.append([i])
    if sorted(len(c) for c in comp) != [6, 6, 6]:
        return False
    # they span I: the lattice they generate has the same determinant
    from strings4d.leech import _int_row_reduce
    h, _, r = _int_row_reduce(np.array(m.tolist(), dtype=object))
    sub = sp.Matrix(h[:r])
    return r == 6 and abs((sub * g * sub.T).det()) == abs(g.det())


def is_scaled_e6_dual(g: sp.Matrix) -> bool:
    """I ≅ E6*(6): J = I/2 is integral and 3 J^{-1} is even, of det 3 with 72 roots. E6 is the
    only even positive lattice of rank 6 and det 3, so 3 J^{-1} ≅ E6 and J ≅ E6*(3)."""
    if any(x % 2 for x in g):
        return False
    j = g / 2
    e = 3 * j.inv()
    if not all(x.is_integer for x in e) or any(e[i, i] % 2 for i in range(e.rows)):
        return False
    return e.det() == 3 and len(_vectors(e, 2)) == 72


# ------------------------------------------------------------------ the 9 states of the 1/2 sector

def _a2_weights() -> list[sp.Matrix]:
    """The three weights of the triplet of SU(3), as traceless vectors of R^3."""
    third = sp.Rational(1, 3)
    return [sp.Matrix([[1 - third if j == i else -third for j in range(3)]]) for i in range(3)]


def _cubic(weights: list[sp.Matrix]) -> sp.Array:
    t = sp.MutableDenseNDimArray.zeros(3, 3, 3)
    for w in weights:
        for i, j, k in itertools.product(range(3), repeat=3):
            t[i, j, k] += w[i] * w[j] * w[k]
    return t


def su3_cubic_anomaly() -> dict:
    """Cubic d-tensors (sum of w x w x w over the weights) relative to the triplet:
    the 10 (weights u_i + u_j + u_k), its three corners 3 u_i, and its seven other weights."""
    u = _a2_weights()
    base = _cubic(u)
    ten = [u[i] + u[j] + u[k] for i, j, k in itertools.combinations_with_replacement(range(3), 3)]
    corners = [3 * x for x in u]
    rest = [w for w in ten if all(w != c for c in corners)]

    def ratio(t):
        r = {t[i] / base[i] for i in itertools.product(range(3), repeat=3) if base[i] != 0}
        zero_ok = all(t[i] == 0 for i in itertools.product(range(3), repeat=3) if base[i] == 0)
        return (r.pop() if len(r) == 1 else None) if zero_ok else None

    return {"10": ratio(_cubic(ten)), "corners": ratio(_cubic(corners)),
            "rest": ratio(_cubic(rest)), "n_rest": len(rest)}


def three_plane_anomaly() -> bool:
    """U(1)^6 = Cartan of SU(3)^3: 3 copies of the 27 weights u1 + u2 + u3 plus the 9 charges
    -3 u (u a triplet weight of one plane, zero in the other two) have zero cubic and linear
    anomaly (z6ii-chirality R5), plane by plane."""
    u = _a2_weights()
    z = sp.zeros(1, 3)
    fam = [sp.Matrix.hstack(a, b, c) for a in u for b in u for c in u]
    nine = []
    for p in range(3):
        for x in u:
            blocks = [z, z, z]
            blocks[p] = -3 * x
            nine.append(sp.Matrix.hstack(*blocks))
    allw = fam * 3 + nine
    lin = sum(allw, sp.zeros(1, 9))
    cubic_zero = all(sum(w[i] * w[j] * w[k] for w in allw) == 0
                     for i, j, k in itertools.combinations_with_replacement(range(9), 3))
    return lin == sp.zeros(1, 9) and cubic_zero


def z3_coupling_allowed(f1: int, f2: int, f3: int) -> bool:
    """Space-group rule for three 1/6-sector states at fixed points f of the 1/3-plane (labels in
    Z/3) times one 1/2-sector state (which does not twist that plane): f1 + f2 + f3 = 0 mod 3,
    i.e. all equal or all different (standard Z3 rule; heuristic for the asymmetric model)."""
    return (f1 + f2 + f3) % 3 == 0


# ------------------------------------------------------------------ the A2(2)^3 mechanism

A2 = sp.Matrix([[2, -1], [-1, 2]])


def plane_deep_hole() -> tuple[sp.Rational, int]:
    """One plane I_1 = A2(2) with the order-3 shift h = a1/3 (a1 a basis vector, norm 4, so
    3 h^2 = 4/3 is not integral: a single plane is never admissible). Returns the minimum norm
    of I_1* + h and the number of vectors attaining it: (1/9, 3), the three vertices of a deep
    hole. Three planes with all three shifts non-zero give 3 x 1/9 = 1/3: massless, 3^3 = 27."""
    g = 2 * A2
    h = sp.Matrix([[1, 0]]) * g / 3
    vs = shifted_vectors(g.inv(), h, sp.Rational(1, 9))
    mn = min(nn for _, nn in vs)
    return mn, sum(1 for _, nn in vs if nn == mn)


def e6_dual_inside_a2_cube() -> bool:
    """The index-3 sublattice {x in A2(2)^3 : sum of all coordinates = 0 mod 3} (coordinates in
    the simple-root basis) is isometric to E6*(6): the E6 glue of the three planes."""
    g = sp.diag(2 * A2, 2 * A2, 2 * A2)
    gens = [sp.Matrix([[1 if j == i else 0 for j in range(6)]]) for i in range(6)]
    # kernel of x -> sum(x) mod 3: e_i - e_0 (i >= 1) and 3 e_0
    sub = [gens[i] - gens[0] for i in range(1, 6)] + [3 * gens[0]]
    b = sp.Matrix.vstack(*sub)
    return is_scaled_e6_dual(b * g * b.T)
